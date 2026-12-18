##########################################################################
#                  BNP - Causal Factor Model
##########################################################################
# Gibbs sampler for a two-arm (treatment / control) model with
#   - a BART mean term g_t(X),
#   - a Gaussian factor model with CUSP priors on the loadings, one per arm,
#   - dependent probit stick-breaking (DPSB) mixture priors on the factors.
##########################################################################

library(dbarts)

##########################################################################
# HELPERS
##########################################################################

# log-density of a d-variate Student-t with location 0, scale s * I_d
log_dmvt_iso <- function(x, s, df) {
  d <- length(x)
  lgamma((df + d) / 2) - lgamma(df / 2) - (d / 2) * log(df * pi) -
    (d / 2) * log(s) - ((df + d) / 2) * log1p(sum(x^2) / (df * s))
}

# one draw from N(Q^{-1} b, Q^{-1}) given the precision matrix Q
rmvn_prec <- function(Q, b) {
  R <- chol(Q)                                   # Q = R'R
  m <- backsolve(R, forwardsolve(t(R), b))       # Q^{-1} b
  as.vector(m + backsolve(R, rnorm(length(b))))
}

# N(m, 1) truncated to (0, Inf) and to (-Inf, 0), vectorized over m,
# computed on the log scale (stable also in the far tails)
rtnorm_pos <- function(m) {
  m - qnorm(log(runif(length(m))) + pnorm(m, log.p = TRUE), log.p = TRUE)
}
rtnorm_neg <- function(m) -rtnorm_pos(-m)

# log of the probit stick-breaking weights: n x R matrix
#   W: n x d design of the weights, alpha: (R-1) x d
dpsb_logweights <- function(W, alpha) {
  A <- W %*% t(alpha)                                   # n x (R-1)
  logV <- pnorm(A, log.p = TRUE)
  log1mV <- pnorm(A, lower.tail = FALSE, log.p = TRUE)
  cum <- t(apply(cbind(0, log1mV), 1, cumsum))          # sum_{g<r} log(1 - V_g)
  if (nrow(A) == 1) cum <- matrix(cum, 1)
  cbind(logV, 0) + cum
}

# one categorical draw per row of a matrix of log-probabilities
rcat_log <- function(LP) {
  P <- exp(LP - apply(LP, 1, max))
  C <- t(apply(P, 1, cumsum))
  if (nrow(P) == 1) C <- matrix(C, 1)
  u <- runif(nrow(P)) * C[, ncol(C)]
  as.integer(rowSums(C < u) + 1)
}

# one Gibbs sweep of the DPSB parameters of a single factor column
update_dpsb_column <- function(Lh, Sh, eta_h, alpha_h, W,
                               sigma_eta, mu_alpha, sigma_alpha) {
  R <- length(eta_h); d <- ncol(W)
  # (i) allocations S_ih
  LP <- dpsb_logweights(W, alpha_h) + dnorm(outer(Lh, eta_h, "-"), log = TRUE)
  Sh <- rcat_log(LP)
  # (ii) atoms eta_r (tau = 1)
  nr <- tabulate(Sh, R)
  sr <- vapply(1:R, function(r) sum(Lh[Sh == r]), 0)
  prec <- nr + 1 / sigma_eta
  eta_h <- rnorm(R, sr / prec, sqrt(1 / prec))
  # (iii) latent z_ir and (iv) regression coefficients alpha_r
  A <- W %*% t(alpha_h)                       # computed with the current alpha
  for (r in 1:(R - 1)) {
    pos <- which(Sh == r)                     # z_ir > 0
    neg <- which(Sh > r)                      # z_ir < 0
    z <- c(rtnorm_pos(A[pos, r]), rtnorm_neg(A[neg, r]))
    Wr <- W[c(pos, neg), , drop = FALSE]
    Q <- crossprod(Wr) + diag(d) / sigma_alpha
    b <- crossprod(Wr, z) + mu_alpha / sigma_alpha
    alpha_h[r, ] <- rmvn_prec(Q, b)
  }
  list(S = Sh, eta = eta_h, alpha = alpha_h)
}

# a new factor column drawn from the DPSB prior (used by the CUSP adaptation)
new_dpsb_column <- function(W, R, sigma_eta, mu_alpha, sigma_alpha) {
  d <- ncol(W)
  alpha_h <- matrix(rnorm((R - 1) * d, mu_alpha, sqrt(sigma_alpha)), R - 1, d)
  eta_h <- rnorm(R, 0, sqrt(sigma_eta))
  Sh <- rcat_log(dpsb_logweights(W, alpha_h))
  list(S = Sh, eta = eta_h, alpha = alpha_h, L = eta_h[Sh] + rnorm(nrow(W)))
}

# standardized -> original scale (rows = units, columns = outcomes)
to_original <- function(Ystd, center, scale) {
  sweep(sweep(Ystd, 2, scale, "*"), 2, center, "+")
}

# Lambda_t m_t(X_i) for all units (n x q, standardized scale),
# m_th(x) = sum_r pi_r^(th)(x) eta_r^(th)
factor_mean <- function(Xw, Lam, mix) {
  Mx <- matrix(vapply(seq_len(ncol(Lam)), function(h)
    as.vector(exp(dpsb_logweights(Xw, mix$alpha[[h]])) %*% mix$eta[, h]),
    numeric(nrow(Xw))), nrow(Xw), ncol(Lam))
  Mx %*% t(Lam)
}

##########################################################################
# SAMPLER
##########################################################################
# y:         n x q matrix of outcomes
# treat:     0/1 vector of length n
# X:         n x p NUMERIC matrix of covariates for BART (convert factors first)
# X_weight:  n x d design of the DPSB weights; default cbind(1, standardized X)
# R_cluster: truncation of the stick-breaking (number of mixture components)
# burn, thin: kept iterations are seq(burn + 1, N_sampl, by = thin)
# method:    how the potential outcomes are imputed at each kept iteration
#   "observed": factual = OBSERVED y_i; counterfactual imputed (default);
#   "both":     factual = g_t(X_i) + Lambda_t L_it (+ xi if noise),
#               with the unit's own factors; counterfactual imputed;
#   "mean":     Y_i(t) = mu_t(X_i) = g_t(X_i) + Lambda_t m_t(X_i), so
#               Y_i(1) - Y_i(0) is the CATE at X_i.
# level:     level of the credible intervals of SATE, SATT, SATC
#
# Output (all on the original scale of y; S = number of kept iterations):
#   SATE, SATT, SATC  data frames (one row per outcome): posterior mean and
#                     credible interval (lo, hi) of the average effect over
#                     all units, the treated units and the control units
#   Lambda_0, Lambda_1  lists of S draws of the q x H_t loadings matrices
#                     (H_t can change across draws because of the CUSP)
#   SigmaLambda_0, SigmaLambda_1  q x q posterior means of
#                     tcrossprod(Lambda_0) and tcrossprod(Lambda_1)
#   Y_imp             list(Y0, Y1): n x q x S draws of the potential outcomes,
#                     plus Y0_mean, Y1_mean (n x q posterior means)
#   its_keep, runtime
cusp_bart_dpsb_factor <- function(y, treat, X, my_seed, N_sampl, alpha,
                                  a_sig, b_sig, a_theta, b_theta, theta_inf,
                                  start_adapt, Hmax, alpha0, alpha1,
                                  X_weight = NULL, R_cluster = 10,
                                  sigma_eta = 1, mu_alpha = 0, sigma_alpha = 5,
                                  H_init = NULL,
                                  standardize = c("residual", "total", "none"),
                                  prelim_ndpost = 200, prelim_nskip = 200,
                                  ntree = 50, bart_burn = 100,
                                  burn = 0, thin = 1,
                                  method = c("observed", "both", "mean"),
                                  noise = TRUE, level = 0.95) {
  if (!requireNamespace("dbarts", quietly = TRUE)) stop("package 'dbarts' is required")
  method <- match.arg(method)
  standardize <- match.arg(standardize)
  set.seed(my_seed)
  y_raw <- as.matrix(y)
  X <- as.matrix(X)
  treat <- as.integer(treat)
  if (!is.numeric(X)) stop("X must be numeric (convert factors with model.matrix)")
  if (!all(treat %in% c(0L, 1L))) stop("treat must be coded 0/1")
  if (length(treat) != nrow(y_raw) || nrow(X) != nrow(y_raw))
    stop("y, treat and X must have the same number of units")
  if (any(is.na(y_raw)) || any(is.na(X))) stop("y or X contain missing values")
  if (burn >= N_sampl) stop("burn must be smaller than N_sampl")
  if (R_cluster < 2) stop("R_cluster must be at least 2")
  n <- nrow(y_raw)
  q <- ncol(y_raw)
  arms <- c("0", "1")
  idx <- list("0" = which(treat == 0L), "1" = which(treat == 1L))
  n_arm <- c("0" = length(idx[["0"]]), "1" = length(idx[["1"]]))
  if (any(n_arm == 0)) stop("both treatment arms must contain units")
  # design of the DPSB weights: intercept + standardized covariates
  if (is.null(X_weight)) {
    sx <- apply(X, 2, sd); sx[sx == 0] <- 1
    X_weight <- cbind(1, sweep(sweep(X, 2, colMeans(X), "-"), 2, sx, "/"))
  }
  Xw <- as.matrix(X_weight)
  if (nrow(Xw) != n) stop("X_weight must have n rows")
  Xw_arm <- lapply(idx, function(ii) Xw[ii, , drop = FALSE])
  # standardization, computed ONCE and fixed for the whole run
  center <- colMeans(y_raw)
  if (standardize == "none") {
    center <- rep(0, q); scale <- rep(1, q)
  } else if (standardize == "total") {
    scale <- apply(y_raw, 2, sd)
  } else {
    # preliminary BART fit of each outcome within each arm; scale = s.d. of
    # the residuals Y - E(g_t(X) | y), pooled over the two arms
    res0 <- matrix(NA, n, q)
    for (a in arms) {
      ii <- idx[[a]]
      for (j in 1:q) {
        pf <- dbarts::bart(x.train = X[ii, , drop = FALSE], y.train = y_raw[ii, j],
                           ntree = ntree, ndpost = prelim_ndpost, nskip = prelim_nskip,
                           verbose = FALSE)
        res0[ii, j] <- y_raw[ii, j] - pf$yhat.train.mean
      }
    }
    scale <- apply(res0, 2, sd)
  }
  y <- sweep(sweep(y_raw, 2, center, "-"), 2, scale, "/")
  y_arm <- lapply(idx, function(ii) y[ii, , drop = FALSE])
  if (is.null(H_init)) H_init <- q + 1
  its_keep <- seq(burn + 1, N_sampl, by = thin)
  keep <- rep(FALSE, N_sampl); keep[its_keep] <- TRUE
  u <- matrix(runif(N_sampl * 2), N_sampl, 2, dimnames = list(NULL, arms))
  ########################################################################
  # CURRENT STATE (lists indexed by arm) AND STORAGE OF THE KEPT DRAWS
  ########################################################################
  H <- c("0" = H_init, "1" = H_init)
  Lam <- list(); Eta <- list(); th <- list(); w <- list(); mix <- list()
  inv_s2 <- matrix(1, q, 2, dimnames = list(NULL, arms))
  # kept[[k]][[arm]] = list(Lam, Eta, inv_s2, g, mix), standardized scale
  kept <- lapply(its_keep, function(i) list())
  ########################################################################
  # INITIALIZATION
  ########################################################################
  for (a in arms) {
    Lam[[a]] <- matrix(rnorm(q * H_init), q, H_init)
    th[[a]] <- rep(1, H_init)
    w[[a]] <- rep(1 / H_init, H_init)
    # DPSB: random allocations, atoms from the prior, alpha = 0
    mix[[a]] <- list(
      S = matrix(sample.int(R_cluster, n_arm[a] * H_init, replace = TRUE), n_arm[a], H_init),
      eta = matrix(rnorm(R_cluster * H_init, 0, sqrt(sigma_eta)), R_cluster, H_init),
      alpha = rep(list(matrix(0, R_cluster - 1, ncol(Xw))), H_init))
    Eta[[a]] <- matrix(rnorm(n_arm[a] * H_init), n_arm[a], H_init)
  }
  # BART samplers: one per arm and outcome; test set = units of the other arm
  ctrl <- dbarts::dbartsControl(updateState = FALSE, verbose = FALSE,
                                n.burn = 0L, n.samples = 1L, n.thin = 1L,
                                n.chains = 1L, n.threads = 1L,
                                n.trees = as.integer(ntree))
  samplers <- list(); G <- list(); G_test <- list()
  for (a in arms) {
    b <- setdiff(arms, a)
    samplers[[a]] <- vector("list", q)
    G[[a]] <- matrix(NA, n_arm[a], q)
    G_test[[a]] <- matrix(NA, n_arm[b], q)
    for (j in 1:q) {
      # offset.test = NULL is required
      smp <- dbarts::dbarts(X[idx[[a]], , drop = FALSE], y_arm[[a]][, j],
                            test = X[idx[[b]], , drop = FALSE],
                            offset = rep(0, n_arm[a]), offset.test = NULL,
                            resid.prior = fixed(1), control = ctrl)
      smp$setSigma(sd(y_arm[[a]][, j]))
      init <- smp$run(bart_burn, 1L)
      G[[a]][, j] <- init$train[, 1]
      G_test[[a]][, j] <- init$test[, 1]
      samplers[[a]][[j]] <- smp
    }
  }
  ########################################################################
  # GIBBS SAMPLING
  ########################################################################
  t0 <- proc.time()
  for (t in 2:N_sampl) {
    if (keep[t]) k <- match(t, its_keep)
    for (a in arms) {
      b <- setdiff(arms, a)
      Ha <- H[a]
      Ra <- y_arm[[a]] - G[[a]]                       # residuals Y - g_t(X)
      E <- Eta[[a]]                                   # n_a x H
      EtE <- crossprod(E)
      s_prev <- inv_s2[, a]
      th_prev <- th[[a]]
      w_prev <- w[[a]]
      # 1) sample the j-th row of Lambda_t
      La <- matrix(NA, q, Ha)
      for (j in 1:q) {
        Q_j <- diag(th_prev, nrow = Ha) + s_prev[j] * EtE
        b_j <- s_prev[j] * crossprod(E, Ra[, j])
        La[j, ] <- rmvn_prec(Q_j, b_j)
      }
      # 2) sample sigma^{-2}_{jt}
      ss <- colSums((Ra - E %*% t(La))^2)
      s_new <- rgamma(q, shape = a_sig + 0.5 * n_arm[a], rate = b_sig + 0.5 * ss)
      inv_s2[, a] <- s_new
      # 3) sample the factual factors L_it, prior N(m_i, I), m_ih = eta_{S_ih, h}
      Mprior <- matrix(vapply(1:Ha, function(h) mix[[a]]$eta[mix[[a]]$S[, h], h],
                              numeric(n_arm[a])), n_arm[a], Ha)
      Q_eta <- diag(Ha) + t(La) %*% (s_new * La)      # I + Lambda' Psi^{-1} Lambda
      R <- chol(Q_eta)
      B <- Ra %*% (s_new * La) + Mprior               # rows = (Lambda' Psi^{-1} r_i + m_i)'
      M <- t(backsolve(R, forwardsolve(t(R), t(B))))
      Z <- matrix(rnorm(n_arm[a] * Ha), Ha, n_arm[a])
      Ea <- M + t(backsolve(R, Z))
      # 4) sample z (CUSP, log scale)
      log_spike <- colSums(dnorm(La, 0, sqrt(theta_inf), log = TRUE))
      log_slab <- apply(La, 2, log_dmvt_iso, s = b_theta / a_theta, df = 2 * a_theta)
      z <- rep(NA, Ha)
      for (h in 1:Ha) {
        lp <- log(w_prev) + c(rep(log_spike[h], h), rep(log_slab[h], Ha - h))
        if (all(!is.finite(lp))) {
          z[h] <- Ha
        } else {
          z[h] <- sample.int(Ha, 1, prob = exp(lp - max(lp)))
        }
      }
      # 5) sample v and update w
      v <- rep(NA, Ha)
      if (Ha > 1) {
        for (h in 1:(Ha - 1)) {
          v[h] <- rbeta(1, shape1 = 1 + sum(z == h), shape2 = alpha + sum(z > h))
        }
      }
      v[Ha] <- 1
      wa <- v * c(1, cumprod(1 - v[-Ha]))
      # 6) sample theta^{-1}
      tha <- rep(NA, Ha)
      for (h in 1:Ha) {
        if (z[h] <= h) {
          tha[h] <- theta_inf^(-1)
        } else {
          tha[h] <- rgamma(1, shape = a_theta + 0.5 * q,
                           rate = b_theta + 0.5 * sum(La[, h]^2))
        }
      }
      # 7) DPSB parameters of each factor column: S, eta, z, alpha
      for (h in 1:Ha) {
        upd <- update_dpsb_column(Ea[, h], mix[[a]]$S[, h], mix[[a]]$eta[, h],
                                  mix[[a]]$alpha[[h]], Xw_arm[[a]],
                                  sigma_eta, mu_alpha, sigma_alpha)
        mix[[a]]$S[, h] <- upd$S
        mix[[a]]$eta[, h] <- upd$eta
        mix[[a]]$alpha[[h]] <- upd$alpha
      }
      # 8) update H (CUSP adaptation, also on the DPSB parameters)
      active <- which(z > 1:Ha)
      Hstar <- length(active)
      if (t >= start_adapt && u[t, a] <= exp(alpha0 + alpha1 * t)) {
        if (Hstar < Ha - 1 || Ha < Hmax) {
          nc <- new_dpsb_column(Xw_arm[[a]], R_cluster, sigma_eta, mu_alpha, sigma_alpha)
        }
        if (Hstar < Ha - 1) {
          # keep only active columns, plus one new spike column
          H[a] <- Hstar + 1
          Ea <- cbind(Ea[, active, drop = FALSE], nc$L)
          La <- cbind(La[, active, drop = FALSE], rnorm(q, 0, sqrt(theta_inf)))
          tha <- c(tha[active], theta_inf^(-1))
          wa <- c(wa[active], max(0, 1 - sum(wa[active])))
          mix[[a]]$S <- cbind(mix[[a]]$S[, active, drop = FALSE], nc$S)
          mix[[a]]$eta <- cbind(mix[[a]]$eta[, active, drop = FALSE], nc$eta)
          mix[[a]]$alpha <- c(mix[[a]]$alpha[active], list(nc$alpha))
        } else if (Ha < Hmax) {
          # add one column, sampled from the prior / model
          H[a] <- Ha + 1
          Ea <- cbind(Ea, nc$L)
          La <- cbind(La, rnorm(q, 0, sqrt(theta_inf)))
          v[Ha] <- rbeta(1, shape1 = 1, shape2 = alpha)
          v <- c(v, 1)
          wa <- v * c(1, cumprod(1 - v[-(Ha + 1)]))
          tha <- c(tha, theta_inf^(-1))
          mix[[a]]$S <- cbind(mix[[a]]$S, nc$S)
          mix[[a]]$eta <- cbind(mix[[a]]$eta, nc$eta)
          mix[[a]]$alpha <- c(mix[[a]]$alpha, list(nc$alpha))
        }
      }
      # 9) sample g_tj (BART) given the factor part (offset), sigma_jt fixed
      Fa <- Ea %*% t(La)
      s_sd <- 1 / sqrt(s_new)
      for (j in 1:q) {
        smp <- samplers[[a]][[j]]
        smp$setOffset(Fa[, j], updateScale = FALSE)
        smp$setSigma(s_sd[j])
        out <- smp$run(0L, 1L)
        G[[a]][, j] <- out$train[, 1] - Fa[, j]        # train fits include the offset
        G_test[[a]][, j] <- out$test[, 1]              # no test offset
      }
      Lam[[a]] <- La; Eta[[a]] <- Ea; th[[a]] <- tha; w[[a]] <- wa
      if (keep[t]) {
        gt <- matrix(NA, n, q)
        gt[idx[[a]], ] <- G[[a]]
        gt[idx[[b]], ] <- G_test[[a]]
        kept[[k]][[a]] <- list(Lam = La, Eta = Ea, inv_s2 = s_new, g = gt, mix = mix[[a]])
      }
    }
    if (t %% max(1, floor(N_sampl / 10)) == 0)
      message(sprintf("[%d/%d] %d%%", t, N_sampl, round(100 * t / N_sampl)))
  }
  runtime <- proc.time() - t0
  ########################################################################
  # POSTERIOR OUTPUT (original scale)
  ########################################################################
  # an iteration t = 1 among the kept ones (burn = 0) has no stored state
  ok <- vapply(kept, length, integer(1)) == 2
  kept <- kept[ok]; its_keep <- its_keep[ok]
  S <- length(kept)
  # loadings on the original scale: row j multiplied by scale_j
  Lambda_0 <- lapply(kept, function(st) st[["0"]]$Lam * scale)
  Lambda_1 <- lapply(kept, function(st) st[["1"]]$Lam * scale)
  SigmaLambda_0 <- Reduce(`+`, lapply(Lambda_0, tcrossprod)) / S
  SigmaLambda_1 <- Reduce(`+`, lapply(Lambda_1, tcrossprod)) / S
  # imputation of the potential outcomes Y_i(0), Y_i(1)
  tr <- treat == 1
  Y0 <- Y1 <- array(NA, c(n, q, S))
  for (s in 1:S) {
    st <- kept[[s]]
    if (method == "mean") {
      Y0[, , s] <- to_original(st[["0"]]$g + factor_mean(Xw, st[["0"]]$Lam, st[["0"]]$mix),
                               center, scale)
      Y1[, , s] <- to_original(st[["1"]]$g + factor_mean(Xw, st[["1"]]$Lam, st[["1"]]$mix),
                               center, scale)
      next
    }
    # counterfactual Y_i(1 - t_i):
    #   S_ih ~ pi^(1-t_i, h)(x_i),  l_ih ~ N(eta_{S_ih}, 1),
    #   Y_i(1 - t_i) = g_{1-t_i}(X_i) + Lambda_{1-t_i} l_i + xi
    ycf <- matrix(NA, n, q)
    for (a in arms) {
      b <- setdiff(arms, a)
      ii <- idx[[a]]
      Lb <- st[[b]]$Lam
      mb <- st[[b]]$mix
      Lcf <- matrix(NA, length(ii), ncol(Lb))
      for (h in seq_len(ncol(Lb))) {
        Sh <- rcat_log(dpsb_logweights(Xw_arm[[a]], mb$alpha[[h]]))
        Lcf[, h] <- mb$eta[Sh, h] + rnorm(length(ii))
      }
      ycf[ii, ] <- st[[b]]$g[ii, , drop = FALSE] + Lcf %*% t(Lb) +
        matrix(rnorm(length(ii) * q), length(ii), q) %*%
        diag(1 / sqrt(st[[b]]$inv_s2), nrow = q)
    }
    ycf <- to_original(ycf, center, scale)
    # factual Y_i(t_i)
    if (method == "observed") {
      yfact <- y_raw
    } else {
      yfact <- matrix(NA, n, q)
      for (a in arms) {
        ii <- idx[[a]]
        yfact[ii, ] <- st[[a]]$g[ii, , drop = FALSE] + st[[a]]$Eta %*% t(st[[a]]$Lam)
        if (noise) {
          yfact[ii, ] <- yfact[ii, ] +
            matrix(rnorm(length(ii) * q), length(ii), q) %*%
            diag(1 / sqrt(st[[a]]$inv_s2), nrow = q)
        }
      }
      yfact <- to_original(yfact, center, scale)
    }
    y1 <- ycf; y1[tr, ] <- yfact[tr, ]
    y0 <- ycf; y0[!tr, ] <- yfact[!tr, ]
    Y1[, , s] <- y1
    Y0[, , s] <- y0
  }
  # SATE, SATT, SATC
  pr <- c((1 - level) / 2, 1 - (1 - level) / 2)
  tau <- Y1 - Y0
  avg <- function(units) {
    d <- matrix(apply(tau[units, , , drop = FALSE], c(2, 3), mean), q, S)
    data.frame(outcome = 1:q, mean = rowMeans(d),
               lo = apply(d, 1, quantile, probs = pr[1]),
               hi = apply(d, 1, quantile, probs = pr[2]))
  }
  list(SATE = avg(seq_len(n)),
       SATT = avg(which(tr)),
       SATC = avg(which(!tr)),
       Lambda_0 = Lambda_0, Lambda_1 = Lambda_1,
       SigmaLambda_0 = SigmaLambda_0, SigmaLambda_1 = SigmaLambda_1,
       Y_imp = list(Y0 = Y0, Y1 = Y1,
                    Y0_mean = apply(Y0, c(1, 2), mean),
                    Y1_mean = apply(Y1, c(1, 2), mean)),
       its_keep = its_keep, runtime = runtime)
}
