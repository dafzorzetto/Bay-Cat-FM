library(truncnorm)   # the only dependency still needed


control_parameters <- function(nrun = 30000, burn = 20000, thin = 1,
                               nu = 3, nus = 3,
                               a1 = 1.1, b1 = 1,
                               a2 = 1.1, b2 = 1,
                               a1s = 1.1, b1s = 1,
                               a2s = 2.1, b2s = 1,
                               apsi = 1, bpsi = 0.3,
                               abeta = 0, bbeta = 5,
                               sigma_mu = 1,  #HypPar var for \mu  l_it
                               mu_alpha = 0, sigma_alpha = 5 #HypPar for \alpha regression (weights)
)
{
  return(list(nrun = nrun, burn = burn, thin = thin,
              nu = nu, nus = nus, a1 = a1, b1 = b1, a2 = a2, b2 = b2,
              a1s = a1s, b1s = b1s, a2s = a2s, b2s = b2s, apsi = apsi, bpsi = bpsi,
              sigma_mu = sigma_mu, mu_alpha = mu_alpha, sigma_alpha = sigma_alpha,
              abeta = abeta, bbeta = bbeta))
}


#### helpers ----

# M %*% diag(v): multiply each column of M by the matching element of v
scale_cols <- function(M, v) M * rep(v, each = nrow(M))

# Probit stick-breaking weights. eta = alpha %*% X has R-1 rows and n columns;
# the result has R rows and n columns.
stick_weights <- function(eta) {
  R <- nrow(eta) + 1L
  a <- pnorm(eta)
  w <- matrix(0, R, ncol(eta))
  remaining <- rep(1, ncol(eta))
  for (r in seq_len(R - 1L)) {
    w[r, ] <- a[r, ] * remaining
    remaining <- remaining * (1 - a[r, ])
  }
  w[R, ] <- remaining
  w
}

# One categorical draw per column of P (unnormalised probabilities, R rows).
# Inverse-CDF equivalent of calling rmultinom() once per column.
rcat_cols <- function(P) {
  R <- nrow(P)
  for (r in 2:R) P[r, ] <- P[r, ] + P[r - 1L, ]
  u <- runif(ncol(P)) * P[R, ]
  1L + as.integer(colSums(P < rep(u, each = R)))
}

# Matrix with element [i, j] equal to mu[S[i, j], j]
atom_means <- function(mu, S) {
  J <- ncol(S)
  matrix(mu[cbind(as.vector(S), rep(seq_len(J), each = nrow(S)))], nrow(S), J)
}


BayesCausalFactor <- function(Y_t, j_t, X_reg = NULL, X_weight = NULL, R_cluster = 10,
                              trace = TRUE, nprint = 1000,
                              outputlevel = 2, seed = 1, control = list(...), ...)
{
  set.seed(seed)
  stopifnot(R_cluster >= 2)
  
  #### preparation data ####
  Y_t <- lapply(Y_t, as.matrix)
  n_t <- vapply(Y_t, nrow, 1L)        # sample size
  p <- ncol(Y_t[[1]])                 # dim variables
  
  if (is.null(X_reg))    X_reg    <- lapply(1:2, function(s) matrix(1, 1, n_t[s]))
  if (is.null(X_weight)) X_weight <- lapply(1:2, function(s) matrix(1, 1, n_t[s]))
  
  d_X_r <- nrow(X_reg[[1]])           # dim covariates in the regression
  d_X_w <- nrow(X_weight[[1]])        # dim covariates in the mixture weights
  R <- as.integer(R_cluster)
  
  #### setting up priors ####
  control <- do.call("control_parameters", control)
  nrun <- control$nrun
  thin <- control$thin
  burn <- control$burn
  sp   <- floor((nrun - burn) / thin)
  teff <- sp
  
  a_psi <- control$apsi
  b_psi <- control$bpsi
  nus   <- control$nus
  a1s   <- control$a1s
  b1s   <- control$b1s
  a2s   <- control$a2s
  b2s   <- control$b2s
  sigma_mu    <- control$sigma_mu
  sigma_alpha <- control$sigma_alpha
  abeta <- control$abeta
  bbeta <- control$bbeta
  mu_alpha_vec <- rep_len(control$mu_alpha, d_X_w)
  
  # Variance of l_it | cluster used in the update of the atoms (Step 5a).
  # Kept exactly as in the original code; Steps 1 and 5b use variance 1.
  var_lik_mu <- 2 / R
  
  #### quantities that never change: computed once ####
  tX_reg <- lapply(X_reg, t)
  XX_reg <- lapply(X_reg, tcrossprod)
  Id_reg <- diag(d_X_r)
  Id_wgt <- diag(d_X_w)
  # row index of each element of an (R-1) x n matrix
  rr <- lapply(n_t, function(n) rep(seq_len(R - 1L), times = n))
  # shift that turns (cluster, factor) into a unique integer key
  key_shift <- lapply(1:2, function(s) rep((seq_len(j_t[s]) - 1L) * R, each = n_t[s]))
  
  #### initial values and storage ####
  psi_t <- Lambda_t <- l_t <- omegajh_t <- delta_t <- tauh_t <- Plam_t <- list()
  alpha_weights <- S_allocation <- n_clusters <- mu_litj <- Beta_t <- list()
  sd_Y <- Y_stand <- l_mis <- list()
  
  Y_obs_lt <- Y_mis_lt <- Y_obs_lt_temp <- Y_mis_lt_temp <- list()
  Y_obs_all <- Y_mis_all <- S_allocation_post <- list()
  Lambdaout <- SigmaLambda <- l_tout <- l_tout_mis <- Beta_tout <- sd_Y_out <- list()
  lamda_lt_post <- lambda_lt_sum <- lambda_lt_mean <- list()
  
  for (s in 1:2) {
    n <- n_t[s]; J <- j_t[s]
    
    psi_t[[s]] <- rgamma(p, shape = a_psi, scale = 1 / b_psi)
    Lambda_t[[s]] <- matrix(0, p, J)
    l_t[[s]] <- matrix(rnorm(n * J), n, J)
    omegajh_t[[s]] <- matrix(rgamma(p * J, shape = nus / 2, scale = 2 / nus), p, J)
    delta_t[[s]] <- rgamma(J, shape = c(a1s, rep(a2s, J - 1)),
                           scale = c(b1s, rep(b2s, J - 1)))
    tauh_t[[s]] <- cumprod(delta_t[[s]])
    Plam_t[[s]] <- scale_cols(omegajh_t[[s]], tauh_t[[s]])
    
    S_allocation[[s]] <- matrix(sample.int(R, n * J, replace = TRUE), n, J)
    n_clusters[[s]] <- matrix(tabulate(as.vector(S_allocation[[s]]) + key_shift[[s]],
                                       nbins = R * J), R, J)
    mu_litj[[s]] <- matrix(rnorm(R * J, 0, sigma_mu), R, J)
    alpha_weights[[s]] <- rep(list(matrix(0, R - 1L, d_X_w)), J)
    Beta_t[[s]] <- matrix(rnorm(d_X_r * p, abeta, bbeta), p, d_X_r)
    
    Y_obs_lt[[s]] <- matrix(0, n, p)
    Y_mis_lt[[s]] <- matrix(0, n, p)
    Beta_tout[[s]] <- matrix(0, p, d_X_r)
    SigmaLambda[[s]] <- matrix(0, p, p)
    Lambdaout[[s]] <- matrix(0, p, J)
    l_tout[[s]] <- matrix(0, n, J)
    l_tout_mis[[s]] <- matrix(0, n, j_t[3 - s])
    lamda_lt_post[[s]] <- matrix(0, n, p)
    sd_Y_out[[s]] <- matrix(0, p, 1)
    
    # Large arrays are allocated only for the output level that fills them
    if (outputlevel == 1) {
      Y_obs_all[[s]] <- array(0, dim = c(n, p, sp))
      Y_mis_all[[s]] <- array(0, dim = c(n, p, sp))
    }
    if (outputlevel == 2) {
      S_allocation_post[[s]] <- array(0L, dim = c(n, J, sp))
      lambda_lt_sum[[s]] <- matrix(0, n, p)
    }
  }
  if (outputlevel == 2) {
    CE_mean <- matrix(0, p, sp)
    CE_ite <- matrix(0, n_t[1] + n_t[2], sp)
  }
  
  ##################################
  # --- start posterior sampling ---
  ##################################
  
  for (r_it in seq_len(nrun)) {
    
    #### Step 1: treatment-specific latent factors
    for (s in 1:2) {
      n <- n_t[s]; J <- j_t[s]
      
      Y_centr <- Y_t[[s]] - tcrossprod(tX_reg[[s]], Beta_t[[s]])
      cm <- colMeans(Y_centr)
      sd_Y[[s]] <- sqrt((colSums(Y_centr^2) - n * cm^2) / (n - 1))
      Y_stand[[s]] <- Y_centr * rep(1 / sd_Y[[s]], each = n)
      
      Lmsg <- psi_t[[s]] * Lambda_t[[s]]
      S1 <- backsolve(chol(diag(J) + crossprod(Lmsg, Lambda_t[[s]])), diag(J))
      Meta <- (Y_stand[[s]] %*% Lmsg + atom_means(mu_litj[[s]], S_allocation[[s]])) %*% tcrossprod(S1)
      l_t[[s]] <- Meta + tcrossprod(matrix(rnorm(n * J), n, J), S1)
    }
    
    ### Step 2: specific factor loadings
    for (s in 1:2) {
      J <- j_t[s]
      ltl <- crossprod(l_t[[s]])
      lty <- crossprod(l_t[[s]], Y_stand[[s]])
      psi <- psi_t[[s]]
      Plam <- Plam_t[[s]]
      for (i in seq_len(p)) {
        Q <- psi[i] * ltl
        diag(Q) <- diag(Q) + Plam[i, ]
        U <- chol(Q)
        Lambda_t[[s]][i, ] <- backsolve(U, backsolve(U, psi[i] * lty[, i], transpose = TRUE) + rnorm(J))
      }
    }
    
    ### Step 3: omegajh for Lambda_t
    for (s in 1:2) {
      J <- j_t[s]
      Lam2 <- Lambda_t[[s]]^2
      omega <- matrix(rgamma(p * J, shape = (nus + 1) / 2,
                             rate = (nus + rep(tauh_t[[s]], each = p) * Lam2) / 2), p, J)
      omegajh_t[[s]] <- omega
      cs <- colSums(omega * Lam2)
      delta <- delta_t[[s]]
      tauh <- tauh_t[[s]]
      
      bd <- b1s + 0.5 * (1 / delta[1]) * sum(tauh * cs)
      delta[1] <- rgamma(1, shape = a1s + 0.5 * p * J, scale = 1 / bd)
      tauh <- cumprod(delta)
      if (J > 1) {
        for (h in 2:J) {
          bd <- b2s + 0.5 * (1 / delta[h]) * sum(tauh[h:J] * cs[h:J])
          delta[h] <- rgamma(1, shape = a2s + 0.5 * p * (J - h + 1), scale = 1 / bd)
          tauh <- cumprod(delta)
        }
      }
      delta_t[[s]] <- delta
      tauh_t[[s]] <- tauh
      Plam_t[[s]] <- scale_cols(omega, tauh)
    }
    
    ### Step 4: Psi_t
    for (s in 1:2) {
      resid <- Y_stand[[s]] - tcrossprod(l_t[[s]], Lambda_t[[s]])
      psi_t[[s]] <- rgamma(p, shape = a_psi + 0.5 * n_t[s], rate = b_psi + 0.5 * colSums(resid^2))
    }
    
    ### Step 5: mixture on the factors
    for (s in 1:2) {
      n <- n_t[s]; J <- j_t[s]
      X_w <- X_weight[[s]]
      l_s <- l_t[[s]]
      
      # 5a: cluster-specific atoms
      key <- as.vector(S_allocation[[s]]) + key_shift[[s]]
      M_mu <- matrix(0, R, J)
      M_mu[unique(key)] <- rowsum(as.vector(l_s), key, reorder = FALSE)[, 1] / var_lik_mu
      V_mu <- 1 / (n_clusters[[s]] / var_lik_mu + 1 / sigma_mu)
      mu_s <- matrix(rnorm(R * J, V_mu * M_mu, sqrt(V_mu)), R, J)
      mu_litj[[s]] <- mu_s
      
      S_s <- S_allocation[[s]]
      for (j in seq_len(J)) {
        eta <- alpha_weights[[s]][[j]] %*% X_w
        
        # 5b: cluster allocation
        dens <- dnorm(rep(l_s[, j], each = R), mu_s[, j], 1)
        dens[dens <= 0] <- 1e-6
        S_j <- rcat_cols(matrix(dens, R, n) * stick_weights(eta))
        S_s[, j] <- S_j
        
        # 5c: augmentation (eta is the probit mean of each stick-breaking step)
        S_rep <- rep(S_j, each = R - 1L)
        active <- rr[[s]] <= S_rep
        positive <- rr[[s]][active] == S_rep[active]
        N <- length(positive)
        lower <- rep(-Inf, N); lower[positive] <- 0
        upper <- rep(0, N);    upper[positive] <- Inf
        Z <- matrix(0, R - 1L, n)
        Z[active] <- rtruncnorm(N, a = lower, b = upper, mean = eta[active], sd = 1)
        
        # 5d: weight parameters
        XZ <- tcrossprod(X_w, Z)
        alpha_j <- matrix(0, R - 1L, d_X_w)
        for (r in seq_len(R - 1L)) {
          X_r <- X_w[, S_j >= r, drop = FALSE]
          U <- chol(tcrossprod(X_r) + Id_wgt / sigma_alpha)
          b <- XZ[, r] + mu_alpha_vec / sigma_alpha
          alpha_j[r, ] <- backsolve(U, backsolve(U, b, transpose = TRUE) + rnorm(d_X_w))
        }
        alpha_weights[[s]][[j]] <- alpha_j
      }
      S_allocation[[s]] <- S_s
      n_clusters[[s]] <- matrix(tabulate(as.vector(S_s) + key_shift[[s]], nbins = R * J), R, J)
    }
    
    ### Step 6: beta regression
    for (s in 1:2) {
      Y_star <- Y_t[[s]] - tcrossprod(l_t[[s]], sd_Y[[s]] * Lambda_t[[s]])
      w <- psi_t[[s]] / sd_Y[[s]]^2
      M_beta <- abeta / bbeta + (X_reg[[s]] %*% Y_star) * rep(w, each = d_X_r)
      for (i in seq_len(p)) {
        U <- chol(XX_reg[[s]] * w[i] + Id_reg / bbeta)
        Beta_t[[s]][i, ] <- backsolve(U, backsolve(U, M_beta[, i], transpose = TRUE) + rnorm(d_X_r))
      }
    }
    
    #### ---- imputation and storage: only for the draws that are kept ----
    if (r_it > burn && (r_it - burn) %% thin == 0) {
      neff <- (r_it - burn) %/% thin
      
      # Imputation of the missing factors, under the other treatment arm
      for (s in 1:2) {
        o <- 3 - s
        n <- n_t[s]; J_o <- j_t[o]
        S_mis <- matrix(0L, n, J_o)
        for (j in seq_len(J_o)) {
          S_mis[, j] <- rcat_cols(stick_weights(alpha_weights[[o]][[j]] %*% X_weight[[s]]))
        }
        l_mis[[s]] <- atom_means(mu_litj[[o]], S_mis) + matrix(rnorm(n * J_o), n, J_o)
      }
      
      for (s in 1:2) {
        o <- 3 - s
        n <- n_t[s]
        Y_obs_lt_temp[[s]] <- tcrossprod(tX_reg[[s]], Beta_t[[s]]) +
          tcrossprod(l_t[[s]], sd_Y[[s]] * Lambda_t[[s]]) +
          matrix(rnorm(n * p), n, p) * rep(sd_Y[[s]] / sqrt(psi_t[[s]]), each = n)
        Y_mis_lt_temp[[s]] <- tcrossprod(tX_reg[[s]], Beta_t[[o]]) +
          tcrossprod(l_mis[[s]], sd_Y[[o]] * Lambda_t[[o]]) +
          matrix(rnorm(n * p), n, p) * rep(sd_Y[[o]] / sqrt(psi_t[[o]]), each = n)
        
        Y_obs_lt[[s]] <- Y_obs_lt[[s]] + Y_obs_lt_temp[[s]] / teff
        Y_mis_lt[[s]] <- Y_mis_lt[[s]] + Y_mis_lt_temp[[s]] / teff
      }
      
      if (outputlevel == 1) {
        for (s in 1:2) {
          Y_obs_all[[s]][, , neff] <- Y_obs_lt_temp[[s]]
          Y_mis_all[[s]][, , neff] <- Y_mis_lt_temp[[s]]
        }
      }
      if (outputlevel == 2) {
        for (s in 1:2) {
          Beta_tout[[s]] <- Beta_tout[[s]] + Beta_t[[s]] / teff
          lambda_lt_sum[[s]] <- lambda_lt_sum[[s]] + tcrossprod(l_t[[s]], Lambda_t[[s]])
          S_allocation_post[[s]][, , neff] <- S_allocation[[s]]
        }
        CE_all <- rbind(Y_mis_lt_temp[[1]] - Y_obs_lt_temp[[1]],
                        Y_obs_lt_temp[[2]] - Y_mis_lt_temp[[2]])
        CE_mean[, neff] <- colMeans(CE_all)
        CE_ite[, neff] <- rowMeans(CE_all)
      }
      if (outputlevel == 3) {
        for (s in 1:2) {
          Lambdaout[[s]] <- Lambdaout[[s]] + Lambda_t[[s]] / teff
          l_tout[[s]] <- l_tout[[s]] + l_t[[s]] / teff
          l_tout_mis[[s]] <- l_tout_mis[[s]] + l_mis[[s]] / teff
          SigmaLambda[[s]] <- SigmaLambda[[s]] + tcrossprod(Lambda_t[[s]]) / teff
          Beta_tout[[s]] <- Beta_tout[[s]] + Beta_t[[s]] / teff
          lamda_lt_post[[s]] <- lamda_lt_post[[s]] + tcrossprod(l_t[[s]], Lambda_t[[s]]) / teff
          sd_Y_out[[s]] <- sd_Y_out[[s]] + sd_Y[[s]] / teff
        }
      }
    }
    if (trace && r_it %% nprint == 0) cat("r=", r_it, "/", nrun, "\n")
  }
  
  ##### Save and exit
  # Same scale as the original code, which averaged over all nrun slots although
  # only the post burn-in slots were filled. For the true posterior mean,
  # replace nrun with teff in the next line.
  if (outputlevel == 2) lambda_lt_mean <- lapply(lambda_lt_sum, function(x) x / nrun)
  
  psiout <- NULL
  mu_litj_post <- NULL   # never filled by the original code
  if (outputlevel != 1) Y_obs_all <- Y_mis_all <- NULL
  if (outputlevel != 2) {
    S_allocation_post <- NULL
    CE_mean <- CE_ite <- NULL
  }
  if (outputlevel == 1) {
    l_tout <- NULL
    SigmaLambda <- NULL
  }
  if (outputlevel == 2) {
    Lambdaout <- NULL
    sd_Y_out <- NULL
    lamda_lt_post <- NULL
    l_tout <- l_tout_mis <- NULL
  }
  if (outputlevel == 3) {
    Lambdaout <- NULL
    lambda_lt_mean <- NULL
  }
  if (outputlevel == 4) {
    Lambdaout <- NULL
    l_tout <- NULL
    SigmaLambda <- NULL
  }
  out <- list(Lambda = Lambdaout, psi = psiout, l_t = l_tout, l_mis = l_tout_mis,
              SigmaLambda = SigmaLambda,
              Y_obs_lt = Y_obs_lt, Y_mis_lt = Y_mis_lt,
              Y_obs_all = Y_obs_all, Y_mis_all = Y_mis_all,
              mu_litj_post = mu_litj_post,
              CE_mean = CE_mean, CE_ite = CE_ite,
              lambda_lt_mean = lambda_lt_mean,
              lamda_lt_post = lamda_lt_post,
              S_allocation_post = S_allocation_post,
              Beta_tout = Beta_tout, sd_Y_out = sd_Y_out)
  return(structure(out, class = "causal_fa_mix"))
}