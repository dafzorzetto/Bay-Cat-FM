#############################################################################
#   --- fullBNP Causal Factor Model ----
#      ---  simulation study  ---
#   ---  1: generating process ---
#############################################################################

library(statmod)
library(plot.matrix)
library(matlab)
library(R.matlab)
library(MASS)
library(mvtnorm)
library(dplyr)
library(forcats)
#library(hrbrthemes)
library(viridis)

#############################################################################

funct_specific_factors<-function(p, j_t, no_zeros=0.6, max_loading=1, perc_nozeros){
  set.seed(1)
  L <- noZERO <- studyc <- position <- Lambda_s <- list()
  for(s in 1:2){
    L[[s]] <- as.vector(zeros(p, j_t[s]))
    noZERO[[s]] <- (p*j_t[s])*perc_nozeros
    studyc[[s]] <- runif(noZERO[[s]], no_zeros,max_loading)
    sign <- sample(x = length(studyc), size = (length(studyc)/2))
    studyc[[s]][sign] <- studyc[[s]][sign]*(-1)
    position[[s]] <- sample(x = p*j_t[s], size=length(studyc[[s]]))
    L[[s]][position[[s]]] <- studyc[[s]]
    Lambda_s[[s]] <- matrix(L[[s]], p, j_t[s])
  }
  return(Lambda_s)
}


# generatoin data mechanism
funct_data_generating<-function(n_tot, p, k_bin, k_gauss,
                                lim_nozeros_Lambda=0.8, perc_nozeros_Lambda=0.75,
                                mean_cl, seed){
  
  set.seed(seed)
  
  # useful variables 
  X_t  <- Psi_t <- Y_t <- l_t <- beta_t <- list()
  l_all <- Y_all <- Y_mis <- list()
  
  # confounders
  prob_bin = rep(c(0.35,0.5,0.65,0.45,0.55),3)
  if(k_bin>0){
    X_bin <- sapply(1:k_bin, function(p) rbinom(n_tot, 1, prob_bin[p]))
  }
  if(k_gauss>0){
    X_gauss <- sapply(1:k_gauss, function(p) rnorm(n_tot, 0, 1))
  }
  X <- cbind(X_gauss,X_bin)
  
  # treatment
  reg_T <- X%*%(seq(-0.25,0.25, length.out = k_gauss+k_bin))
  Treat <- rbinom(n_tot,1,exp(reg_T)/(1+exp(reg_T)))
  
  # cluster allocation
  j_t <- sapply(mean_cl,function(x) length(x))
  mu_all <- list(matrix(NA,n_tot,j_t[1]),matrix(NA,n_tot,j_t[2]))
  
  splits_max <- ifelse(X_bin[,1]*X_bin[,2]>0, 1,
                       ifelse(X_gauss[,1]>0.85, 2,
                              ifelse(X_gauss[,2]*(1-X_bin[,2])>0.4, 3,
                                     ifelse(X_gauss[,3]>0.2, 4,
                                            ifelse(X_gauss[,1]>-0.3, 5, 6))))) 
  
  for(f in 1:j_t[1]){
    mu_all[[1]][,f] <- mean_cl[[1]][[f]][1]  
    if(length(mean_cl[[1]][[f]]) == 2){
      which_2 <- which(splits_max== 2 | splits_max== 4 | splits_max== 6) 
      mu_all[[1]][which_2,f] = mean_cl[[1]][[f]][2]  
    }
    if(length(mean_cl[[1]][[f]]) == 3){
      which_2 <- which(splits_max== 2 | splits_max== 3) 
      mu_all[[1]][which_2,f] = mean_cl[[1]][[f]][2]  
      which_3 <- which(splits_max== 4 | splits_max== 6) 
      mu_all[[1]][which_3,f] = mean_cl[[1]][[f]][3]  
    }
  }
  for(f in 1:j_t[2]){
    mu_all[[2]][,f] <- mean_cl[[2]][[f]][1]  
    if(length(mean_cl[[2]][[f]]) == 2){
      which_2 <- which(splits_max== 2 | splits_max== 3 | splits_max== 6) 
      mu_all[[2]][which_2,f] = mean_cl[[2]][[f]][2]  
    }
    if(length(mean_cl[[2]][[f]]) == 3){
      which_2 <- which(splits_max== 2 | splits_max== 4) 
      mu_all[[2]][which_2,f] = mean_cl[[2]][[f]][2]  
      which_3 <- which(splits_max== 5 | splits_max== 6) 
      mu_all[[2]][which_3,f] = mean_cl[[2]][[f]][3]  
    }
  }
  
  
  # factor loadings
  Lambda_t <- funct_specific_factors(p, j_t, 
                                     no_zeros=lim_nozeros_Lambda, 
                                     max_loading=1,
                                     perc_nozeros=perc_nozeros_Lambda)
  
  # regression X
  X_reg_0 <- cbind(X_bin[,1]*X_bin[,2], X_bin[,k_bin]*X_gauss[,1], abs(X_gauss[,2]), 
                   exp(X_bin[,2]*X_gauss[,k_gauss]), sin(X_gauss[,k_gauss-1]))
  X_reg_1 <- cbind(X_bin[,1]*X_bin[,k_bin], X_bin[,2]*X_gauss[,1], abs(X_gauss[,2]+0.5), 
                   exp(X_bin[,2]*X_gauss[,k_gauss]), sin(X_gauss[,k_gauss-1]+1.2))
  #X_reg <- list(scale(X_reg_0) , scale(X_reg_1))
  X_reg <- list((X_reg_0) , (X_reg_1))
  
  for(s in 1:2){
    # errors
    Psi_t[[s]] = diag(runif(p,0,1), p)    
    
    #regression betas 
    betas <- seq(-0.8-(s-1)*0.25,0.8+(s-1)*0.35,length.out=5*p)
    beta_t[[s]] = matrix(betas, nrow=p, ncol=5, byrow=TRUE)
    
    # treatment-specific factors
    l_all[[s]] <- matrix(rnorm(n_tot, mu_all[[s]],0.5),n_tot,j_t[s])
    
    # Y regression 
      Y_all[[s]] <- X_reg[[s]]%*%t(beta_t[[s]]) + l_all[[s]]%*%t(Lambda_t[[s]]) + 
        mvrnorm(n_tot, rep(0, p), Psi_t[[s]])
      } 
  
  # division "observed" and "missing" outcome
  for(s in 1:2){
    X_t[[s]] <- X[Treat==(s-1),]
    Y_t[[s]] <- Y_all[[s]][Treat==(s-1), ]
    l_t[[s]] <- l_all[[s]][Treat==(s-1), ]
    Y_mis[[s]] <- Y_all[[s]][Treat==(2-s), ]
  }
  
  return(list(data=list(Y_t = Y_t, Treat = Treat, X_t = X_t),
              factors=list(Lambda_t = Lambda_t, 
                           Psi_t = Psi_t, l_all = l_all),
              mis_data=list(Y_mis = Y_mis, Y_all=Y_all)))
  
}

#############################################################################

n_sample = 100

mu_eta_22 <- list(list(c(-2,0,2),c(-1,1)),
               list(c(-1.5,1.5),c(-1,0,1)))
mu_eta_33 <- list(list(c(-2,0,2),c(-1.5,1.5),c(-1,1)),
                 list(c(-1,-0.3,1.5),c(-1.5,1.5),c(-1,0,1)))
mu_eta_44 <- list(list(c(-1,-0.2,1.2),c(-1,1),c(-0.7,.7), c(-1,0,+1)),
                  list(c(-1,-0.3,1.5),c(-1.5,1.5),c(-1,0,1), c(-1.3,1.3)))

data_scen1 <- lapply(1:n_sample, function(x) 
  funct_data_generating(n_tot = 300, p = 10, k_bin = 2, k_gauss = 3,
                        lim_nozeros_Lambda=0.9, perc_nozeros_Lambda=0.8,
                        mean_cl = mu_eta_22, seed = x))
data_scen2 <- lapply(1:n_sample, function(x) 
  funct_data_generating(n_tot = 500, p = 15, k_bin = 3, k_gauss = 4,
                        lim_nozeros_Lambda=0.8, perc_nozeros_Lambda=0.8,
                        mean_cl = mu_eta_33, seed = x))
data_scen3 <- lapply(1:n_sample, function(x) 
  funct_data_generating(n_tot = 1000, p = 15, k_bin = 5, k_gauss = 5,
                        lim_nozeros_Lambda=0.5, perc_nozeros_Lambda=0.8,
                        mean_cl = mu_eta_33, seed = x))
data_scen4 <- lapply(1:n_sample, function(x) 
  funct_data_generating(n_tot = 3500, p = 30, k_bin = 10, k_gauss = 10,
                        lim_nozeros_Lambda=0.8, perc_nozeros_Lambda=0.8,
                        mean_cl = mu_eta_44, seed = x))

#############################################################################

est_CE_1 <- sapply(data_scen1,function(x) apply(x$mis_data$Y_all[[2]]-x$mis_data$Y_all[[1]],2,mean))
est_CE_2 <- sapply(data_scen2,function(x) apply(x$mis_data$Y_all[[2]]-x$mis_data$Y_all[[1]],2,mean))
est_CE_3 <- sapply(data_scen3,function(x) apply(x$mis_data$Y_all[[2]]-x$mis_data$Y_all[[1]],2,mean))
est_CE_4 <- sapply(data_scen4,function(x) apply(x$mis_data$Y_all[[2]]-x$mis_data$Y_all[[1]],2,mean))

each_CE_plot<-function(data, name_title,name_y,ylim_par){
  dim_Y = dim(data)[1]
  n_sample = dim(data)[2]
  boxplot_dataset <- cbind(bias=c(data), 
                           sim=rep(1:dim_Y,n_sample))
  boxplot(bias ~ sim, data=boxplot_dataset, 
          main=name_title, ylab=name_y, xlab="outcomes",
          col=rainbow(30)[30:(30-dim_Y+1)],
          ylim=ylim_par)
  abline(h=0, col="#FAD401")
}

name_y="simulated causal effect"
ylim_par=c(-2,2)
par(mfrow=c(1,1))
each_CE_plot(est_CE_1, ylim_par=ylim_par,
             name_title="scenario 1", name_y=name_y)
each_CE_plot(est_CE_2, ylim_par=ylim_par,
             name_title="scenario 2", name_y=name_y)
each_CE_plot(est_CE_3, ylim_par=ylim_par,
             name_title="scenario 3", name_y=name_y)
each_CE_plot(est_CE_4, ylim_par=ylim_par,
             name_title="scenario 4", name_y=name_y)

true_CE_1 <- apply(est_CE_1,1,mean)
true_CE_2 <- apply(est_CE_2,1,mean)
true_CE_3 <- apply(est_CE_3,1,mean)
true_CE_4 <- apply(est_CE_4,1,mean)


