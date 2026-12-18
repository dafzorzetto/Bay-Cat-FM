##### BayesCausalFactor model
BNPCausalFactor_parall<-function(data){
  q <- 10
  return(cusp_bart_dpsb_factor(y = rbind(data$data$Y_t[[1]],data$data$Y_t[[2]]),
                               treat = sort(data$data$Treat), 
                               X = rbind(data$data$X_t[[1]],data$data$X_t[[2]]), 
                               my_seed = 1, N_sampl = 8000,
                               alpha = 5, a_sig = 1, b_sig = 0.3,
                               a_theta = 2, b_theta = 2, theta_inf = 0.05,
                               start_adapt = 500, Hmax = q + 1,
                               alpha0 = -1, alpha1 = -5e-4,
                               R_cluster = 10, sigma_eta = 1,
                               mu_alpha = 0, sigma_alpha = 5,
                               ntree = 50, bart_burn = 100, burn = 5000, thin = 3))
                                                    
}


##### BayesCausalFactor model
BayesCausalFactor_parall<-function(data, j_t){
  model <- BayesCausalFactor(Y_t = data$data$Y_t,
                             j_t = j_t,
                             X_weight = list(rbind(1,t(data$data$X_t[[1]])),
                                             rbind(1,t(data$data$X_t[[2]]))),
                             X_reg = list(rbind(1,t(data$data$X_t[[1]])),
                                          rbind(1,t(data$data$X_t[[2]]))),                                  
                             R_cluster=6,
                             outputlevel = 2,
                             nrun = 5000, burn = 3000,
                             nprint = 1000)
  
  return(list(Y_obs_lt = model$Y_obs_lt, Y_mis_lt = model$Y_mis_lt,
              CE_mean= model$CE_mean, CE_ite = model$CE_ite))
}

##### StandardFactor model
# ex: causal_fa_Lt_X
StandardFactor_parall<-function(data, j_t){
  return(StandardFactor(Y_t = data$data$Y_t,
                        X_t = lapply(data$data$X_t,t),
                        j_t = j_t,
                        outputlevel = 2,
                        nrun = 5000, burn = 3500,
                        nprint = 1000))
}


##### BART model
parallel_funct_bart<-function(data){
  return(bart_estimation(Y_t = data$data$Y_t, 
                         X_t = data$data$X_t))
}

