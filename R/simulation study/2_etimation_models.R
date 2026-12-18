#############################################################################
#   --- fullBNP Causal Factor Model ----
#      ---  simulation study  ---
#   ---  2: estimation models ---
#############################################################################

library(statmod)
library(plot.matrix)
library(matlab)
library(R.matlab)
library(MASS)
library(mvtnorm)
library(MatrixCorrelation)
library(parallel)
library(ggplot2)
library(dplyr)
library(forcats)
#library(hrbrthemes)
library(viridis)

#Import Gibbs sampler for Causal Factor Regression
source('../src/Gibbs_CausalFA_withBARTnCUSP.R')     # our proposed model  
source("../src/competitors/BayesCausalFactor_Gibbs_faster.R")          # causal FA
source("../src/competitors/StandardFactor_Gibbs.R")             # standard FA
source("../src/competitors/BART_BCF.R")                         # bart and bcf
source("../src/code_parallelized.R")

#Load data
load("~/Documents/PROJECTS/CIBB26_Roberta/final code/simulation study/data_gen_oct26.RData")

# setting 1:
model_1_bnp <- mclapply(data_scen1, BNPCausalFactor_parall, mc.cores = 3) 
save(model_1_bnp, file = "bnp_1.RData")
model_1_mix <- mclapply(data_scen1, BayesCausalFactor_parall, j_t=c(2,2), mc.cores = 3)
save(model_1_mix, file = "mix_1.RData")
model_1_stand <- mclapply(data_scen1, StandardFactor_parall,j_t=c(2,2), mc.cores = 3)
save(model_1_stand, file = "stand_1.RData")
model_1_bart <- mclapply(data_scen1, parallel_funct_bart, mc.cores = 3)
save(model_1_bart, file = "bart_1.RData")

start.time <- Sys.time()
model_1_bcf <- lapply(1:100, function(x) BCF_estimation(Y_t = data_scen1[[x]]$data$Y_t, 
                                                             X_t = data_scen1[[x]]$data$X_t, 
                                                             Treat = data_scen1[[x]]$data$Treat))
Sys.time()-start.time
save(model_1_bcf, file = "bcf_1.RData")



# setting 2:
model_2_bnp <- mclapply(data_scen2, BNPCausalFactor_parall, mc.cores = 2) 
save(model_2_bnp, file = "bnp_2.RData")
model_2_mix <- mclapply(data_scen2, BayesCausalFactor_parall, j_t=c(3,3), mc.cores = 3)
save(model_2_mix, file = "mix_2.RData")
model_2_stand <- mclapply(data_scen2, StandardFactor_parall,j_t=c(3,3), mc.cores = 3)
save(model_2_stand, file = "stand_2.RData")
model_2_bart <- mclapply(data_scen2, parallel_funct_bart, mc.cores = 3)
save(model_2_bart, file = "bart_2.RData")


# setting 3:
model_3_bnp <- mclapply(data_scen3, BNPCausalFactor_parall, mc.cores = 3) 
save(model_3_bnp, file = "bnp_3.RData")
model_3_mix <- mclapply(data_scen3, BayesCausalFactor_parall, j_t=c(3,3), mc.cores = 3)
save(model_3_mix, file = "mix_3.RData")
model_3_stand <- mclapply(data_scen3, StandardFactor_parall,j_t=c(3,3), mc.cores = 3)
save(model_3_stand, file = "stand_3.RData")
model_3_bart <- mclapply(data_scen3, parallel_funct_bart, mc.cores = 3)
save(model_3_bart, file = "bart_3.RData")

# setting 4:
model_4_bnp <- mclapply(data_scen4, BNPCausalFactor_parall, mc.cores = 3) 
save(model_4_bnp, file = "bnp_4.RData")
model_4_mix <- mclapply(data_scen4, BayesCausalFactor_parall, j_t=c(4,4), mc.cores = 2)
save(model_4_mix, file = "mix_4.RData")
model_4_stand <- mclapply(data_scen4, StandardFactor_parall,j_t=c(4,4), mc.cores = 3)
save(model_4_stand, file = "stand_4.RData")
model_4_bart <- mclapply(data_scen4, parallel_funct_bart, mc.cores = 3)
save(model_4_bart, file = "bart_4.RData")