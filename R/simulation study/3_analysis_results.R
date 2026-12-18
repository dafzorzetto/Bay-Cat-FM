#####################################################################
#                 --   fullBNP causal factor model  --
#                   --   SIMULATION STUDY  --
#                 ---  2: estimation models ---
#####################################################################

library(ggplot2)

#Load data
setwd("~/Documents/PROJECTS/CIBB26_Roberta/final code/simulation study")
load("data_gen_oct26.RData")

load("bnp_1.RData")
load("mix_1.RData")
load("stand_1.RData")
load("bart_1.RData")
load("bcf_1.RData")

load("bnp_2.RData")
load("mix_2.RData")
load("stand_2.RData")
load("bart_2.RData")
load("bcf_2.RData")

load("bnp_3.RData")
load("mix_3.RData")
load("stand_3.RData")
load("bart_3.RData")
load("bcf_3.RData")

load("bnp_4.RData")
load("mix_4.RData")
load("stand_4.RData")
load("bart_4.RData")
load("bcf_4.RData")

#####################################################################

# true casual effects:
est_CE_1 <- sapply(data_scen1,function(x) apply(x$mis_data$Y_all[[2]]-x$mis_data$Y_all[[1]],2,mean))
est_CE_2 <- sapply(data_scen2,function(x) apply(x$mis_data$Y_all[[2]]-x$mis_data$Y_all[[1]],2,mean))
est_CE_3 <- sapply(data_scen3,function(x) apply(x$mis_data$Y_all[[2]]-x$mis_data$Y_all[[1]],2,mean))
est_CE_4 <- sapply(data_scen4,function(x) apply(x$mis_data$Y_all[[2]]-x$mis_data$Y_all[[1]],2,mean))

true_CE_1 <- apply(est_CE_1,1,mean)
true_CE_2 <- apply(est_CE_2,1,mean)
true_CE_3 <- apply(est_CE_3,1,mean)
true_CE_4 <- apply(est_CE_4,1,mean)

#####################################################################

# preparing data

extrap_fa <- function(sample){
  mean_CE <- apply(sample$CE_mean, 1, mean)
  CI_CE <- apply(sample$CE_mean, 1, quantile, prob=c(0.025,0.975))
  
  return(list("mean" = mean_CE, "lo" = CI_CE[1,], "hi" = CI_CE[2,]))
}

results_mixFA_1 = lapply(model_1_mix, function(x) extrap_fa(x))
results_mixFA_2 = lapply(model_2_mix, function(x) extrap_fa(x))
results_mixFA_3 = lapply(model_3_mix, function(x) extrap_fa(x))
results_mixFA_4 = lapply(model_4_mix, function(x) extrap_fa(x))

results_standFA_1 = lapply(model_1_stand, function(x) extrap_fa(x))
results_standFA_2 = lapply(model_2_stand, function(x) extrap_fa(x))
results_standFA_3 = lapply(model_3_stand, function(x) extrap_fa(x))
results_standFA_4 = lapply(model_4_stand, function(x) extrap_fa(x))

extrap_bnpS <- function(sample){
  mean_CE <- sapply(sample, function(x) mean(x$mean_CE))
  CI_CE <- sapply(sample, function(x) quantile(x$mean_CE, prob=c(0.025,0.975)))
  
  return(list("mean" = mean_CE, "lo" = CI_CE[1,], "hi" = CI_CE[2,]))
}

results_bart_1 = lapply(model_1_bart, function(x) extrap_bnpS(x))
results_bart_2 = lapply(model_2_bart, function(x) extrap_bnpS(x))
results_bart_3 = lapply(model_3_bart, function(x) extrap_bnpS(x))
results_bart_4 = lapply(model_4_bart, function(x) extrap_bnpS(x))

results_bcf_1 = lapply(model_1_bcf, function(x) extrap_bnpS(x))
results_bcf_2 = lapply(model_2_bcf, function(x) extrap_bnpS(x))
results_bcf_3 = lapply(model_3_bcf, function(x) extrap_bnpS(x))
results_bcf_4 = lapply(model_4_bcf, function(x) extrap_bnpS(x))


#####################################################################

# BIAS

bias_bnp_1 <- sapply(1:100, function(i) true_CE_1-model_1_bnp[[i]]$SATE$mean) 
bias_mix_1 <- sapply(1:100, function(i) true_CE_1-results_mixFA_1[[i]]$mean) 
bias_stand_1 <- sapply(1:100, function(i) true_CE_1-results_standFA_1[[i]]$mean) 
bias_bart_1 <- sapply(1:100, function(i) true_CE_1-results_bart_1[[i]]$mean) 
bias_bcf_1 <- sapply(1:100, function(i) true_CE_1-results_bcf_1[[i]]$mean) 

bias_bnp_2 <- sapply(1:100, function(i) true_CE_2-model_2_bnp[[i]]$SATE$mean) 
bias_mix_2 <- sapply(1:100, function(i) true_CE_2-results_mixFA_2[[i]]$mean) 
bias_stand_2 <- sapply(1:100, function(i) true_CE_2-results_standFA_2[[i]]$mean) 
bias_bart_2 <- sapply(1:100, function(i) true_CE_2-results_bart_2[[i]]$mean) 
bias_bcf_2 <- sapply(1:100, function(i) true_CE_2-results_bcf_2[[i]]$mean) 

bias_bnp_3 <- sapply(1:100, function(i) true_CE_3-model_3_bnp[[i]]$SATE$mean) 
bias_mix_3 <- sapply(1:100, function(i) true_CE_3-results_mixFA_3[[i]]$mean) 
bias_stand_3 <- sapply(1:100, function(i) true_CE_3-results_standFA_3[[i]]$mean) 
bias_bart_3 <- sapply(1:100, function(i) true_CE_3-results_bart_3[[i]]$mean) 
bias_bcf_3 <- sapply(1:100, function(i) true_CE_3-results_bcf_3[[i]]$mean) 

bias_bnp_4 <- sapply(1:100, function(i) true_CE_4-model_4_bnp[[i]]$SATE$mean) 
bias_mix_4 <- sapply(1:100, function(i) true_CE_4-results_mixFA_4[[i]]$mean) 
bias_stand_4 <- sapply(1:100, function(i) true_CE_4-results_standFA_4[[i]]$mean) 
bias_bart_4 <- sapply(1:100, function(i) true_CE_4-results_bart_4[[i]]$mean) 
bias_bcf_4 <- sapply(1:100, function(i) true_CE_4-results_bcf_4[[i]]$mean) 


# MSE

diff2_bnp_1 <- sapply(1:100, function(i) (true_CE_1-model_1_bnp[[i]]$SATE$mean)^2)
mse_bnp_1 <- apply(diff2_bnp_1, 1, mean)
diff2_mix_1 <- sapply(1:100, function(i) (true_CE_1-results_mixFA_1[[i]]$mean)^2)
mse_mix_1 <- apply(diff2_mix_1, 1, mean)
diff2_stand_1 <- sapply(1:100, function(i) (true_CE_1-results_standFA_1[[i]]$mean)^2)
mse_stand_1 <- apply(diff2_stand_1, 1, mean)
diff2_bart_1 <- sapply(1:100, function(i) (true_CE_1-results_bart_1[[i]]$mean)^2)
mse_bart_1 <- apply(diff2_bart_1, 1, mean)
diff2_bcf_1 <- sapply(1:100, function(i) (true_CE_1-results_bcf_1[[i]]$mean)^2)
mse_bcf_1 <- apply(diff2_bcf_1, 1, mean)

diff2_bnp_2 <- sapply(1:100, function(i) (true_CE_2-model_2_bnp[[i]]$SATE$mean)^2)
mse_bnp_2 <- apply(diff2_bnp_2, 1, mean)
diff2_mix_2 <- sapply(1:100, function(i) (true_CE_2-results_mixFA_2[[i]]$mean)^2)
mse_mix_2 <- apply(diff2_mix_2, 1, mean)
diff2_stand_2 <- sapply(1:100, function(i) (true_CE_2-results_standFA_2[[i]]$mean)^2)
mse_stand_2 <- apply(diff2_stand_2, 1, mean)
diff2_bart_2 <- sapply(1:100, function(i) (true_CE_2-results_bart_2[[i]]$mean)^2)
mse_bart_2 <- apply(diff2_bart_2, 1, mean)
diff2_bcf_2 <- sapply(1:100, function(i) (true_CE_2-results_bcf_2[[i]]$mean)^2)
mse_bcf_2 <- apply(diff2_bcf_2, 1, mean)

diff2_bnp_3 <- sapply(1:100, function(i) (true_CE_3-model_3_bnp[[i]]$SATE$mean)^2)
mse_bnp_3 <- apply(diff2_bnp_3, 1, mean)
diff2_mix_3 <- sapply(1:100, function(i) (true_CE_3-results_mixFA_3[[i]]$mean)^2)
mse_mix_3 <- apply(diff2_mix_3, 1, mean)
diff2_stand_3 <- sapply(1:100, function(i) (true_CE_3-results_standFA_3[[i]]$mean)^2)
mse_stand_3 <- apply(diff2_stand_3, 1, mean)
diff2_bart_3 <- sapply(1:100, function(i) (true_CE_3-results_bart_3[[i]]$mean)^2)
mse_bart_3 <- apply(diff2_bart_3, 1, mean)
diff2_bcf_3 <- sapply(1:100, function(i) (true_CE_3-results_bcf_3[[i]]$mean)^2)
mse_bcf_3 <- apply(diff2_bcf_3, 1, mean)

diff2_bnp_4 <- sapply(1:100, function(i) (true_CE_4-model_4_bnp[[i]]$SATE$mean)^2)
mse_bnp_4 <- apply(diff2_bnp_4, 1, mean)
diff2_mix_4 <- sapply(1:100, function(i) (true_CE_4-results_mixFA_4[[i]]$mean)^2)
mse_mix_4 <- apply(diff2_mix_4, 1, mean)
diff2_stand_4 <- sapply(1:100, function(i) (true_CE_4-results_standFA_4[[i]]$mean)^2)
mse_stand_4 <- apply(diff2_stand_4, 1, mean)
diff2_bart_4 <- sapply(1:100, function(i) (true_CE_4-results_bart_4[[i]]$mean)^2)
mse_bart_4 <- apply(diff2_bart_4, 1, mean)
diff2_bcf_4 <- sapply(1:100, function(i) (true_CE_4-results_bcf_4[[i]]$mean)^2)
mse_bcf_4 <- apply(diff2_bcf_4, 1, mean)


# RANGE CI 95%

rangeCI_bnp_1 <- sapply(1:100, function(i) model_1_bnp[[i]]$SATE$hi - model_1_bnp[[i]]$SATE$lo) 
rangeCI_mix_1 <- sapply(1:100, function(i) results_mixFA_1[[i]]$hi - results_mixFA_1[[i]]$lo) 
rangeCI_stand_1 <- sapply(1:100, function(i) results_standFA_1[[i]]$hi - results_standFA_1[[i]]$lo) 
rangeCI_bart_1 <- sapply(1:100, function(i) results_bart_1[[i]]$hi - results_bart_1[[i]]$lo) 
rangeCI_bcf_1 <- sapply(1:100, function(i) results_bcf_1[[i]]$hi - results_bcf_1[[i]]$lo) 

rangeCI_bnp_2 <- sapply(1:100, function(i) model_2_bnp[[i]]$SATE$hi - model_2_bnp[[i]]$SATE$lo) 
rangeCI_mix_2 <- sapply(1:100, function(i) results_mixFA_2[[i]]$hi - results_mixFA_2[[i]]$lo) 
rangeCI_stand_2 <- sapply(1:100, function(i) results_standFA_2[[i]]$hi - results_standFA_2[[i]]$lo) 
rangeCI_bart_2 <- sapply(1:100, function(i) results_bart_2[[i]]$hi - results_bart_2[[i]]$lo) 
rangeCI_bcf_2 <- sapply(1:100, function(i) results_bcf_2[[i]]$hi - results_bcf_2[[i]]$lo) 

rangeCI_bnp_3 <- sapply(1:100, function(i) model_3_bnp[[i]]$SATE$hi - model_3_bnp[[i]]$SATE$lo) 
rangeCI_mix_3 <- sapply(1:100, function(i) results_mixFA_3[[i]]$hi - results_mixFA_3[[i]]$lo) 
rangeCI_stand_3 <- sapply(1:100, function(i) results_standFA_3[[i]]$hi - results_standFA_3[[i]]$lo) 
rangeCI_bart_3 <- sapply(1:100, function(i) results_bart_3[[i]]$hi - results_bart_3[[i]]$lo) 
rangeCI_bcf_3 <- sapply(1:100, function(i) results_bcf_3[[i]]$hi - results_bcf_3[[i]]$lo) 

rangeCI_bnp_4 <- sapply(1:100, function(i) model_4_bnp[[i]]$SATE$hi - model_4_bnp[[i]]$SATE$lo) 
rangeCI_mix_4 <- sapply(1:100, function(i) results_mixFA_4[[i]]$hi - results_mixFA_4[[i]]$lo) 
rangeCI_stand_4 <- sapply(1:100, function(i) results_standFA_4[[i]]$hi - results_standFA_4[[i]]$lo) 
rangeCI_bart_4 <- sapply(1:100, function(i) results_bart_4[[i]]$hi - results_bart_4[[i]]$lo) 
rangeCI_bcf_4 <- sapply(1:100, function(i) results_bcf_4[[i]]$hi - results_bcf_4[[i]]$lo) 


# COVERAGE
coverage_var<- function(hi,lo,true){
  lo_check <- (true >= lo)
  hi_check <- (true <= hi)
  return(lo_check*hi_check)
}

# true= overall
#cov_bnp_1 <- sapply(1:100, function(i) coverage_var(model_1_bnp[[i]]$SATE$hi, model_1_bnp[[i]]$SATE$lo, true_CE_1))
#cov_bnp_1 <- rowMeans(cov_bnp_1)
#cov_mix_1 <- sapply(1:100, function(i) coverage_var(results_mixFA_1[[i]]$hi, results_mixFA_1[[i]]$lo, true_CE_1))
#cov_mix_1 <- rowMeans(cov_mix_1)
#cov_stand_1 <- sapply(1:100, function(i) coverage_var(results_standFA_1[[i]]$hi, results_standFA_1[[i]]$lo, true_CE_1))
#cov_stand_1 <- rowMeans(cov_stand_1)
#cov_bart_1 <- sapply(1:100, function(i) coverage_var(results_bart_1[[i]]$hi, results_bart_1[[i]]$lo, true_CE_1))
#cov_bart_1 <- rowMeans(cov_bart_1)
#cov_bcf_1 <- sapply(1:100, function(i) coverage_var(results_bcf_1[[i]]$hi, results_bcf_1[[i]]$lo, true_CE_1))
#cov_bcf_1 <- rowMeans(cov_bcf_1)

# true= each sample
cov_bnp_1 <- sapply(1:100, function(i) coverage_var(model_1_bnp[[i]]$SATE$hi, model_1_bnp[[i]]$SATE$lo, est_CE_1[,i]))
cov_mix_1 <- sapply(1:100, function(i) coverage_var(results_mixFA_1[[i]]$hi, results_mixFA_1[[i]]$lo, est_CE_1[,i]))
cov_stand_1 <- sapply(1:100, function(i) coverage_var(results_standFA_1[[i]]$hi, results_standFA_1[[i]]$lo, est_CE_1[,i]))
cov_bart_1 <- sapply(1:100, function(i) coverage_var(results_bart_1[[i]]$hi, results_bart_1[[i]]$lo, est_CE_1[,i]))
cov_bcf_1 <- sapply(1:100, function(i) coverage_var(results_bcf_1[[i]]$hi, results_bcf_1[[i]]$lo, est_CE_1[,i]))
table_1 <- cbind(rowMeans(cov_bnp_1),rowMeans(cov_mix_1),rowMeans(cov_stand_1), 
                 rowMeans(cov_bart_1), rowMeans(cov_bcf_1))

cov_bnp_2 <- sapply(1:100, function(i) coverage_var(model_2_bnp[[i]]$SATE$hi, model_2_bnp[[i]]$SATE$lo, est_CE_2[,i]))
cov_mix_2 <- sapply(1:100, function(i) coverage_var(results_mixFA_2[[i]]$hi, results_mixFA_2[[i]]$lo, est_CE_2[,i]))
cov_stand_2 <- sapply(1:100, function(i) coverage_var(results_standFA_2[[i]]$hi, results_standFA_2[[i]]$lo, est_CE_2[,i]))
cov_bart_2 <- sapply(1:100, function(i) coverage_var(results_bart_2[[i]]$hi, results_bart_2[[i]]$lo, est_CE_2[,i]))
cov_bcf_2 <- sapply(1:100, function(i) coverage_var(results_bcf_2[[i]]$hi, results_bcf_2[[i]]$lo, est_CE_2[,i]))
table_2 <- cbind(rowMeans(cov_bnp_2),rowMeans(cov_mix_2),rowMeans(cov_stand_2), 
                 rowMeans(cov_bart_2), rowMeans(cov_bcf_2))

cov_bnp_3 <- sapply(1:100, function(i) coverage_var(model_3_bnp[[i]]$SATE$hi, model_3_bnp[[i]]$SATE$lo, est_CE_3[,i]))
cov_mix_3 <- sapply(1:100, function(i) coverage_var(results_mixFA_3[[i]]$hi, results_mixFA_3[[i]]$lo, est_CE_3[,i]))
cov_stand_3 <- sapply(1:100, function(i) coverage_var(results_standFA_3[[i]]$hi, results_standFA_3[[i]]$lo, est_CE_3[,i]))
cov_bart_3 <- sapply(1:100, function(i) coverage_var(results_bart_3[[i]]$hi, results_bart_3[[i]]$lo, est_CE_3[,i]))
cov_bcf_3 <- sapply(1:100, function(i) coverage_var(results_bcf_3[[i]]$hi, results_bcf_3[[i]]$lo, est_CE_3[,i]))
table_3 <- cbind(rowMeans(cov_bnp_3),rowMeans(cov_mix_3),rowMeans(cov_stand_3), 
                 rowMeans(cov_bart_3), rowMeans(cov_bcf_3))

cov_bnp_4 <- sapply(1:100, function(i) coverage_var(model_4_bnp[[i]]$SATE$hi, model_4_bnp[[i]]$SATE$lo, est_CE_4[,i]))
cov_mix_4 <- sapply(1:100, function(i) coverage_var(results_mixFA_4[[i]]$hi, results_mixFA_4[[i]]$lo, est_CE_4[,i]))
cov_stand_4 <- sapply(1:100, function(i) coverage_var(results_standFA_4[[i]]$hi, results_standFA_4[[i]]$lo, est_CE_4[,i]))
cov_bart_4 <- sapply(1:100, function(i) coverage_var(results_bart_4[[i]]$hi, results_bart_4[[i]]$lo, est_CE_4[,i]))
cov_bcf_4 <- sapply(1:100, function(i) coverage_var(results_bcf_4[[i]]$hi, results_bcf_4[[i]]$lo, est_CE_4[,i]))
table_4 <- cbind(rowMeans(cov_bnp_4),rowMeans(cov_mix_4),rowMeans(cov_stand_4), 
                 rowMeans(cov_bart_4), rowMeans(cov_bcf_4))





#####################################################################

# PLOTS
col=c("#9B1202","#D87D0D","#F2AB26","#0C6CCC","#7DBEFF")
list_model=c("BAY-CAT-FM ","CausalFA","StandardFA","BART","BCF")

boxplot_models_general<-function(data, xlab_name, ylab_name, pdf=FALSE){
  dim_Y=length(data)/n_sample/length(list_model)
  
  bias_boxplot=as.data.frame(cbind(Xi=data,
                                   Q=rep(list_model,
                                         each=dim_Y*n_sample),
                                   cov=rep(paste0("Y ",c(1:dim_Y)),n_sample*length(list_model))))
  bias_boxplot$Q=factor(bias_boxplot$Q)
  bias_boxplot$Q=ordered(bias_boxplot$Q, 
                         levels =list_model)
  bias_boxplot$cov=factor(bias_boxplot$cov)
  bias_boxplot$cov=ordered(bias_boxplot$cov, levels=paste0("Y ",c(1:dim_Y)))
  bias_boxplot$Xi=as.numeric(bias_boxplot$Xi)
  
  list_name_var <- setNames(
    as.expression(lapply(seq_len(dim_Y), function(i) bquote(Y[.(i)]))),
    paste("Y", seq_len(dim_Y))
  )
  
  p <- ggplot(bias_boxplot, aes(x=cov, y=Xi, fill=Q, color=Q, alpha=0.2)) + 
    scale_fill_manual(values=col, name="models:")+   ####REMOVE FOR standard color
    scale_color_manual(values=col, name="")+   ####REMOVE FOR standard color
    geom_boxplot(lwd=0.3,fatten = 1.5, outlier.size = 0.3)+
    scale_x_discrete(labels = list_name_var) +
    theme(panel.background = element_rect(fill='white'),
          plot.background = element_rect(fill ="white"),
          #panel.grid.minor = element_line(color = "grey"),
          axis.title = element_text(size=14),
          legend.position = "top",
          legend.text=element_text(size=10),
          legend.title = element_text(size = 10),
          plot.title = element_text(hjust = 0.2),
          title =element_text(size=18),
          legend.background = element_rect(fill='transparent'),
          panel.grid.major = element_line(color = "grey",size = 0.1))+
    ylab(ylab_name) +
    xlab(xlab_name) +
    labs(fill = "") +
    guides(color = FALSE, alpha = FALSE)
  
  if (min(bias_boxplot$Xi)<0) {
    p <- p + geom_hline(yintercept = 0, col="black",linetype = "dashed", size=0.4)
  }
  
  if(pdf==TRUE){
    pdf(file=paste0(xlab_name, "_", ylab_name, ".pdf"),width=10, height=6)
    print(p)
    dev.off()
  } else {
    print(p)
  }
}

setwd("~/Documents/PROJECTS/CIBB26_Roberta/final code/plot")
boxplot_models_general(data=c(bias_bnp_1, bias_mix_1, bias_stand_1,
                              bias_bart_1, bias_bcf_1),
                       xlab_name="Scenario 1", ylab_name="Bias", pdf=TRUE)
boxplot_models_general(data=c(bias_bnp_2, bias_mix_2, bias_stand_2,
                              bias_bart_2, bias_bcf_2),
                       xlab_name="Scenario 2", ylab_name="Bias", pdf=TRUE)
boxplot_models_general(data=c(bias_bnp_3, bias_mix_3, bias_stand_3,
                              bias_bart_3, bias_bcf_3),
                       xlab_name="Scenario 3", ylab_name="Bias", pdf=TRUE)
boxplot_models_general(data=c(bias_bnp_4, bias_mix_4, bias_stand_4,
                              bias_bart_4, bias_bcf_4),
                       xlab_name="Scenario 4", ylab_name="Bias", pdf=TRUE)


boxplot_models_general(data=c(rangeCI_bnp_1, rangeCI_mix_1, rangeCI_stand_1,
                              rangeCI_bart_1, rangeCI_bcf_1),
                       xlab_name="Scenario 1", ylab_name="rangeCI", pdf=TRUE)
boxplot_models_general(data=c(rangeCI_bnp_2, rangeCI_mix_2, rangeCI_stand_2,
                              rangeCI_bart_2, rangeCI_bcf_2),
                       xlab_name="Scenario 2", ylab_name="rangeCI", pdf=TRUE)
boxplot_models_general(data=c(rangeCI_bnp_3, rangeCI_mix_3, rangeCI_stand_3,
                              rangeCI_bart_3, rangeCI_bcf_3),
                       xlab_name="Scenario 3", ylab_name="rangeCI", pdf=TRUE)
boxplot_models_general(data=c(rangeCI_bnp_4, rangeCI_mix_4, rangeCI_stand_4,
                              rangeCI_bart_4, rangeCI_bcf_4),
                       xlab_name="Scenario 4", ylab_name="rangeCI", pdf=TRUE)



dotsplots_models_general<-function(table, xlab_name, ylab_name,line_95=FALSE, pdf=FALSE){
  dim_Y=dim(table)[1]
  
  dataset_plot=as.data.frame(cbind(Xi=c(table),
                                   Q=rep(list_model, each=dim_Y),
                                   cov=rep(paste0("Y",c(1:dim_Y)),length(list_model))))
  dataset_plot$Q=factor(dataset_plot$Q)
  dataset_plot$Q=ordered(dataset_plot$Q, 
                         levels =list_model)
  dataset_plot$cov=factor(dataset_plot$cov)
  dataset_plot$cov=ordered(dataset_plot$cov, levels=paste0("Y",c(1:dim_Y)))
  dataset_plot$Xi=as.numeric(dataset_plot$Xi)
  
  p <- ggplot(dataset_plot, aes(x=Q, y=Xi, color=Q, fill=Q)) + 
    scale_fill_manual(values=col, name="models:")+   ####REMOVE FOR standard color
    scale_color_manual(values=col, name="")+   ####REMOVE FOR standard color
    geom_dotplot(binaxis = "y", stackdir = "center", dotsize = 0.5) + 
    scale_x_discrete(labels = list_model) +
    theme(panel.background = element_rect(fill='white'),
          plot.background = element_rect(fill ="white"),
          #panel.grid.minor = element_line(color = "grey"),
          axis.title = element_text(size=14),
          legend.position = "top",
          legend.text=element_text(size=10),
          legend.title = element_text(size = 10),
          plot.title = element_text(hjust = 0.2),
          title =element_text(size=18),
          legend.background = element_rect(fill='transparent'),
          panel.grid.major = element_line(color = "grey",size = 0.1))+
    ylab(ylab_name) +
    xlab(xlab_name) +
    labs(fill = "") +
    guides(color = FALSE)
  
  if (line_95==TRUE) {
    p <- p + geom_hline(yintercept = 0.95, col="black",linetype = "dashed", size=0.4)
  }
  
  if(pdf==TRUE){
    pdf(file=paste0(xlab_name, "_", ylab_name, ".pdf"),width=5, height=6)
    print(p)
    dev.off()
  } else {
    print(p)
  }
}

dotsplots_models_general(table=table_1, xlab_name= "Scenario 1", ylab_name= 'coverage',
                         line_95=TRUE, pdf=TRUE)
dotsplots_models_general(table=table_2, xlab_name= "Scenario 2", ylab_name= 'coverage',
                         line_95=TRUE, pdf=TRUE)
dotsplots_models_general(table=table_3, xlab_name= "Scenario 3", ylab_name= 'coverage',
                         line_95=TRUE, pdf=TRUE)
dotsplots_models_general(table=table_4, xlab_name= "Scenario 4", ylab_name= 'coverage',
                         line_95=TRUE, pdf=TRUE)
