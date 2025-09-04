
###===Figure S7===###

rm (list=ls())
gc()

#====loading data====####

library(ROCit)
library(caret)
library(dplyr)
library(reshape2)

####====Fig. S7====####
setwd('D:/Code/data/Results/Fig5/Fig5C and 5D')
load("test-cohort_name.RData")
load("final_model.RData")

rocplot <- function(data){
  prob <- predict(res[['model']][[which.max(res$auc$ROC)]],data[,-1],type = "prob") 
  pre <- predict(res[['model']][[which.max(res$auc$ROC)]],data[,-1]) 
  test_set <- data.frame(obs = data$response, NR = prob[,'NR'], R = prob[,'R'], pred=pre)
  roc <- ROCit::rocit(score = test_set$NR,
                      class = test_set$obs,
                      negref = 'R')
  plot(roc,legend=F,YIndex = F,col="#2874A6") 
  title(deparse(substitute(data)))
  text(x=0.5,y=0.6,labels = paste0("AUC: ",round(roc$AUC,2), " (95%CI: ",round(as.numeric(ciAUC(roc)[5]),2),'-',round(as.numeric(ciAUC(roc)[6]),2),")"))
  
}
cohort <- unique(edat$batch)
cohort

#Fig.S7
par(mfrow = c(2, 3))
rocplot(edat[edat$batch == cohort[1],]) #Riaz_SKCM_pre_aPD1
rocplot(edat[edat$batch == cohort[2],]) #Van_SKCM_pre_aPD1
rocplot(edat[edat$batch == cohort[3],]) #Kim_GC_pre_aPD1
rocplot(edat[edat$batch == cohort[4],]) #Snyder_UC_pre_aPDL1

