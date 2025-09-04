
###===Figure S10===###

rm (list=ls())
gc()

#====loading data====####

library(timeROC)
library(survival)

####====Fig. S10A and S10B====####
load('D:/training-cancer_type.RData')
load('D:/validation-cancer_type.RData')

setwd("D:/Code/data/Results/Fig7/Fig7A and 7B")
riskscore<-read.table('cox_score+stage(number)+survival.txt',header=T,sep='\t')
nomoscore<-read.table('nomogram score.txt',header=T,sep='\t')

train<-merge(nomoscore,all_train[,-c(2:4)],by='sample')
validation<-merge(nomoscore,all_validation[,-c(2:4)],by='sample')
train2<-train[,c(1:8)]
validation2<-validation[,c(1:8)]
setwd("D:/Code/data/Results/Fig7/Fig7A and 7B")
write.table(train2,'画图数据_training.txt',
            col.names=T,row.names=F,sep='\t',quote=F)
write.table(validation2,'画图数据_validation.txt',
            col.names=T,row.names=F,sep='\t',quote=F)

#training
#Riskscore
time_roc_res1 <- timeROC(
  T = train2$OS.time/(365.5/12), 
  delta = train2$OS,
  marker = train2$cox_score,
  cause = 1,
  weighting="marginal",
  times = c(12,24,36,60),
  ROC = TRUE,
  iid = TRUE
)
#Nomoscore
time_roc_res2 <- timeROC(
  T = train2$OS.time/(365.5/12), 
  delta = train2$OS,
  marker = train2$points,
  cause = 1,
  weighting="marginal",
  times = c(12,24,36,60),
  ROC = TRUE,
  iid = TRUE
)

#validation
#Riskscore
time_roc_res3 <- timeROC(
  T = validation2$OS.time/(365.5/12), 
  delta = validation2$OS,
  marker = validation2$cox_score,
  cause = 1,
  weighting="marginal",
  times = c(12,24,36,60),
  ROC = TRUE,
  iid = TRUE
)
#Nomoscore
time_roc_res4 <- timeROC(
  T = validation2$OS.time/(365.5/12), 
  delta = validation2$OS,
  marker = validation2$points,
  cause = 1,
  weighting="marginal",
  times = c(12,24,36,60),
  ROC = TRUE,
  iid = TRUE
)

#画图
#Fig.S10A
pdf('TCGA train(Risk score).pdf',height=6,width=6)
plot(time_roc_res1, time=12, col = "#FFA726", title = FALSE)
plot(time_roc_res1, time=24, col = "#AF7AC5", title = FALSE,add=TRUE)
plot(time_roc_res1, time=36, col = "#EF5350", title = FALSE,add=TRUE)
plot(time_roc_res1, time=60, col = "#5499C7", title = FALSE,add=TRUE)

legend("bottomright",c(paste0('AUC of 12-months survival:',round(time_roc_res1$AUC[1],2)), 
                       paste0('AUC of 24-months survival:',round(time_roc_res1$AUC[2],2)),
                       paste0('AUC of 36-months survival:',round(time_roc_res1$AUC[3],2)), 
                       paste0('AUC of 60-months survival:',round(time_roc_res1$AUC[4],2))), 
       col = c("#FFA726","#AF7AC5","#EF5350","#5499C7"), 
       lty=1, lwd=2, cex=1, bty = "n")
#
pdf('TCGA test(Risk score).pdf',height=6,width=6)
plot(time_roc_res3, time=12, col = "#FFA726", title = FALSE)
plot(time_roc_res3, time=24, col = "#AF7AC5", title = FALSE,add=TRUE)
plot(time_roc_res3, time=36, col = "#EF5350", title = FALSE,add=TRUE)
plot(time_roc_res3, time=60, col = "#5499C7", title = FALSE,add=TRUE)

legend("bottomright",c(paste0('AUC of 12-months survival:',round(time_roc_res3$AUC[1],2)), 
                       paste0('AUC of 24-months survival:',round(time_roc_res3$AUC[2],2)),
                       paste0('AUC of 36-months survival:',round(time_roc_res3$AUC[3],2)), 
                       paste0('AUC of 60-months survival:',round(time_roc_res3$AUC[4],2))), 
       col = c("#FFA726","#AF7AC5","#EF5350","#5499C7"), 
       lty=1, lwd=2, cex=1, bty = "n")

#Fig.S10B
pdf('TCGA train(Nomogram).pdf',height=6,width=6)
plot(time_roc_res2, time=12, col = "#FFA726", title = FALSE)
plot(time_roc_res2, time=24, col = "#AF7AC5", title = FALSE,add=TRUE)
plot(time_roc_res2, time=36, col = "#EF5350", title = FALSE,add=TRUE)
plot(time_roc_res2, time=60, col = "#5499C7", title = FALSE,add=TRUE)

legend("bottomright",c(paste0('AUC of 12-months survival:',round(time_roc_res2$AUC[1],2)), 
                       paste0('AUC of 24-months survival:',round(time_roc_res2$AUC[2],2)),
                       paste0('AUC of 36-months survival:',round(time_roc_res2$AUC[3],2)), 
                       paste0('AUC of 60-months survival:',round(time_roc_res2$AUC[4],2))), 
       col = c("#FFA726","#AF7AC5","#EF5350","#5499C7"), 
       lty=1, lwd=2, cex=1, bty = "n")
#
pdf('TCGA test(Nomogram).pdf',height=6,width=6)
plot(time_roc_res4, time=12, col = "#FFA726", title = FALSE)
plot(time_roc_res4, time=24, col = "#AF7AC5", title = FALSE,add=TRUE)
plot(time_roc_res4, time=36, col = "#EF5350", title = FALSE,add=TRUE)
plot(time_roc_res4, time=60, col = "#5499C7", title = FALSE,add=TRUE)

legend("bottomright",c(paste0('AUC of 12-months survival:',round(time_roc_res4$AUC[1],2)), 
                       paste0('AUC of 24-months survival:',round(time_roc_res4$AUC[2],2)),
                       paste0('AUC of 36-months survival:',round(time_roc_res4$AUC[3],2)), 
                       paste0('AUC of 60-months survival:',round(time_roc_res4$AUC[4],2))), 
       col = c("#FFA726","#AF7AC5","#EF5350","#5499C7"), 
       lty=1, lwd=2, cex=1, bty = "n")

