
###===Figure 7===###

rm (list=ls())
gc()

#====loading data====####

library(Hmisc)
library(grid)
library(lattice)
library(Formula)
library(ggplot2) 
library(rms)
library(survival)
library(stringr)
library(tidyr)
library(nomogramFormula)
library(caret)
library(data.table)
library(survival)
library(survminer)
library(TCGAbiolinks)
library(ggplot2)
library(timeROC)

####====Fig. 7A====####
xishu<-read.table('D:/Code/Data/Results/Fig6/Fig6A and 6B/17mutilCox_coef.txt',
                  header=T,sep='\t')
load("D:/TCGA-pancancer-exp+stage+survival.RData")
data <- expernew[,colnames(expernew) %in% c('cancer_type','tumor_stage','stage','OS','OS.time',xishu$gene)]

#calculate score
texp<-t(data[,-c(1:5)])
score<-matrix(0,1,ncol(texp))
colnames(score)<-colnames(texp)
rownames(score)<-"cox_score"

for(j in 1:ncol(texp)){
  bb= texp[1,j]*xishu[rownames(texp)[1]==xishu$gene,2]
  for(i in 2:nrow(texp)){
    aa= texp[i,j]*xishu[rownames(texp)[i]==xishu$gene,2]
    bb= bb+aa
  }
  score[1,j]<-bb
}
score<-as.data.frame(t(score))
score <- tibble::rownames_to_column(score, "sample")
data2 <- tibble::rownames_to_column(data, "sample")
merexp<-merge(data2[,1:6],score,by='sample')
colnames(merexp)[2]<-'tumor_stage2'
setwd("D:/Code/data/Results/Fig7/Fig7A and 7B")
#write.table(merexp,'cox_score+stage+survival.txt',col.names=T,row.names=F,sep='\t',quote=F)

merexp$tumor_stage2 <- ifelse(merexp$tumor_stage2 == "stageIV", 4,
                              ifelse(merexp$tumor_stage2 == "stageIII", 3,
                                     ifelse(merexp$tumor_stage2 == "stageII", 2, 1)))
write.table(merexp,'cox_score+stage(number)+survival.txt',col.names=T,row.names=F,sep='\t',quote=F)

#画图
dd=datadist(merexp)
options(datadist="dd") 

mul_cox <- coxph(Surv(OS.time, OS) ~ cox_score + tumor_stage2 , data = merexp)
coxpbc <- cph(Surv(OS.time, OS) ~ cox_score + tumor_stage2, data = merexp, 
              x = T, y = T, surv = T)
print(coxpbc)
surv<-Survival(coxpbc) 

sur1 <- function(x) surv(365, x)   # 1 year
sur2 <- function(x) surv(730, x)   # 2 year
sur3 <- function(x) surv(1095, x)  # 3 year
sur4 <- function(x) surv(1825, x)  # 5 year

nom <- nomogram(coxpbc, 
                fun = list(sur1, sur2, sur3, sur4),  
                fun.at = c(0.95,0.9,0.8,0.7,0.6,0.5,0.4,0.3,0.2,0.1), 
                funlabel = c("1 year survival", "2 years survival", 
                             "3 years survival", "5 years survival")) 
Fig.7A <- plot(nom)
Fig.7A


####====Fig. 7B====####
mul_cox1 <- cph(Surv(OS.time, OS) ~ cox_score + tumor_stage2, data = merexp, 
                x = TRUE, y = TRUE, surv = TRUE, time.inc = 365)
mul_cox2 <- cph(Surv(OS.time, OS) ~ cox_score + tumor_stage2, data = merexp, 
                x = TRUE, y = TRUE, surv = TRUE, time.inc = 730)
mul_cox3 <- cph(Surv(OS.time, OS) ~ cox_score + tumor_stage2, data = merexp, 
                x = TRUE, y = TRUE, surv = TRUE, time.inc = 1095)
mul_cox4 <- cph(Surv(OS.time, OS) ~ cox_score + tumor_stage2, data = merexp, 
                x = TRUE, y = TRUE, surv = TRUE, time.inc = 1825)

# calibrate函数
cal1 <- calibrate(mul_cox1, 
                  cmethod = 'KM',  
                  method = "boot", 
                  u = 365,          
                  m = 1281,    
                  B = 1000)    

cal2 <- calibrate(mul_cox2, 
                  cmethod = 'KM',   
                  method = "boot", 
                  u = 730,          
                  m = 1281,   
                  B = 1000)

cal3 <- calibrate(mul_cox3, 
                  cmethod = 'KM',   
                  method = "boot", 
                  u = 1095,          
                  m = 1281,   
                  B = 1000)

cal4 <- calibrate(mul_cox4, 
                  cmethod = 'KM',   
                  method = "boot", 
                  u = 1825,          
                  m = 1281,   
                  B = 1000)

#calculate nomogram score
# get the formula by the best power using formula_lp
results <- formula_lp(nom)
points <- points_cal(formula = results$formula, lp = coxpbc$linear.predictors)

# get the formula by the best power using formula_rd
results <- formula_rd(nomogram = nom)
merexp$points <- points_cal(formula = results$formula, rd = merexp)
write.table(merexp,'nomogram_score.txt',col.names=T,row.names=F,sep='\t',quote=F)

#画图
par(mar = c(6, 6, 3, 3))
plot(cal1,                         
     lwd=1.8,                      
     lty=1,                         
     conf.int=T,                   
     errbar.col="#2166AC",           
     col="white",                 
     xlim=c(0,1),                  
     ylim=c(0,1),                 
     xlab="Nomogram-Predicted OS",  
     ylab="Actual OS",            
     subtitles = F)                 

lines(cal1[,c('mean.predicted',"KM")], 
      type = 'b', 
      lwd = 1.8, 
      pch = 16, 
      cex = 0.8, 
      col = c("#2166AC")) 

par(new=TRUE)
plot(cal2,
     lwd=1.8,            
     lty=1,        
     conf.int=T,         
     errbar.col="#2E7D32",    
     col="white",            
     xlim=c(0,1),        
     ylim=c(0,1),    
     xlab="Nomogram-Predicted OS",  
     ylab="Actual OS",  
     subtitles = F)
lines(cal2[,c('mean.predicted',"KM")], 
      type = 'b', 
      lwd = 1.8, 
      pch = 16, 
      cex = 0.8, 
      col = c("#2E7D32")) 

par(new=TRUE)
plot(cal3,
     lwd=1.8,            
     lty=1,        
     conf.int=T,         
     errbar.col="#FFB300",    
     col="white",            
     xlim=c(0,1),        
     ylim=c(0,1),    
     xlab="Nomogram-Predicted OS",  
     ylab="Actual OS",  
     subtitles = F)
lines(cal3[,c('mean.predicted',"KM")], 
      type = 'b', 
      lwd = 1.8, 
      pch = 16, 
      cex = 0.8, 
      col = c("#FFB300")) 

par(new=TRUE)
plot(cal4,
     lwd=1.8,            
     lty=1,        
     conf.int=T,         
     errbar.col="red3",    
     col="white",            
     xlim=c(0,1),        
     ylim=c(0,1),    
     xlab="Nomogram-Predicted OS",  
     ylab="Actual OS",  
     subtitles = F)
lines(cal4[,c('mean.predicted',"KM")], 
      type = 'b', 
      lwd = 1.8, 
      pch = 16, 
      cex = 0.8, 
      col = c("red3")) 

box(lwd = 1)
mtext("")
abline(0,1, lty = 3, 
       lwd = 1, 
       col = c("black")) 
legend("bottomright", 
       legend = c("1-year","2-year",
                  "3-year","5-year"), 
       col =c("#2166AC","#2E7D32",
              "#FFB300","red3"), 
       lwd = 2.5,
       cex = 1.2,
       bty = "n")


####====Fig. 7C====####
load("D:/TCGA-pancancer-exp+stage+survival.RData")

#training and validation 
load('D:/training.RData')
load('D:/validation.RData')

info<-fread('D:/Code/data/Results/Fig4/Survival_SupplementalTable_S1_20171025_xena_sp')
exp_train <- tibble::rownames_to_column(training, "sample")
all_train<-merge(info[,c(1,3)],exp_train,by='sample')
exp_validation <- tibble::rownames_to_column(validation, "sample")
all_validation<-merge(info[,c(1,3)],exp_validation,by='sample')
#save(all_train, file='training-cancer_type.RData')
#save(all_validation, file='validation-cancer_type.RData')

nomo_score<-read.table('D:/Code/data/Results/Fig7/Fig7A and 7B/nomogram score.txt',
                       header=T,sep='\t')
table(nomo_score$cancer_type)
load('D:/training-cancer_type.RData')
load('D:/validation-cancer_type.RData')

train<-merge(nomo_score,all_train[,-c(2:4)],by='sample')
validation<-merge(nomo_score,all_validation[,-c(2:4)],by='sample')
#save(train,file='training-cancer+stage+survival+nomo_score.RData') 
#save(validation,file='validation-cancer+stage+survival+nomo_score.RData') 

#单因素cox回归
load('training-cancer+stage+survival+nomo_score.RData')
load('validation-cancer+stage+survival+nomo_score.RData')
train2<-train[,c(1:8)]
validation2<-validation[,c(1:8)]

name<-unique(train$cancer_type)

#TCGA-cancer name
projects=getGDCprojects()
tcga_projects <- projects[grep("^TCGA", projects$id),]
name<-substring(tcga_projects$id,6)

#training
result<-matrix(c("cancer","HR","Low.95.CI","High.95.CI","pvalue"),1,5)
for(i in 1:length(name)){
  exp<- train2[train2$cancer_type==name[i],]
  
  res.cox<-coxph(Surv(OS.time,OS)~ points, data =exp )
  
  resum <- summary(res.cox)
  pvalue <- resum$coefficients[,5]
  hr <- resum$coefficients[,2]

  x=c(name[i],hr,resum$conf.int[,3],resum$conf.int[,4],pvalue)
  result<-rbind(result,x)
}
colnames(result)<-result[1,]
result<-result[-1,]
setwd("D:/Code/data/Results/Fig7/Fig7C")
write.table(result,'training-cox_result.txt',
            col.names=T,row.names=F,sep='\t',quote=F)

#validation
result2<-matrix(c("cancer","HR","Low.95.CI","High.95.CI","pvalue"),1,5)
for(i in 1:length(name)){
  exp<- validation2[validation2$cancer_type==name[i],]
  
  res.cox<-coxph(Surv(OS.time,OS)~ points, data =exp )
  
  resum <- summary(res.cox)
  pvalue <- resum$coefficients[,5]
  hr <- resum$coefficients[,2]

  y=c(name[i],hr,resum$conf.int[,3],resum$conf.int[,4],pvalue)
  result2<-rbind(result2,y)
}
colnames(result2)<-result2[1,]
result2<-result2[-1,]
write.table(result2,'validation-cox_result.txt',
            col.names=T,row.names=F,sep='\t',quote=F)

#画图
setwd("D:/Code/data/Results/Fig7/Fig7C")
train_res<-read.table("training-cox_result.txt",header=T,sep='\t')
validation_res<-read.table("validation-cox_result.txt",header=T,sep='\t')

#delete cancer with sample<=10
train_res2<-train_res[!train_res$cancer %in% c('TGCT','READ'),]
validation_res2<-validation_res[!validation_res$cancer %in% c('TGCT','READ'),]

data<-train_res2
group<-sort(data$cancer,decreasing = T)
data$cancer<-factor(data$cancer,levels =group)
data$type<-NA
data[which(data$pvalue<0.05),6]<-'sig'
data[which(data$pvalue>0.05),6]<-'non'

#画图
#traiining
Fig.7C <- ggplot(data,aes(x=HR,y=cancer,color=pvalue))+ 
  geom_errorbarh(aes(xmax=High.95.CI,xmin=Low.95.CI),
                 color="#757575",height=0.2,linewidth=0.6)+
  geom_point(aes(x=HR,y=cancer),size=2,shape=19)+
  geom_vline(xintercept=1,linetype="dashed",linewidth=0.6)+
  scale_x_continuous(limits = c(0.8,1.4))+
  scale_colour_gradientn(colours = c("#FF9800", "#FFB74D","#FFF3E0", "#BCAAA4"))+
  ylab("")+xlab("Hazard ratios")+
  labs(color="pvalue")+
  theme_bw() +
  theme(axis.text = element_text(size = 8,color='black'))+
  theme(axis.title =element_text(size=10))
Fig.7C
#validation
Fig.7C <- ggplot(data,aes(x=HR,y=cancer,color=type))+ 
  geom_errorbarh(aes(xmax=High.95.CI,xmin=Low.95.CI),
                 color="#757575",height=0.2,linewidth=0.6)+
  geom_point(aes(x=HR,y=cancer),size=2,shape=19)+
  geom_vline(xintercept=1,linetype="dashed",linewidth=0.6)+
  scale_x_continuous(limits = c(0.8,1.4))+
  scale_colour_manual(values = c("#A1887F", "#FFA726"))+ 
  ylab("")+xlab("Hazard ratios")+
  labs(color="pvalue")+
  theme_bw() +
  theme(axis.text = element_text(size = 8,color='black'))+
  theme(axis.title =element_text(size=10))
Fig.7C


####====Fig. 7D====####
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
plotAUCcurve(time_roc_res1, conf.int=TRUE, col="#5499C7") #training-riskscore
plotAUCcurve(time_roc_res3, conf.int=TRUE, col="#5499C7", add=TRUE) #validation-riskscore
plotAUCcurve(time_roc_res2, conf.int=TRUE, col="#FFA726", add=TRUE) #training-nomoscore
plotAUCcurve(time_roc_res4, conf.int=TRUE, col="#FFA726", add=TRUE) #validation-nomoscore

legend("bottomright",c("TCGA train(Risk score)", "TCGA test(Risk score)",
                       "TCGA train(Nomo score)", "TCGA test(Nomo score)"), 
       col = c("#5499C7","#5499C7","#FFA726","#FFA726"), 
       lty=1, lwd=2, cex=1, bty = "n")
Fig.7C

####====Fig. 7E====####
setwd("D:/Code/data/Results/Fig7/Fig7D")
dat1<-read.table('GSE72094-画图数据.txt',header=T,sep='\t')
dat2<-read.table('GSE30219-画图数据.txt',header=T,sep='\t')

#Riskscore
time_roc_res1 <- timeROC(
  T = dat1$OS.time/(365.5/12), 
  delta = dat1$OS,
  marker = dat1$cox_score,
  cause = 1,
  weighting="marginal",
  times = c(12,24,36,60),
  ROC = TRUE,
  iid = TRUE
)

time_roc_res2 <- timeROC(
  T = dat2$OS.time/(365.5/12),
  delta = dat2$OS,
  marker = dat2$cox_score,
  cause = 1,
  weighting="marginal",
  times = c(12,24,36,60),
  ROC = TRUE,
  iid = TRUE
)

#Nomoscore
time_roc_res3 <- timeROC(
  T = dat1$OS.time/(365.5/12), 
  delta = dat1$OS,
  marker = dat1$points,
  cause = 1,
  weighting="marginal",
  times = c(12,24,36,60),
  ROC = TRUE,
  iid = TRUE
)

time_roc_res4 <- timeROC(
  T = dat2$OS.time/(365.5/12), 
  delta = dat2$OS,
  marker = dat2$points,
  cause = 1,
  weighting="marginal",
  times = c(12,24,36,60),
  ROC = TRUE,
  iid = TRUE
)

#画图
#riskscore
plotAUCcurve(time_roc_res1, conf.int=F, col="#BCCFD3") #GSE72094
plotAUCcurve(time_roc_res2, conf.int=F, col="#FB8C00", add=TRUE) #GSE30219
#nomoscore
plotAUCcurve(time_roc_res3, conf.int=F, col="#A93226", add=TRUE) #GSE72094
plotAUCcurve(time_roc_res4, conf.int=F, col="#5B6287", add=TRUE) #GSE30219

legend("bottomright",c("GSE72094(Risk score)", "GSE72094(Nomogram)",
                       "GSE30219(Risk score)", "GSE30219(Nomogram)"), 
       col = c("#BCCFD3","#A93226","#FB8C00","#5B6287"), 
       lty=1, lwd=2, cex=1, bty = "n")
Fig.7E

