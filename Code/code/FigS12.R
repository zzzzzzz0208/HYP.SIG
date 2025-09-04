
###===Figure S12===###

rm (list=ls())
gc()

#====loading data====####

library(caret)
library(data.table)
library(limma)
library(survival)
library(survminer)
library(ggplot2)
library(ggpubr)

####====Fig. S12A====####
load("D:/TCGA-pancancer-exp+survival.RData") #df

dat<-df[,colnames(df) %in% c('cancer_type','OS','OS.time','LDHA','SERF2','SLC2A1','NOP53')]

dat$LDHA_group <- ifelse(dat$LDHA > median(dat$LDHA),'high','low')
dat$SERF2_group <- ifelse(dat$SERF2 > median(dat$SERF2),'high','low')
dat$SLC2A1_group <- ifelse(dat$SLC2A1 > median(dat$SLC2A1),'high','low')
write.csv(dat,"TCGA-pancancer_survival+group.csv")

#画图
#datnew<-dat[!dat$OS.time<30,] 
fit1<-survfit(Surv(OS.time,OS)~LDHA_group,data=dat)
fit2<-survfit(Surv(OS.time,OS)~SERF2_group,data=dat)
fit3<-survfit(Surv(OS.time,OS)~SLC2A1_group,data=dat)

Fig.S12A <- ggsurvplot(fit1,
           pval = TRUE, 
           risk.table = TRUE, 
           legend.labs = c("High", "Low"), 
           palette = c("#deac92","#a9bcce")) 
Fig.S12A <- ggsurvplot(fit2,
                       pval = TRUE, 
                       risk.table = TRUE, 
                       legend.labs = c("High", "Low"), 
                       palette = c("#deac92","#a9bcce")) 
Fig.S12A <- ggsurvplot(fit3,
                       pval = TRUE, 
                       risk.table = TRUE, 
                       legend.labs = c("High", "Low"), 
                       palette = c("#deac92","#a9bcce"))
Fig.S12A


####====Fig. S12B====####
dir = "D:/GEO_expression" 
file_list = list.files(path =dir, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)

setwd('D:/Code/data/Results/FigS12/HYP.SIG_expression+lables')
for(f in 1:length(file_list)){
  
  expr<-read.table(file_list[f],header=T,row.names=1,sep=",")
  cname1<-strsplit(file_list[f],split="/")[[1]][8]
  cname2<-strsplit(cname1,split="_")[[1]][1]
  
  ROC.sample<-as.data.frame(t(expr[rownames(expr) %in% c('SLC2A1','LDHA','SERF2','NOP53'),]))
  
  ROC.sample$labels<-NA 
  if(cname2=="GSE147384"){
    ROC.sample[seq(1,nrow(ROC.sample),2),'labels']<-"Normoxia"
    ROC.sample[seq(0,nrow(ROC.sample),2),'labels']<-"Hypoxia"
  }else if(cname2=="GSE34112"){
    ROC.sample[c(7:14),'labels']<-"Normoxia"
    ROC.sample[c(1:6,15,16),'labels']<-"Hypoxia"
  }else if(cname2=="GSE67549"){
    ROC.sample[seq(0,nrow(ROC.sample),2),'labels']<-"Normoxia"
    ROC.sample[seq(1,nrow(ROC.sample),2),'labels']<-"Hypoxia"
  }else if(cname2=="GSE70805"){
    ROC.sample[c(1:3),'labels']<-"Normoxia"
    ROC.sample[c(4:9),'labels']<-"Hypoxia"
  }else if(cname2=="GSE3188"){  #GPL96+GPL2507
    ROC.sample[c(1:3,7:8),'labels']<-"Normoxia"
    ROC.sample[c(4:6,9:10),'labels']<-"Hypoxia"
  }
  write.csv(ROC.sample,paste0(cname2,'.csv'))
}

#画图
setwd('D:/Code/data/Results/FigS12/HYP.SIG_expression+lables')
exp<-read.table('GSE3188.csv',header=T,row.names=1,sep=',')

groups<-list(c("Normoxia","Hypoxia"))

Fig.S12B <- ggplot(exp, aes(x = labels, y = SLC2A1, fill = labels)) + 
  geom_boxplot(size=0.4,width=0.4,linetype="dashed") +
  stat_boxplot(aes(ymin = after_stat(lower), ymax = after_stat(upper)),
               outlier.fill="white",outlier.color="white",
               width=0.4,size=0.4)+  
  stat_boxplot(geom = "errorbar",aes(ymin=..ymax..),width=0.1,color="black")+
  stat_boxplot(geom = "errorbar",aes(ymax=..ymin..),width=0.1,color="black")+
  scale_fill_manual(values = c("#deac92","#a9bcce"))+ 
  stat_compare_means(comparisons=groups,
                     label = "p.format", size=2,
                     label.y= 12,
                     method = "t.test")+ 
  theme(axis.text =element_text(size=8,color="black"))+
  ylab("Expression")+xlab(NULL)+
  theme(legend.position = "none") 
Fig.S12B

