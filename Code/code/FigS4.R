
###===Figure S4===###

rm (list=ls())
gc()

#====loading data====####

library(GSVA)
library(data.table)
library(ggplot2)
library(ggpubr)
library(RColorBrewer)

####====Fig. S4A and S4B====####
setwd("D:/Code/data/Results/FigS4")
geneset<-read.table("2Hypoxia_geneset.txt",header=T,sep="\t")
geneset[geneset=='']<-NA

dir = "D:/GDC-TCGA_expression" 
file_list = list.files(path =dir, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)
exp<-fread(file_list[1],header=T)
exp<-as.data.frame(exp)
rownames(exp)<-exp[,1]
exp<-exp[,-1]
del<- which(apply(exp==0, 1, sum) > 0.3*ncol(exp))
qexp<- exp[-del,]

t = as.matrix(qexp)          
gs = as.list(geneset)                
gs = lapply(gs, function(x) x[!is.na(x)]) 

score <- gsva(t,gs,method="gsva",kcdf="Gaussian")
mGSVA_score<-as.data.frame(t(score))
cname1<-strsplit(file_list[1],split="/")[[1]][6]
cname2<-strsplit(cname1,split='\\.')[[1]][1]
mGSVA_score$cancer<-cname2

for(f in 2:length(file_list)){
  exp<-fread(file_list[f],header=T)
  exp<-as.data.frame(exp)
  
  rownames(exp)<-exp[,1]
  exp<-exp[,-1]
  del<- which(apply(exp==0, 1, sum) > 0.3*ncol(exp))
  qexp<- exp[-del,]
  
  t = as.matrix(qexp)          
  gs = as.list(geneset)                
  gs = lapply(gs, function(x) x[!is.na(x)]) 
  
  score <- gsva(t,gs,method="gsva",kcdf="Gaussian")
  GSVA_score<-as.data.frame(t(score))
  
  cname1<-strsplit(file_list[f],split="/")[[1]][6]
  cname2<-strsplit(cname1,split='\\.')[[1]][1]
  GSVA_score$cancer<-cname2
  
  mGSVA_score<-rbind(mGSVA_score,GSVA_score)
}
setwd("D:/Code/data/Results/FigS4")
write.csv(mGSVA_score,'TCGA-HYP.SIG+hallmark-GSVA_score.csv')

#画图
Fig.S4A <- ggplot(mGSVA_score,aes(x = cancer,y = HYP.SIG))+ 
  geom_jitter(aes(fill = cancer,colour=cancer),size=1.2,width = 0.12,height = 0.5,
              shape=21,alpha = 0.5)+
  theme_bw()+  
  theme(axis.text.x=element_text(size=12))+  
  labs(x=NULL, y = 'HYP.SIG')+  
  scale_fill_manual(values= c("#8DD3C7","#FFFFB3","#BEBADA","#FB8072","#80B1D3", "#FDB462", "#B3DE69",
                              "#FCCDE5","#D9D9D9","#BC80BD","#CCEBC5","#FFED6F", "#66C2A5", "#FC8D62",
                              "#8DA0CB","#E78AC3", "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3", "#E41A1C",
                              "#C6D2FF", "#4DAF4A", "#984EA3", "#FF7F00", "#FFFF33", "#A65628", "#F781BF",
                              "#999999", "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C"))+ 
  scale_color_manual(values= c("#8DD3C7","#FFFFB3","#BEBADA","#FB8072","#80B1D3", "#FDB462", "#B3DE69",
                               "#FCCDE5","#D9D9D9","#BC80BD","#CCEBC5","#FFED6F", "#66C2A5", "#FC8D62",
                               "#8DA0CB","#E78AC3", "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3", "#E41A1C",
                               "#C6D2FF", "#4DAF4A", "#984EA3", "#FF7F00", "#FFFF33", "#A65628", "#F781BF",
                               "#999999", "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C"))+ 
  theme_classic()+ 
  theme(axis.text.x=element_text(size=8,angle = 90))+ 
  theme(axis.text.y=element_text(size=8))+ 
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()) 
Fig.S4A 

Fig.S4B <- ggplot(mGSVA_score,aes(x = cancer,y = MsigDB_hallmark))+ 
  geom_jitter(aes(fill = cancer,colour=cancer),size=1.2,width = 0.12,height = 0.5,
              shape=21,alpha = 0.5)+
  theme_bw()+  
  theme(axis.text.x=element_text(size=12))+  
  labs(x=NULL, y = 'Hallmark_Hypoxia')+  
  scale_fill_manual(values= c("#8DD3C7","#FFFFB3","#BEBADA","#FB8072","#80B1D3", "#FDB462", "#B3DE69",
                              "#FCCDE5","#D9D9D9","#BC80BD","#CCEBC5","#FFED6F", "#66C2A5", "#FC8D62",
                              "#8DA0CB","#E78AC3", "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3", "#E41A1C",
                              "#C6D2FF", "#4DAF4A", "#984EA3", "#FF7F00", "#FFFF33", "#A65628", "#F781BF",
                              "#999999", "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C"))+ 
  scale_color_manual(values= c("#8DD3C7","#FFFFB3","#BEBADA","#FB8072","#80B1D3", "#FDB462", "#B3DE69",
                               "#FCCDE5","#D9D9D9","#BC80BD","#CCEBC5","#FFED6F", "#66C2A5", "#FC8D62",
                               "#8DA0CB","#E78AC3", "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3", "#E41A1C",
                               "#C6D2FF", "#4DAF4A", "#984EA3", "#FF7F00", "#FFFF33", "#A65628", "#F781BF",
                               "#999999", "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C"))+ 
  theme_classic()+ 
  theme(axis.text.x=element_text(size=8,angle = 90))+  
  theme(axis.text.y=element_text(size=8))+  
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()) 
Fig.S4B


####====Fig. S4C====####
hypsig<-read.table("D:/Code/data/HYP.SIG.txt", header=T,sep="\t")
colnames(hypsig)<-"gene"

exp<-fread('GDC-KIRC_expression.csv',header=T)
exp<-as.data.frame(exp)
rownames(exp)<-exp[,1]
exp<-exp[,-1]
del<- which(apply(exp==0, 1, sum) > 0.3*ncol(exp))  
qexp<- exp[-del,]

t = as.matrix(qexp)         
gs1 = as.list(as.data.frame(c('VEGF','CA9','NDRG1','EGLN3','SLC2A1')))            
gs1 = lapply(gs1, function(x) x[!is.na(x)]) 
score <- gsva(t,gs1,method="gsva",kcdf="Gaussian")
rownames(score)<-'HIF'

gs2 = as.list(hypsig)            
gs2 = lapply(gs2, function(x) x[!is.na(x)]) 
score2 <- gsva(t,gs2,method="gsva",kcdf="Gaussian")
rownames(score2)<-'HYP.SIG'

dat<-as.data.frame(t(rbind(score,score2)))
setwd("D:/Code/data/Results/FigS4")
write.csv(dat,'KIRC-HIF_score+HYP.SIG_score.csv')

#画图
Fig.S4C <- ggplot(dat, aes(x = HIF, y = HYP.SIG))+
  geom_point(color="#5499C7",size=0.7)+
  geom_smooth(method = "lm", color = "#F1948A", fill = "lightgray")+
  stat_cor(method = "spearman", label.x = 0.3 ,label.y = -0.5)+
  theme(axis.title =element_text(size=10))
Fig.S4C

