
###===Figure S5===###

rm (list=ls())
gc()

#====loading data====####

library(data.table)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(RColorBrewer)

####====Fig. S5A====####
dir1 = "D:/33TCGA-HYPSIG_score" 
file_list1 = list.files(path =dir1, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)
dir2 = "D:/GDC-TCGA_expression" 
file_list2 = list.files(path =dir2, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)

score<-read.table(file_list1[1],header=T,sep=",")
colnames(score)[1]<-"sample"
score_new<-score[drop=F,grep("\\.0[1-9]A$", score$sample),]  #tumor sample
#分组
score_group<-as.data.frame(ifelse(score_new$GSVA_score>median(score_new$GSVA_score),'high','low')) #根据样本得分分高低表达组
colnames(score_group)<-"group"
fscore<-cbind(score_new,score_group)
#expression
exp<-fread(file_list2[1],header=T,sep=",")
exp<-as.data.frame(exp)
rownames(exp)<-exp[,1]
exp<-as.data.frame(t(exp[,-1]))
exp_new<-exp[match(score_new$sample, rownames(exp)), ]

mdat<-cbind(fscore,exp_new)
mdat_PDL1<-mdat[,c("sample","GSVA_score","group","CD274")]
cname1<-strsplit(file_list1[1],split="/")[[1]][5]
cname2<-strsplit(cname1,split="\\.")[[1]][1]
mdat_PDL1$cancer<-cname2

for(f in 2:33){
  score<-read.table(file_list1[f],header=T,sep=",")
  colnames(score)[1]<-"sample"
  score_new<-score[drop=F,grep("\\.0[1-9]A$", score$sample),]  #tumor sample

  score_group<-as.data.frame(ifelse(score_new$GSVA_score>median(score_new$GSVA_score),'high','low')) #根据样本得分分高低表达组
  colnames(score_group)<-"group"
  fscore<-cbind(score_new,score_group)

  exp<-fread(file_list2[f],header=T,sep=",")
  exp<-as.data.frame(exp)
  rownames(exp)<-exp[,1]
  exp<-as.data.frame(t(exp[,-1]))
  exp_new<-exp[match(score_new$sample, rownames(exp)), ]
  
  dat<-cbind(fscore,exp_new)
  dat_PDL1<-dat[,c("sample","GSVA_score","group","CD274")] #PDL1-expression
  cname1<-strsplit(file_list1[f],split="/")[[1]][5]
  cname2<-strsplit(cname1,split="\\.")[[1]][1]
  dat_PDL1$cancer<-cname2
  #merge data
  mdat_PDL1<-rbind(mdat_PDL1,dat_PDL1)
}
setwd("D:/Code/data/Results/FigS5")
write.table(mdat_PDL1,"gsva_group-PDL1_exp.txt",
            col.names=T,row.names=F,sep="\t",quote=F)

#画图
Fig.S5A <- ggplot(mdat_PDL1,aes(x = cancer,y = CD274))+
  geom_boxplot(aes(colour=group),position=position_dodge(0.9),
               width=0.75,size=0.5, 
               outlier.size = 0.6)+  
  theme_bw()+   
  theme_classic()+  
  theme(axis.text.x=element_text(size=8,angle = 90,color = "black"))+ 
  theme(axis.text.y=element_text(size=8,color = "black"))+ 
  labs(x=NULL, y = "Expression(transcriptional level)")+
  scale_color_manual(values= c("#5499C7","#FFA726"))+  
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+ 
  stat_compare_means(aes(group = group),method = "wilcox.test",label = "p.signif", 
                     hide.ns = TRUE,label.y = 21.5,size=3) 
Fig.S5A


####====Fig. S5B====####
setwd("D:/Code/Data/Results/FigS5")
load("medianTMB.RData")
load("gsvaSig.RData")

info<-read.table("D:/Code/Data/Results/Fig5/Survival_SupplementalTable_S1_20171025_xena_sp",
                 header=T,fill=T)
p<-matrix(c("CancerType","mHyp.Sig"),1,2)
for(i in 1:nrow(medianTMB)){
  sample<-info[which(info$cancer==medianTMB[i,1]),]
  sample<-sample$sample
  df<-as.data.frame(t(gsvaSig[,colnames(gsvaSig) %in% sample,drop=F]))
  medianvalue<-median(df$MC.Hyp.Sig)
  g<-c(medianTMB[i,1],medianvalue)
  p<-rbind(p,g)
}
colnames(p)<-p[1,]
p<-p[-1,]

dat<-merge(p,medianTMB,by="CancerType")
dat<-dat[,-4]
write.table(dat,"mTMB-mHYP.SIG.txt",col.names=T,row.names=F,sep="\t",quote=F)

#画图
Fig.S5B <- ggplot(dat, aes(x = log10mTMB, y = mHYP.SIG))+
  geom_point(color="#2980B9",size=3)+
  geom_smooth(method = "lm", color = "black", fill = "lightgray")+
  stat_cor(method = "pearson", label.x = 2.1 ,label.y = -0.15)+
  theme_bw()+
  theme(axis.title =element_text(size=10))+
  geom_text_repel(aes(label = CancerType), size = 3.5)
Fig.S5B

