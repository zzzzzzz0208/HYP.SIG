
###===Figure 3===###

rm (list=ls())
gc()

#====loading data====####

library(corrplot)
library(ggplot2)
library(ggrepel)
library(reshape2)
library(stringr)
library(TCGAbiolinks)
library(maftools)
library(ggsci)
library(ggpubr)
library(RColorBrewer)
library(data.table)
library(dplyr)

####====Fig. 3A====####
dir1 = "D:/overall_CNV_score"
file_list1 = list.files(path =dir1, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)
dir2 = "D:/33TCGA-HYPSIG_score" 
file_list2 = list.files(path =dir2, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)

xiangguan<-matrix(c("cancer","spearman","pvalue"),1,3)
for(f in 1:33){
  CNV_score<-read.table(file_list1[f],header=T,row.names=1,sep=",")
  GSVA_score<-read.table(file_list2[f],header=T,row.names=1,sep=",")

  colnames(CNV_score)<-substr(colnames(CNV_score), 1, 16)
  jiaoji<- intersect(colnames(CNV_score),rownames(GSVA_score)) 
  CNV_new<-subset(CNV_score,select=jiaoji) 
  GSVA_new<-GSVA_score[drop=F,match(jiaoji, rownames(GSVA_score)), ] 
  #save data
  cname1<-strsplit(file_list2[f],split="/")[[1]][6]
  
  #spearman correlation
  cor<-cor.test(as.numeric(CNV_new[1,]),as.numeric(GSVA_new[,1]),method = "spearman",exact=FALSE)
  cname2<-strsplit(cname1,split="\\.")[[1]][1]
  xg=c(cname2,cor$estimate,cor$p.value)
  xiangguan<-rbind(xiangguan,xg)
}
colnames(xiangguan)<-xiangguan[1,]
xiangguan<-as.data.frame(xiangguan[-1,])
xiangguan$fdr<-p.adjust(xiangguan$pvalue,method = "BH")
#save data
setwd("D:/Code/data/Results/Fig3/Fig3A")
write.table(xiangguan,"pancancer_correlation.txt",col.names=T,
            row.names=F,sep="\t",quote=F)
#
dat<-read.table("pancancer_correlation.txt",header=T,sep="\t")
dat$log<- -log10(dat$fdr)
colnames(dat)[5]="-log10(fdr)"
dat$log<- -log10(dat$pvalue)
colnames(dat)[6]="-log10(pvalue)"
dat$type<-NA
for(i in 1:nrow(dat)){
  if(dat[i,2]>0&dat[i,6]>=1.3){
    dat[i,7]<-"pos"  
  }else if(dat[i,2]<0&dat[i,6]>=1.3){
    dat[i,7]<-"neg"
  }else if(dat[i,6]<1.3){
    dat[i,7]<-"non"
  }
}
write.table(dat,"画图数据p0.05.txt",col.names=T,row.names=F,sep="\t",quote=F)
#画图
Fig.3A <- ggplot(dat, aes(x=spearman, y= `-log10(pvalue)`)) + 
  geom_point(aes(colour=type),shape = 16,size=2.5)+
  scale_color_manual(values = c("#01579B","#BDBDBD","#B71C1C"))+
  ylab("Significance(-log10(p-value))")+
  xlab("Correlations with CNV score")+
  geom_hline(aes(yintercept=1.3),colour="#BDBDBD",linetype="dashed",linewidth = 1)+ 
  theme_bw()+ 
  ggrepel::geom_label_repel(aes(label=cancer,colour=type),size=4)+
  theme_classic(base_size=10)+
  theme(axis.title.x = element_text(size = 12))+
  theme(axis.title.y = element_text(size = 12))+
  theme(axis.text.x = element_text(size = 10,colour="black"))+ 
  theme(axis.text.y = element_text(size = 10,colour="black"))
Fig.3A


####====Fig. 3B and Fig.3C====####
library(dplyr)
dir1= "D:/CNV/arm-level_gain"
file_list1 = list.files(path =dir1, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)
dir2= "D:/CNV/arm-level_loss"
file_list2 = list.files(path =dir2, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)
dir3 = "D:/33TCGA-HYPSIG_score" 
file_list3 = list.files(path =dir3, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)

xiangguan1<-matrix(c("Cancer","Cytoband","Pearson","pvalue"),1,4)
xiangguan2<-matrix(c("Cancer","Cytoband","Pearson","pvalue"),1,4)
for(f in 1:33){
  dat_gain<-read.table(file_list1[f],header=T,row.names=1,sep=",")
  dat_loss<-read.table(file_list2[f],header=T,row.names=1,sep=",")
  score<-read.table(file_list3[f],header=T,row.names=1,sep=",")
  if(ncol(dat_gain)==ncol(dat_loss)&ncol(dat_gain)>=100){ 
    gain_NA<-dat_gain[apply(dat_gain, 1, function(y) any(!is.na(y))),]
    loss_NA<-dat_loss[apply(dat_loss, 1, function(y) any(!is.na(y))),]
    num_gain_NA<-as.data.frame(rowSums(is.na(gain_NA))) 
    numloss_NA<-as.data.frame(rowSums(is.na(loss_NA)))
    x<-which(num_gain_NA[,1]>ncol(gain_NA)-3) 
    y<-which(numloss_NA[,1]>ncol(loss_NA)-3)
    if(length(x)!=0){
      gain_NA<-gain_NA[-x,]
    }
    if(length(y)!=0){
      loss_NA<-loss_NA[-y,] 
    }
    cname1<-strsplit(file_list1[f],split="/")[[1]][7]
    cname2<-strsplit(cname1,split="-")[[1]][1]
    #gain
    for(i in 1:nrow(gain_NA)){
      g_cor<-cor.test(as.numeric(gain_NA[i,]),as.numeric(score[,1]),method = "pearson")
      xg1=c(cname2,rownames(gain_NA)[i],g_cor$estimate,g_cor$p.value)
      xiangguan1<-rbind(xiangguan1,xg1)
    }
    #loss
    for(i in 1:nrow(loss_NA)){
      l_cor<-cor.test(as.numeric(loss_NA[i,]),as.numeric(score[,1]),method = "pearson")
      xg2=c(cname2,rownames(loss_NA)[i],l_cor$estimate,l_cor$p.value)
      xiangguan2<-rbind(xiangguan2,xg2)
    }
  }
}
colnames(xiangguan1)<-xiangguan1[1,]
xiangguan1<-as.data.frame(xiangguan1[-1,])
xiangguan1$fdr<-p.adjust(xiangguan1$pvalue,method = "BH")
colnames(xiangguan2)<-xiangguan2[1,]
xiangguan2<-as.data.frame(xiangguan2[-1,])
xiangguan2$fdr<-p.adjust(xiangguan2$pvalue,method = "BH")
#save data
setwd("D:/Code/data/Results/Fig3/Fig3B and 3C")
write.table(xiangguan1,"gain_correlation.txt",col.names=T,
            row.names=F,sep="\t",quote=F)
write.table(xiangguan2,"loss_correlation.txt",col.names=T,
            row.names=F,sep="\t",quote=F)
#pvalue
sigp_cor_gain<-xiangguan1[which(xiangguan1$pvalue<0.05),]
write.table(sigp_cor_gain,"gain_correlation(p0.05).txt",col.names=T,
            row.names=F,sep="\t",quote=F)
sigp_cor_loss<-xiangguan2[which(xiangguan2$pvalue<0.05),]
write.table(sigp_cor_loss,"loss_correlation(p0.05).txt",col.names=T,
            row.names=F,sep="\t",quote=F)

#画图
sigp_cor_gain$Logp<- (-log10(sigp_cor_gain$pvalue))
sigp_cor_gain$Sig<-NA
#-log10(0.05)=1.30;-log10(0.01)=2;-log10(0.001)=3;
for(i in 1:nrow(sigp_cor_gain)){
  if(sigp_cor_gain[i,6]>2&sigp_cor_gain[i,6]<=3){
    sigp_cor_gain[i,7]<-"sig-2"  
  }else if(sigp_cor_gain[i,6]>3){
    sigp_cor_gain[i,7]<-"sig-3"
  }else if(sigp_cor_gain[i,6]>=1.3&sigp_cor_gain[i,6]<=2){
    sigp_cor_gain[i,7]<-"sig-1.3"
  }
}
sigp_cor_loss$Logp<- (-log10(sigp_cor_loss$pvalue))
sigp_cor_loss$Sig<-NA
for(i in 1:nrow(sigp_cor_loss)){
  if(sigp_cor_loss[i,6]>2&sigp_cor_loss[i,6]<=3){
    sigp_cor_loss[i,7]<-"sig-2"  
  }else if(sigp_cor_loss[i,6]>3){
    sigp_cor_loss[i,7]<-"sig-3"
  }else if(sigp_cor_loss[i,6]>=1.3&sigp_cor_loss[i,6]<=2){
    sigp_cor_loss[i,7]<-"sig-1.3"
  }
}
write.table(sigp_cor_gain,"gain-画图数据.txt",col.names=T,row.names=F,sep="\t",quote=F)
write.table(sigp_cor_loss,"loss-画图数据.txt",col.names=T,row.names=F,sep="\t",quote=F)

#画图
group<-as.data.frame(unique(sigp_cor_gain$Cytoband))
group_name<-as.numeric(str_extract(group[,1], "\\d+"))
group<-as.matrix(group[order(group_name),]) 
sigp_cor_gain$Cytoband<- factor(sigp_cor_gain$Cytoband,levels=group) 
group2<-unique(sigp_cor_gain$Cancer)
group2<-rev(group2) 
group2<-as.matrix(group2)
sigp_cor_gain$Cancer<- factor(sigp_cor_gain$Cancer,levels=group2) 
Fig.3B <-ggplot(sigp_cor_gain, aes(x=Cytoband, y=Cancer)) + 
  geom_point(aes(fill=Pearson,size=Sig),shape = 21,color="black",stroke=0.6)+
  scale_fill_gradient2(low = "#01579B", mid="white",high = "#B71C1C",
                       limits = c(min(dat$Pearson), max(dat$Pearson)), 
                       midpoint = 0)+
  scale_size_discrete(range= c(1.5,3.3))+ 
  ylab(NULL)+ xlab(NULL)+
  theme_bw()+ 
  theme(axis.text.x = element_text(size = 8,colour="black",angle = 90))+ 
  theme(axis.text.y = element_text(size = 8,colour="black"))+
  theme(panel.grid.major = element_line(linewidth=0.5)) 
Fig.3B
#
group<-as.data.frame(unique(sigp_cor_loss$Cytoband))
group_name<-as.numeric(str_extract(group[,1], "\\d+"))
group<-as.matrix(group[order(group_name),]) 
sigp_cor_loss$Cytoband<- factor(sigp_cor_loss$Cytoband,levels=group) 
group2<-unique(sigp_cor_loss$Cancer)
group2<-rev(group2) 
group2<-as.matrix(group2)
sigp_cor_loss$Cancer<- factor(sigp_cor_loss$Cancer,levels=group2) 
Fig.3C <-ggplot(sigp_cor_loss, aes(x=Cytoband, y=Cancer)) + 
  geom_point(aes(fill=Pearson,size=Sig),shape = 21,color="black",stroke=0.6)+
  scale_fill_gradient2(low = "#01579B", mid="white",high = "#B71C1C",
                       limits = c(min(dat$Pearson), max(dat$Pearson)), 
                       midpoint = 0)+
  scale_size_discrete(range= c(1.5,3.3))+ 
  ylab(NULL)+ xlab(NULL)+
  theme_bw()+ 
  theme(axis.text.x = element_text(size = 8,colour="black",angle = 90))+ 
  theme(axis.text.y = element_text(size = 8,colour="black"))+
  theme(panel.grid.major = element_line(linewidth=0.5)) 
Fig.3C


####====Fig. 3D====####
dir1 = "D:/TCGA-GDC_TMB" 
file_list1 = list.files(path =dir1, pattern = "*.txt$",recursive = TRUE,full.names = TRUE)
dir2 = "D:/33TCGA-HYPSIG_score" 
file_list2 = list.files(path =dir2, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)

xiangguan<-matrix(c("cancer","pearson","p-value"),1,3)
for(f in 1:33){
  tmb<-read.table(file_list1[f],header=T,sep="\t")
  print(table(as.numeric(substr(tmb$Tumor_Sample_Barcode,14,15))<10))
  score<-read.table(file_list2[f],header=T,row.names=1,sep=",")
  tmb$Tumor_Sample_Barcode<-substr((tmb$Tumor_Sample_Barcode), 1, 16)
  tmb$Tumor_Sample_Barcode<-gsub("-","\\.",tmb$Tumor_Sample_Barcode)
  
  jiaoji=intersect(tmb$Tumor_Sample_Barcode,rownames(score))
  tmb_new<-tmb[match(jiaoji, tmb$Tumor_Sample_Barcode), ]
  score_new<-score[drop=F,match(jiaoji, rownames(score)), ]
  cname1<-strsplit(file_list1[f],split="/")[[1]][5]
  cname2<-strsplit(cname1,split="_")[[1]][1]
  
  #correlation
  cor<-cor.test(as.numeric(tmb_new$total_perMB_log),as.numeric(score_new$GSVA_score),method = "spearman",exact=FALSE)
  xg=c(cname2,cor$estimate,cor$p.value)
  xiangguan<-rbind(xiangguan,xg)
}
colnames(xiangguan)<-xiangguan[1,]
xiangguan<-as.data.frame(xiangguan[-1,])
xiangguan$fdr<-p.adjust(xiangguan$`p-value`,method = "BH")
sig_p <- xiangguan[(xiangguan$`p-value`< 0.05 ),]
sig_f <- xiangguan[(xiangguan$fdr< 0.05 ),]
setwd("D:/Code/data/Results/Fig3/Fig3D")
write.table(xiangguan,"correlation_pancancer.txt",col.names=T,
            row.names=F,sep="\t",quote=F)

#画图数据
dat<-read.table("correlation_pancancer.txt",header=T,sep="\t",check.names = F)
dat$log<- -log10(dat$fdr)
colnames(dat)[5]="-log10(fdr)"
dat$log<- -log10(dat$`p-value`)
colnames(dat)[6]="-log10(pvalue)"

dat$type<-NA
for(i in 1:nrow(dat)){
  if(dat[i,2]>0&dat[i,6]>=1.3){
    dat[i,7]<-"pos"  
  }else if(dat[i,2]<0&dat[i,6]>=1.3){
    dat[i,7]<-"neg"
  }else if(dat[i,6]<1.3){
    dat[i,7]<-"non"
  }
}
setwd("D:/Code/data/Results/Fig3/Fig3D")
write.table(dat,"画图数据p0.05.txt",col.names=T,row.names=F,sep="\t",quote=F)

#画图
Fig.3D <- ggplot(dat, aes(x=spearman, y=`-log10(pvalue)`)) +  
  geom_point(aes(colour=type),shape = 16,size=2.5)+
  scale_color_manual(values = c("#01579B","#BDBDBD","#B71C1C"))+ 
  ylab("Significance(-log10(p-value))")+
  xlab("Correlations with mutation load")+
  geom_hline(aes(yintercept=1.3),colour="#BDBDBD",linetype="dashed",linewidth = 1)+ 
  theme_bw()+ 
  ggrepel::geom_label_repel(aes(label=cancer,colour=type),size=4)+
  theme_classic(base_size=10)+
  theme(axis.title.x = element_text(size = 12))+ 
  theme(axis.title.y = element_text(size = 12))+
  theme(axis.text.x = element_text(size = 10,colour="black"))+ 
  theme(axis.text.y = element_text(size = 10,colour="black"))
Fig.3D


####====Fig. 3E and Fig.3F====####
setwd('D:/Code/data/Results/Fig3/Fig3E and 3F')
load(file = "TCGA-LUAD_SNP.Rdata")
maf<-read.maf(data) 
sample_mut_sum<-getSampleSummary(maf) 
gene_mut_sum<-getGeneSummary(maf)
getClinicalData(maf) 

#基于high/low-HYP.SIG score分组
score<-read.table("TCGA_LUAD-HYPSIG_score.csv",header=T,row.names=1,sep=",")
rownames(score)<-gsub("\\.", "-", rownames(score)) 
data$Tumor_Sample_Barcode<-substr((data$Tumor_Sample_Barcode), 1, 16)

jiaoji=intersect(data$Tumor_Sample_Barcode,rownames(score)) 
score_new<-score[drop=F,match(jiaoji, rownames(score)), ] 
exp_new<-data[which(data$Tumor_Sample_Barcode%in%jiaoji),] 
name<-unique(exp_new$Tumor_Sample_Barcode) 

#画图数据
exp_new$score<-NA
for(i in 1:nrow(exp_new)){
  exp_new[i,ncol(exp_new)]=score_new[which(rownames(score_new)==exp_new[i,17]),1]
}
group<-exp_new$score>median(exp_new$score)
group<-as.data.frame(as.numeric(group)) 
dat<-cbind(group[,1],exp_new) 
colnames(dat)[1]<-"group"
high_score<-dat[which(dat$group=="1"),] #high-HYP.SIG
low_score<-dat[which(dat$group=="0"),]  #low-HYP.SIG
#save data
#save(high_score,file = 'High_score.Rdata')
#save(low_score,file = 'Low_score.Rdata')

#画图
load(file = "High_score.Rdata")
maf_high<-read.maf(high_score) 
load(file = "Low_score.Rdata")
maf_low<-read.maf(low_score) 

vc_cols= RColorBrewer::brewer.pal(n = 8, name = 'Paired')
print(vc_cols) 
names(vc_cols) <- c(
  'Frame_Shift_Del',
  'Missense_Mutation',
  'Nonsense_Mutation',
  'Multi_Hit',
  'Frame_Shift_Ins',
  'In_Frame_Ins',
  'Splice_Site',
  'In_Frame_Del'
)
#Fig.3E
oncoplot(maf = maf_high, colors = vc_cols, top = 10)
#Fig.3F
oncoplot(maf = maf_low, colors = vc_cols, top = 10)


####====Fig. 3G====####
setwd("D:/Code/data/Results/Fig3/Fig3G")
MSI_dat<-read.table("pancancer_MSI_score.txt",header=T,sep="\t")

dir = "D:/33TCGA-HYPSIG_score" 
file_list = list.files(path =dir, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)

score<-read.table(file_list[1],header=T,sep=",")
colnames(score)[1]<-"sample"
score_new<-score[drop=F,grep("0[1-9]A$", score$sample),]  #tumor sample
score_group<-as.data.frame(ifelse(score_new$GSVA_score>median(score_new$GSVA_score),'high','low')) 
colnames(score_group)<-"group"
fscore<-cbind(score_new,score_group)
fscore$sample <- gsub("\\.", "-", substr(fscore$sample,1,12))
colnames(fscore)[1]<-colnames(MSI_dat)[1]
mdat<-merge(fscore,MSI_dat,by="Patient_id")

for(f in 2:33){
  score<-read.table(file_list[f],header=T,sep=",")
  colnames(score)[1]<-"sample"
  score_new<-score[drop=F,grep("0[1-9]A$", score$sample),]  
  score_group<-as.data.frame(ifelse(score_new$GSVA_score>median(score_new$GSVA_score),'high','low')) 
  colnames(score_group)<-"group"
  fscore<-cbind(score_new,score_group)
  fscore$sample <- gsub("\\.", "-", substr(fscore$sample,1,12))
  colnames(fscore)[1]<-colnames(MSI_dat)[1]
  dat<-merge(fscore,MSI_dat,by="Patient_id")

  mdat<-rbind(mdat,dat)
}
write.table(mdat,"gsva_group-MSI(tumor).txt",col.names=T,row.names=F,sep="\t",quote=F)

#画图
msi<-mdat[which(mdat$Cancer=='LUAD'),]
colnames(msi)[3]<-'GSVA_group'
Fig.3G <- ggplot(msi,aes(x=GSVA_group,y=MSI_score,fill=factor(GSVA_group)))+ 
  stat_boxplot(geom="errorbar",width=0.18,color="black")+
  geom_boxplot(width = 0.5,
               outlier.shape = NA,
               outlier.colour = NA, 
               position = position_dodge(width=0.9))+ 
  geom_jitter(aes(color=factor(GSVA_group)),alpha=0.8,
              width =0.15,shape = 19,size=0.6)+ 
  scale_color_manual(values = c("high" = "#78281F", "low" = "#154360"))+
  scale_fill_manual(values=c("#D98880","#87AFC6"))+ 
  theme_classic()+  
  theme(axis.text.x=element_text(size=8,color = "black"))+  
  theme(axis.text.y=element_text(size=8,color = "black"))+  
  xlab(NULL)+
  ylab("MSI")+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+ 
  stat_compare_means(aes(group = GSVA_group),method = "wilcox.test",label.y = 0.5) 
Fig.3G


####====Fig. 3H and 3I====####
load("D:/Code/data/Results/Fig3/Fig3H/Stemness_index.rda") 
dir = "D:/GDC-TCGA_expression" 
file_list = list.files(path =dir, pattern = "*.csv$",recursive = TRUE,full.names = TRUE) 

setwd("D:/Code/data/Results/Fig3/Fig3H/33cancer_mRNAsi")
for(f in 1:length(file_list)){
  exp<-fread(file_list[f],header = T,sep = ",")
  exp<-as.data.frame(exp)
  rownames(exp)<-exp[,1]
  exp<-exp[,-1]
  
  common <- intersect(mRNAsi$HUGO, rownames(exp))
  X <- exp[common, ]
  w <- filter(mRNAsi, HUGO %in% common)
  w$Weight<-as.numeric(w$Weight)
  score <- apply(X, 2, function(z) {cor(z, w$Weight, method="sp", use="complete.obs")})
  score <- score - min(score)
  score <- score / max(score)
  score <- as.data.frame(score)
  score <- tibble::rownames_to_column(score, "sample")
  colnames(score)[2] <- "mRNAsi"
  #save data
  cname1<-strsplit(file_list[f],split="/")[[1]][5]
  cname2<-strsplit(cname1,split="\\.")[[1]][1]
  name<-paste0(cname2,"_mRNAsi.txt")
  write.table(score,name,col.names=T,row.names=F,quote=F,sep="\t")
}
#
dir1 = "D:/Code/data/Fig3/Fig3H and 3I/33cancer_mDNAsi" 
file_list1 = list.files(path =dir1, pattern = "*.txt$",recursive = TRUE,full.names = TRUE)
dir2 = "D:/Code/data/Fig3/Fig3H and 3I/33cancer_mRNAsi" 
file_list2 = list.files(path =dir2, pattern = "*.txt$",recursive = TRUE,full.names = TRUE)
dir3 = "D:/33TCGA-HYPSIG_score" 
file_list3 = list.files(path =dir3, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)

for(f in 1:33){
  exp<-read.table(file_list3[f],header=T,sep=",")
  colnames(exp)[1]<-"sample"
  exp_new<-exp[drop=F,grep("0[1-9]A$", exp$sample),]  #tumor sample
  exp_new$sample<-gsub("\\.", "-", exp_new$sample)
  score_group<-as.data.frame(as.numeric(exp_new$GSVA_score>median(exp_new$GSVA_score))) #1高表达,0低表达
  colnames(score_group)<-"GSVA_group"
  exp_new<-cbind(exp_new,score_group)
  exp_new$GSVA_group[exp_new$GSVA_group == "1"]<- "high"
  exp_new$GSVA_group[exp_new$GSVA_group == "0"]<- "low"
  #DNA
  DNA_group<-read.table(file_list1[f],header=T,sep="\t")
  DNA_group<-DNA_group[grep("0[1-9]A$", DNA_group$sample),]
  #RNA
  RNA_group<-read.table(file_list2[f],header=T,sep="\t")
  RNA_group<-RNA_group[grep("0[1-9]A$", RNA_group$sample),]
  RNA_group$sample<-gsub("\\.", "-", RNA_group$sample)
  #intersection
  common_dna<-intersect(exp_new$sample,DNA_group$sample)
  common_rna<-intersect(exp_new$sample,RNA_group$sample)
  
  #DNA
  exp_dna<-exp_new[match(common_dna, exp_new$sample), ]
  DNA_com<-DNA_group[match(common_dna, DNA_group$sample), ]
  #RNA
  exp_rna<-exp_new[match(common_rna, exp_new$sample), ]
  RNA_com<-RNA_group[match(common_rna, RNA_group$sample), ]
  dat_dna<-merge(exp_dna,DNA_com,by="sample")
  dat_rna<-merge(exp_rna,RNA_com,by="sample")
  
  cname1<-strsplit(file_list1[f],split="/")[[1]][7]
  cname2<-strsplit(cname1,split="_")[[1]][1]
  name1<-paste0(cname2,"_mDNAsi.txt")
  name2<-paste0(cname2,"_mRNAsi.txt")
  setwd("D:/Code/data/Results/Fig3/Fig3H and 3I/33cancer-HYPSIG_score-mDNAsi")
  write.table(dat_dna,name1,col.names=T,row.names=F,sep="\t",quote=F)
  setwd("D:/Code/data/Results/Fig3/Fig3H and 3I/33cancer-HYPSIG_score-mRNAsi")
  write.table(dat_rna,name2,col.names=T,row.names=F,sep="\t",quote=F)
}

#画图
setwd('D:/Code/data/Results/Fig3/Fig3H and 3I/33cancer-HYPSIG_score-mDNAsi')
mrna<-read.table('LUAD_mRNAsi.txt',heade=T,sep='\t')
Fig.3H <- ggplot(mrna,aes(x=GSVA_group,y=mRNAsi,fill=factor(GSVA_group)))+ 
  stat_boxplot(geom="errorbar",width=0.18,color="black")+ 
  geom_boxplot(width = 0.5,
               outlier.shape = NA,
               outlier.colour = NA, 
               position = position_dodge(width=0.9))+ 
  geom_jitter(aes(color=factor(GSVA_group)),alpha=0.8,
              width =0.15,shape = 19,size=0.6)+ 
  scale_color_manual(values = c("high" = "#78281F", "low" = "#154360"))+
  scale_fill_manual(values=c("#D98880","#87AFC6"))+ 
  theme_classic()+  
  theme(axis.text.x=element_text(size=8,color = "black"))+ 
  theme(axis.text.y=element_text(size=8,color = "black"))+  
  xlab(NULL)+
  ylab("mRNAsi")+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+ 
  stat_compare_means(aes(group = GSVA_group),method = "wilcox.test",label.y = 1.1) 
Fig.3H
#
setwd('D:/Code/data/Results/Fig3/Fig3H and 3I/33cancer-HYPSIG_score-mDNAsi')
mdna<-read.table('LUAD_mDNAsi.txt',heade=T,sep='\t')
Fig.3I <- ggplot(mdna,aes(x=GSVA_group,y=mDNAsi,fill=factor(GSVA_group)))+ 
  stat_boxplot(geom="errorbar",width=0.18,color="black")+ 
  geom_boxplot(width = 0.5,
               outlier.shape = NA,
               outlier.colour = NA, 
               position = position_dodge(width=0.9))+ 
  geom_jitter(aes(color=factor(GSVA_group)),alpha=0.8,
              width =0.15,shape = 19,size=0.6)+ 
  scale_color_manual(values = c("high" = "#78281F", "low" = "#154360"))+
  scale_fill_manual(values=c("#D98880","#87AFC6"))+ 
  theme_classic()+ 
  theme(axis.text.x=element_text(size=8,color = "black"))+  
  theme(axis.text.y=element_text(size=8,color = "black"))+  
  xlab(NULL)+
  ylab("mDNAsi")+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+ 
  stat_compare_means(aes(group = GSVA_group),method = "wilcox.test",label.y = 0.4) 
Fig.3I


####====Fig. 3J====####
setwd("D:/Code/data/Results/Fig3/Fig3J")
df<-read.table("HRD2-TableS1.txt",header=T,sep="\t")
colnames(df)[1]<-"sample"

dir = "D:/33TCGA-HYPSIG_score" 
file_list = list.files(path =dir, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)
setwd("D:/Code/data/Results/Fig3/Fig3J/33cancer-HYPSIG_score-LOH")
for(f in 1:33){
  exp<-read.table(file_list[f],header=T,sep=",")
  colnames(exp)[1]<-"sample"
  exp_new<-exp[drop=F,grep("\\.0[1-9]A$", exp$sample),] 
  exp_new$sample<-substr(gsub("\\.", "-", exp_new$sample),1,12) 
  
  common<-intersect(df$sample,exp_new$sample)
  if(length(common)!=0){
    HRD_df<-df[match(common, df$sample), ]
    score<-exp_new[match(common, exp_new$sample),]
    dat<-merge(HRD_df,score,by="sample")
    dat<-dat[,c(1,4,9)]
    
    score_group<-as.data.frame(as.numeric(dat$GSVA_score>median(dat$GSVA_score))) 
    colnames(score_group)<-"GSVA_group"
    dat<-cbind(dat,score_group)
    dat$GSVA_group[dat$GSVA_group == "1"]<- "high"
    dat$GSVA_group[dat$GSVA_group == "0"]<- "low"
    
    cname1<-strsplit(file_list[f],split="/")[[1]][6]
    cname2<-strsplit(cname1,split="\\.")[[1]][1]
    name<-paste0(cname2,"_HRD.LOH.txt")
    write.table(dat,name,col.names=T,row.names=F,sep="\t",quote=F)
  }
}

#画图
setwd('D:/Code/data/Results/Fig3/Fig3H and 3I/33cancer-HYPSIG_score-LOH')
mdna<-read.table('LUAD_HRD.LOH.txt',heade=T,sep='\t')
mycomparisons <- list(c("high", "low")) 
Fig.3J <- ggplot(loh,aes(x=GSVA_group,y=HRD.LOH,fill=factor(GSVA_group)))+ 
  stat_boxplot(geom="errorbar",width=0.18,color="black")+ 
  geom_boxplot(width = 0.5,
               outlier.shape = NA,
               outlier.colour = NA, 
               position = position_dodge(width=0.9))+ 
  geom_jitter(aes(color=factor(GSVA_group)),alpha=0.8,
              width =0.15,shape = 19,size=0.6)+ 
  scale_color_manual(values = c("high" = "#78281F", "low" = "#154360"))+
  scale_fill_manual(values=c("#D98880","#87AFC6"))+ 
  theme_classic()+  
  theme(axis.text.x=element_text(size=8,color = "black"))+
  theme(axis.text.y=element_text(size=8,color = "black"))+  
  xlab(NULL)+
  ylab("HRD-LOH")+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+ 
  stat_compare_means(aes(group = GSVA_group),method = "wilcox.test") 
Fig.3J

