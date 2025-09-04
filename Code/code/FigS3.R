
###===Figure S3===###

rm (list=ls())
gc()

#====loading data====####

library(corrplot)
library(RColorBrewer)
library(GSVA)
library(reshape2)
library(tidyverse)
library(circlize)

####====Fig. S3A====####
load('D:/TCGA_Pancancer-Expression.RData') #exprSet
del<- which(apply(exprSet==0, 1, sum) > 0.3*ncol(exprSet))
qexp <- exprSet[-del,]
#GSVA
t = as.matrix(qexp)               
gs = as.list(geneset)              
gs = lapply(gs, function(x) x[!is.na(x)]) 
score<-gsva(t,gs,method="gsva",kcdf="Gaussian")
setwd('D:/Code/data/Results/FigS3/FigS3A')
write.csv(score,'10Hypoxia_geneset-GSVA_score.csv')

#calculate correlation
df<-as.data.frame(t(score))
#write.csv(df,'pancancer-10geneset_correlation.csv')
cordat<-cor(df,
            method = "spearman",
            use = "pairwise.complete.obs")
#画图
cols<-c("#D73027", "#F46D43", "#FDAE61", "#FEE090","#FFFFBF",
         "#E0F3F8", "#ABD9E9", "#74ADD1", "#4575B4","#313695")

corrplot(corr = as.matrix(cordat), method = "number", 
         type = "lower", col = rev(cols),
         tl.col = "n", tl.cex = 0.6, tl.pos = "n")
corrplot(corr = as.matrix(cordat), method = "circle",
         type = "upper", col = rev(cols),
         tl.col = "black", tl.cex = 0.6, tl.srt = 45,tl.pos = "lt",
         add = T)
Fig.S3A


####====Fig. S3B====####
setwd('D:/Code/data/Results/FigS3/FigS3B')
geneset<-read.table('Hypoxia_geneset.txt',header=T,check.names=F,sep='\t')
geneset[geneset==""] <- NA 

dir = "GDC-TCGA_expression" 
file_list = list.files(path =dir, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)
exp<-fread(file_list[1],header=T,sep=",")
exp<-as.data.frame(exp)
rownames(exp)<-exp[,1]
exp<-exp[,-1]

del<- which(apply(exp==0, 1, sum) > 0.3*ncol(exp))
qexp<- exp[-del,]  
t = as.matrix(qexp)                
gs = as.list(geneset)              
gs = lapply(gs, function(x) x[!is.na(x)]) 
#GSVA
score<-gsva(t,gs,method="gsva",kcdf="Gaussian")

cname1<-strsplit(file_list[1],split="/")[[1]][5]
cname2<-strsplit(cname1,split="\\.")[[1]][1]
#write.csv(score,cname1)

xiangguan<-matrix(c("geneset","pearson","p-value"),1,3) 
for(i in 2:nrow(score)){       
  cor<-cor.test(score[1,],score[i,],method = "pearson")
  xg=c(rownames(score)[i],cor$estimate,cor$p.value)
  xiangguan<-rbind(xiangguan,xg)
}
colnames(xiangguan)<-xiangguan[1,]
xiangguan<-xiangguan[-1,]
xiangguan<-as.data.frame(xiangguan)
xiangguan$cancer<-cname2
xiangguan$fdr<-p.adjust(xiangguan$`p-value`,"BH")

for(f in 2:length(file_list)){
  
  exp<-fread(file_list[f],header=T,sep=",")
  exp<-as.data.frame(exp)
  rownames(exp)<-exp[,1]
  exp<-exp[,-1]
  
  del<- which(apply(exp==0, 1, sum) > 0.3*ncol(exp))  
  qexp<- exp[-del,]  
  t = as.matrix(qexp)             
  score<-gsva(t,gs,method="gsva",kcdf="Gaussian")
  
  cname1<-strsplit(file_list[f],split="/")[[1]][5]
  cname2<-strsplit(cname1,split="\\.")[[1]][1]
  #write.csv(score,cname1)
  
  #correlation
  xg_new<-matrix(c("geneset","pearson","p-value"),1,3)
  for(i in 2:nrow(score)){    
    cor<-cor.test(score[1,],score[i,],method = "pearson") 
    xg=c(rownames(score)[i],cor$estimate,cor$p.value)
    xg_new<-rbind(xg_new,xg)
  }
  colnames(xg_new)<-xg_new[1,]
  xg_new<-xg_new[-1,]
  xg_new<-as.data.frame(xg_new)
  xg_new$cancer<-cname2
  xg_new$fdr<-p.adjust(xg_new$`p-value`,"BH")
  
  xiangguan<-rbind(xiangguan,xg_new)
}
setwd('D:/Code/data/Results/FigS3/FigS3B')
write.table(xiangguan,"TCGA-HYP.SIG-hypoxia_signature-correlation.txt",
            row.name=F,col.name=T,sep="\t",quote=F)

#画图
df<-xiangguan
df$type<-NA
df[which(df$`p-value`>=0.05),6]<-"non"
df[which(df$`p-value`<0.05&df$pearson>0),6]<-"pos0.05"
df[which(df$`p-value`<0.01&df$pearson>0),6]<-"pos0.01"
df[which(df$`p-value`<0.001&df$pearson>0),6]<-"pos0.001"
df[which(df$`p-value`<0.0001&df$pearson>0),6]<-"pos0.0001"
df$logfdr<- -(log10(df$fdr)) #-log10

cols<-c("#FFFFCC", "#FFEDA0", "#FED976", "#FEB24C", "#FD8D3C")
Fig.S3B <- ggplot(data = df, aes(x=cancer,y=geneset,color=pearson))+ 
  geom_point(aes(size=logfdr))+  
  scale_size_continuous(range = c (1, 3.5))+
  theme_bw()+ 
  scale_color_stepsn(n.breaks = 6, colors = cols)+
  theme(axis.text.x = element_text(angle = 90,size = 8),
        axis.text.y = element_text(size=8),
        axis.title = element_text(size=10))+
  xlab(NULL)+ylab(NULL)
Fig.S3B


####====Fig. S3C====####
geneset<-read.table('D:/Code/data/Results/FigS3/FigS3B/Hypoxia_geneset.txt',header=T,sep='\t',check.names=F)
geneset[geneset=='']<-NA

dir = "D:/GEO_expression" 
file_list = list.files(path =dir, pattern = "*.csv$",recursive = TRUE,full.names = TRUE) 

acu_result<-matrix(c('geneset','sample','auc'),1,3)
for(i in 1:ncol(geneset)){
  gene<-as.data.frame(geneset[,i])
  colnames(gene)<-colnames(geneset)[i]
  gs = as.list(gene)   
  gs = lapply(gs, function(x) x[!is.na(x)]) 
  
  for(m in 1:length(file_list)){
    exp<-read.table(file_list[m],header=T,row.names=1,sep=",")
    
    if(all(geneset[,i]%in% rownames(exp)==F)){
      cname1<-strsplit(file_list[m],split="/")[[1]][5]
      cname2<-strsplit(cname1,split="_")[[1]][1]
      print(cname2)
    }else{
      t = as.matrix(exp) 
      score <- gsva(t,gs,method="gsva",kcdf="Gaussian")
      GSVA_score<-as.data.frame(t(score))
      colnames(GSVA_score)<-"GSVA_score"
      
      cname1<-strsplit(file_list[m],split="/")[[1]][5]
      cname2<-strsplit(cname1,split="_")[[1]][1]
      
      #ROC
      ROC.sample<-as.data.frame(GSVA_score)
      ROC.sample$labels<-NA 
      
      if(cname2=="GSE104212"){
        ROC.sample[c(4:6,10:12),2]<-"Normoxia"
        ROC.sample[c(1:3,7:9),2]<-"Hypoxia"
      }else if(cname2=="GSE110113"){
        ROC.sample[seq(1,nrow(ROC.sample),4),2]<-"Normoxia"
        ROC.sample[seq(2,nrow(ROC.sample),4),2]<-"Normoxia"
        ROC.sample[seq(3,nrow(ROC.sample),4),2]<-"Hypoxia"
        ROC.sample[seq(4,nrow(ROC.sample),4),2]<-"Hypoxia"
      }else if(cname2=="GSE109110"){
        ROC.sample[c(7:12),2]<-"Normoxia"
        ROC.sample[c(1:6),2]<-"Hypoxia"
      }else if(cname2=="GSE111246"){
        ROC.sample[c(7:9),2]<-"Normoxia"
        ROC.sample[c(1:6,10:15),2]<-"Hypoxia"
      }else if(cname2=="GSE117036"){
        ROC.sample[seq(1,nrow(ROC.sample),2),2]<-"Normoxia" 
        ROC.sample[seq(0,nrow(ROC.sample),2),2]<-"Hypoxia"
      }else if(cname2=="GSE120148"){
        ROC.sample[c(1:2,5:7,11:13,17:19),2]<-"Normoxia"
        ROC.sample[c(3:4,8:10,14:16,20:22),2]<-"Hypoxia"
      }else if(cname2=="GSE145935"){
        ROC.sample[c(1:3),2]<-"Normoxia"
        ROC.sample[c(4:6),2]<-"Hypoxia"
      }else if(cname2=="GSE147384"){
        ROC.sample[seq(1,nrow(ROC.sample),2),2]<-"Normoxia"
        ROC.sample[seq(0,nrow(ROC.sample),2),2]<-"Hypoxia"
      }else if(cname2=="GSE147516"){
        ROC.sample[c(1,2,5,6),2]<-"Normoxia"
        ROC.sample[c(3,4,7,8),2]<-"Hypoxia"
      }else if(cname2=="GSE15530"){
        ROC.sample[c(1:4),2]<-"Normoxia"
        ROC.sample[c(5:8),2]<-"Hypoxia"
      }else if(cname2=="GSE15583"){
        ROC.sample[seq(0,nrow(ROC.sample),2),2]<-"Normoxia"
        ROC.sample[seq(1,nrow(ROC.sample),2),2]<-"Hypoxia"
      }else if(cname2=="GSE166991"){
        ROC.sample[c(1:9),2]<-"Normoxia"
        ROC.sample[c(10:18),2]<-"Hypoxia"
      }else if(cname2=="GSE17714"){
        ROC.sample[seq(0,nrow(ROC.sample),2),2]<-"Normoxia"
        ROC.sample[seq(1,nrow(ROC.sample),2),2]<-"Hypoxia"
        ROC.sample[c(19,21),2]<-"Normoxia"
        ROC.sample[c(20,22),2]<-"Hypoxia"
      }else if(cname2=="GSE182734"){
        ROC.sample[c(1:3),2]<-"Normoxia"
        ROC.sample[c(4:6),2]<-"Hypoxia"
      }else if(cname2=="GSE22282"){
        ROC.sample[c(4:6),2]<-"Normoxia"
        ROC.sample[c(1:3),2]<-"Hypoxia"
      }else if(cname2=="GSE28603"){
        ROC.sample[c(1,5,9),2]<-"Normoxia"
        ROC.sample[c(2:4,6:8,10:12),2]<-"Hypoxia"
      }else if(cname2=="GSE30979"){
        ROC.sample[c(11:20),2]<-"Normoxia"
        ROC.sample[c(1:10),2]<-"Hypoxia"
      }else if(cname2=="GSE34112"){
        ROC.sample[c(7:14),2]<-"Normoxia"
        ROC.sample[c(1:6,15,16),2]<-"Hypoxia"
      }else if(cname2=="GSE35819"){
        ROC.sample[seq(1,nrow(ROC.sample),2),2]<-"Normoxia"
        ROC.sample[seq(0,nrow(ROC.sample),2),2]<-"Hypoxia"
      }else if(cname2=="GSE4483"){
        ROC.sample[c(4:6,10:12),2]<-"Normoxia"
        ROC.sample[c(1:3,7:9),2]<-"Hypoxia"
      }else if(cname2=="GSE52315"){
        ROC.sample[c(1,3,4),2]<-"Normoxia"
        ROC.sample[c(2,5,6),2]<-"Hypoxia"
      }else if(cname2=="GSE67549"){
        ROC.sample[seq(0,nrow(ROC.sample),2),2]<-"Normoxia"
        ROC.sample[seq(1,nrow(ROC.sample),2),2]<-"Hypoxia"
      }else if(cname2=="GSE70805"){
        ROC.sample[c(1:3),2]<-"Normoxia"
        ROC.sample[c(4:9),2]<-"Hypoxia"
      }else if(cname2=="GSE71967"){
        ROC.sample[c(1:13,27:30),2]<-"Normoxia"
        ROC.sample[c(14:26),2]<-"Hypoxia"
      }else if(cname2=="GSE73556"){  
        ROC.sample[c(4:6),2]<-"Normoxia"
        ROC.sample[c(1:3),2]<-"Hypoxia"
      }else if(cname2=="GSE96858"){
        ROC.sample[c(1:3),2]<-"Normoxia"
        ROC.sample[c(4:6),2]<-"Hypoxia"
      }else if(cname2=="GSE59343"){
        ROC.sample[c(1:6,13:18),2]<-"Normoxia"  
        ROC.sample[c(7:12,19:24),2]<-"Hypoxia"
      }else if(cname2=="GSE80657"){
        ROC.sample[seq(1,nrow(ROC.sample),2),2]<-"Normoxia" 
        ROC.sample[seq(0,nrow(ROC.sample),2),2]<-"Hypoxia"
      }else if(cname2=="GSE59729"){
        ROC.sample[c(1,2),2]<-"Normoxia"
        ROC.sample[c(3:24),2]<-"Hypoxia"
      }else if(cname2=="GSE41666"){
        ROC.sample[seq(1,nrow(ROC.sample),2),2]<-"Normoxia"  
        ROC.sample[seq(0,nrow(ROC.sample),2),2]<-"Hypoxia"
      }else if(cname2=="GSE111259"){
        ROC.sample[c(1:3,7:9),2]<-"Normoxia"   
        ROC.sample[c(4:6,10:12),2]<-"Hypoxia"
      }else if(cname2=="GSE116660"){  
        ROC.sample[seq(1,nrow(ROC.sample),2),2]<-"Normoxia"  
        ROC.sample[seq(0,nrow(ROC.sample),2),2]<-"Hypoxia"
      }else if(cname2=="GSE194296"){
        ROC.sample[c(1:3),2]<-"Normoxia"   
        ROC.sample[c(4:6),2]<-"Hypoxia"
      }else if(cname2=="GSE207585"){
        ROC.sample[c(1,2,5,6),2]<-"Normoxia"  
        ROC.sample[c(3,4,7,8),2]<-"Hypoxia"
      }else if(cname2=="GSE124524"){
        ROC.sample[c(1,3),2]<-"Normoxia" 
        ROC.sample[c(2,4),2]<-"Hypoxia"
      }else if(cname2=="GSE70051"){
        ROC.sample[c(1,7,13,17),2]<-"Normoxia"
        ROC.sample[c(2:6,8:12,14:16,18:32),2]<-"Hypoxia"
      }else if(cname2=="GSE3051"){
        ROC.sample[c(4:6),2]<-"Normoxia"
        ROC.sample[c(1:3),2]<-"Hypoxia"
      }else if(cname2=="GSE3188"){  
        ROC.sample[c(1:3,7:8),2]<-"Normoxia"
        ROC.sample[c(4:6,9:10),2]<-"Hypoxia"
      }else if(cname2=="GSE33521"){  
        ROC.sample[c(1,2),2]<-"Normoxia"
        ROC.sample[c(3,4),2]<-"Hypoxia"
      }else if(cname2=="GSE75034"){ 
        ROC.sample[c(1,3,5,7,9,11),2]<-"Normoxia"
        ROC.sample[c(2,4,6,8,10,12),2]<-"Hypoxia"
      }else if(cname2=="GSE30979"){  
        ROC.sample[c(11:20),2]<-"Normoxia"
        ROC.sample[c(1:10),2]<-"Hypoxia"
      }else if(cname2=="GSE55935"){
        ROC.sample[c(1,3,5,7),2]<-"Normoxia"
        ROC.sample[c(2,4,6,8),2]<-"Hypoxia"
      }
      roc<- roc(ROC.sample$labels, ROC.sample$GSVA_score,
                levels=c("Normoxia", "Hypoxia")) 
      auc_value<-auc(roc)
      x<-c(colnames(geneset)[i],cname2,auc_value)
      acu_result<-rbind(acu_result,x)
    }
  }
}
colnames(acu_result)<-acu_result[1,]
acu_result<-acu_result[-1,]
setwd('D:/Code/data/Results/FigS3/FigS3C')
#write.table(acu_result,'10Hypoxia_geneset-auc.txt',col.names=T,row.names=F,sep="\t",quote=F)
#
result<-as.data.frame(acu_result)
wide_result<-dcast(result, geneset~result$sample,
                   value.var = 'auc')
rownames(wide_result)<-wide_result[,1]
wide_result<-wide_result[,-1]
#write.csv(wide_result,'10Hypoxia_geneset-auc(wide).csv')

#画图
dat1<-read.table('10Hypoxia_geneset-auc.txt',header=T,sep='\t')
dat2<-read.table('10Hypoxia_geneset-auc(wide).csv',header=T,row.names=1,sep=',')

mean<-as.data.frame(rowMeans(dat2))
colnames(mean)<-'auc'
mean<-mean[drop=F,order(mean$auc,decreasing = T),] 
mean <- tibble::rownames_to_column(mean, "geneset") 
#
cols<-c("#FFFFCC", "#FFEDA0", "#FED976", "#FEB24C", "#FD8D3C")
group<-as.matrix(mean$geneset)  
dat1$geneset<- factor(dat1$geneset,levels=group) 

Fig.S3C <- ggplot(dat1,aes(x=sample,y=geneset,color=auc))+
  geom_point(shape=15,size=2.5)+ 
  theme_bw()+
  theme(panel.grid = element_blank(),
        axis.text.x =element_text(angle =90,hjust =1,vjust=0.5,colour = "black"),
        axis.text.y =element_text(colour = "black"))+
  xlab(NULL) + ylab(NULL)+
  scale_color_stepsn(n.breaks = 6, colors = cols)+ 
  geom_vline(xintercept=c(1:34),linetype='dotted',col="#757575")+ 
  geom_hline(yintercept = c(1:10),linetype='dotted',col="#757575")+ 
  theme(axis.text =element_text(size = 7))
Fig.S3C

