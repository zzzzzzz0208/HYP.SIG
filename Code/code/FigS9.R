
###===Figure S9===###

rm (list=ls())
gc()

#====loading data====####

library(data.table)
library(limma)
library(survival)
library(survminer)

####====Fig. S9A====####
setwd("D:/Code/data/Results/Fig6/Fig6A and 6B")
xishu<-read.table('17mutilCox_coef.txt',header=T,sep='\t')

dir1 = "D:/GDC-TCGA_expression"
file_list1 = list.files(path =dir1, pattern = "*.csv$",recursive = TRUE,full.names = TRUE) 
dir2 = "D:/GDC-TCGA_survival"
file_list2 = list.files(path =dir2, pattern = "*.tsv$",recursive = TRUE,full.names = TRUE)

for(f in 1:length(file_list1)){
  exp<-fread(file_list1[f],header=T,sep=",")
  exp<-as.data.frame(exp)
  rownames(exp)<-exp[,1] 
  texp<-as.data.frame(t(exp[,-1]))
  
  #risk score
  dat <- texp[,colnames(texp) %in% xishu$gene]
  tdat <- as.data.frame(t(dat))
  
  score<-matrix(0,1,ncol(tdat))
  colnames(score)<-colnames(tdat)
  rownames(score)<-"cox_score"
  
  for(j in 1:ncol(tdat)){
    bb= tdat[1,j]*xishu[rownames(tdat)[1]==xishu$gene,2]
    for(i in 2:nrow(tdat)){
      aa= tdat[i,j]*xishu[rownames(tdat)[i]==xishu$gene,2]
      bb= bb+aa
    }
    score[1,j]<-bb
  }
  score<-as.data.frame(t(score))
  score <- tibble::rownames_to_column(score, "sample")
  score <- score[!is.nan(score$cox_score),] 
  
  score$group <- as.numeric(score$cox_score >median(score$cox_score))
  score$group[score$group==1]<-"high"
  score$group[score$group==0]<-"low"
  
  setwd("D:/Code/data/Results/FigS9/TCGA-Risk_score")
  cname1<-strsplit(file_list1[f],split="/")[[1]][5]
  cname2<-strsplit(cname1,split="\\.")[[1]][1]
  write.table(score,paste0(cname2,"_Risk_score.txt"),
              row.names=F,col.names=T,sep="\t",quote=F)
  
  #KM-cruve
  sur<-read.table(file_list2[f],header=T,sep="\t")
  df<-merge(sur,score,by="sample")
  
  fit<-survfit(Surv(OS.time,OS)~group, data=df)

  pdf(paste0(cname2,".pdf"),height = 2.5,width = 3,onefile = F)
  Fig.S9A <- ggsurvplot(fit,
                        pval = TRUE,
                        legend.title = "Risk group",
                        legend.labs = c("High score", "Low score"),
                        ggtheme = theme_bw(), 
                        palette = c("#FF8A65","#7FB3D5"))
  
  print(Fig.S9A)
  dev.off()
}


####====Fig. S9B====####
setwd("D:/Code/data/Results/Fig6/Fig6A and 6B")
xishu<-read.table('17mutilCox_coef.txt',header=T,sep='\t')

dir1 = "D:/GEO_expression"
file_list1 = list.files(path =dir1, pattern = "*.txt$",recursive = TRUE,full.names = TRUE) 
dir2 = "D:/GEO_survival"
file_list2 = list.files(path =dir2, pattern = "*.txt$",recursive = TRUE,full.names = TRUE) 

for(f in 1:length(file_list1)){
  exp<-read.table(file_list1[f],header=T,sep=" ") 
  info<-read.table(file_list2[f],header=F,sep=" ")
  colnames(info)<-c("sample","OS.time","OS")

  exp <- tibble::rownames_to_column(exp, "id")
  dat<-merge(tmp,exp,by="id")
  dat<-dat[,-c(1,3:6)]
  count<-sum(duplicated(dat$gene))
  exprSet <- as.data.frame(avereps(dat[,-1],ID = dat$gene)) 
  texp <- as.data.frame(t(exprSet))
  texp <- tibble::rownames_to_column(texp, "sample")
  df <- merge(info,texp,by="sample")
  rownames(df)<-df$sample
  df<-df[,-1]
  
  #risk score
  df_new <- df[,colnames(df) %in% c('OS.time','OS', xishu$gene)]
  texp <- t(df_new[,-c(1,2)])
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
  score <- score[!is.nan(score$cox_score),] 
  
  setwd("D:/Code/data/Results/FigS9/GEO-Risk_score")
  cname1<-strsplit(file_list1[f],split="/")[[1]][8]
  cname2<-strsplit(cname1,split="_")[[1]][2]
  write.table(score,paste0(cname2,"_Risk_score.txt"),
              row.names=F,col.names=T,sep="\t",quote=F)
  
  score$group <- as.numeric(score$cox_score >median(score$cox_score))
  score$group[score$group==1]<-"high"
  score$group[score$group==0]<-"low"
  
  dat_sur<-merge(score,info,by="sample")
  
  fit<-survfit(Surv(OS.time,OS)~group,data=dat_sur)
  
  pdf(paste0(cname2,".pdf"),height = 2.5,width = 3,onefile = F)
  Fig.S9B <- ggsurvplot(fit,
                        pval = TRUE,
                        legend.title = "Risk group",
                        legend.labs = c("High score", "Low score"),
                        ggtheme = theme_bw(), 
                        palette = c("#FF8A65","#7FB3D5"))
  print(Fig.S9B)
  dev.off()
}

