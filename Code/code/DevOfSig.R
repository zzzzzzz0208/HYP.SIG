
####===Development of HIP.SIG===####

library(psych)
library(Seurat)
library(tidyverse)
library(enrichplot)
library(msigdbr)
library(GSVA)

rm(list=ls())
gc()

##################################################################################
####===========================1.导入基因集和数据集===========================####
##################################################################################
geneset<-read.table("D:/Code/data/Nature Metabolism-15.txt",header=F,sep="\t")
colnames(geneset)<-"Hypoxia"
gene_list<-as.list(geneset)


##################################################################################
####===2.genes positively correlated with hypoxia for each scRNA-Seq cohort===####
##################################################################################
dir = "D:/GSVA_score" 
file_list = list.files(path =dir, pattern = "*.RData$",recursive = TRUE,full.names = TRUE) 
for(m in 1:length(file_list)){
  load(file_list[m])
  table(pbmc@meta.data$Celltype..major.lineage.)
  malig_pbmc = pbmc[,pbmc@meta.data$Celltype..major.lineage. %in% c("Malignant")]
  
  malig_exp<-as.matrix(malig_pbmc@assays$RNA@data) #expression
  pbmc_meta<-as.data.frame(malig_pbmc@meta.data)
  score<-as.data.frame(pbmc_meta[,colnames(pbmc_meta)=="Hypoxia_score",drop=F])
  
  #Spearman correlation
  xiangguan<-matrix(c("Malignant_cell_exp","Hypoxia_score","Spearman","Pvalue"),1,4)
  for(i in 1:nrow(malig_exp)){
    if(all(malig_exp[i,]==0)==F){
      cor<-corr.test(malig_exp[i,],score[,1],method = "spearman",adjust = "none")
      xg=c(rownames(malig_exp)[i],"Hypoxia_score",cor$r,cor$p.adj)
      xiangguan<-rbind(xiangguan,xg)
      }
    }
  colnames(xiangguan)<-c("Gene","Hypoxia_score","Spearman","Pvalue")
  xiangguan<-as.data.frame(xiangguan[-1,])
  xiangguan$FDR<-p.adjust(xiangguan$Pvalue,method = "BH")
  dat<-xiangguan[xiangguan$FDR<0.05&xiangguan$Spearman>0,]
  
  setwd("D:/Code/data/Gx")
  cname1<-strsplit(file_list[m],split="\\/")[[1]][2]
  cname2<-strsplit(cname1,split="_")[[1]][2]
  cname3<-strsplit(cname1,split="_")[[1]][1]
  name1<-paste(cname3,"_",cname2,".txt",sep="")
  write.table(dat,name1,col.names=T,row.names=F,sep="\t",quote=F)
}


##################################################################################
####=====3.genes upregulated in malignant cells for each scRNA-Seq cohort=====####
##################################################################################
for(m in 1:length(file_list)){
  load(file_list[m])
  DefaultAssay(pbmc) <- 'RNA' 
  Idents(pbmc) <- 'Celltype..malignancy.' 
  markers <- FindAllMarkers(object = pbmc,
                            only.pos = TRUE,
                            min.pct = 0.1,
                            logfc.threshold = 0.25)
  table(markers$cluster)
  mal_markers<-markers[markers$cluster%in% c("Malignant cells"),]

  setwd("D:/Code/data/Gy")
  name2<-paste(cname3,"_",cname2,"_malignant.csv",sep="")
  write.csv(mal_markers,name2)
}


##################################################################################
####=======================4. intersection of Gx and Gy=======================####
##################################################################################
dir1 = "D:/Code/data/Gx" 
file_list1 = list.files(path =dir1, pattern = "*.txt$",recursive = TRUE,full.names = TRUE) 
dir2 = "D:/Code/data/Gy" 
file_list2 = list.files(path =dir2, pattern = "*.csv$",recursive = TRUE,full.names = TRUE) 

ls_Gn <- list()
allGenes <- c() 
for(n in 1:length(file_list1)){
  Gx <- read.table(file_list1[n],header=T,sep="\t") 
  colnames(Gx)[3]<-"Coef"
  Gy <- read.table(file_list2[n],header=T,row.names=1,sep=",")
  Gy <- as.character(Gy$gene) 
  Gy <- Gy[!grepl("^RP[SL]", Gy,ignore.case = F)] #ribosome protein free
  Gn <- Gx[Gx$Gene %in% Gy,]
  
  cname1<-strsplit(file_list1[n],split="\\/")[[1]][2]
  cname2<-strsplit(cname1,split="\\.")[[1]][1]
  
  Gn$Gene<-as.character(Gn$Gene)
  allGenes <- c(allGenes,Gn$Gene)
  ls_Gn[[cname2]] <- Gn
}
allGenes <- unique(allGenes)
allGenesDf <- data.frame(Gene = allGenes)

#spearmanR geometric mean
for(i in 1:length(file_list1)){
  cname1<-strsplit(file_list1[i],split="\\/")[[1]][2]
  cname2<-strsplit(cname1,split="\\.")[[1]][1]
  allGenesDf <- left_join(allGenesDf,ls_Gn[[cname2]][,c('Gene','Coef')],by='Gene')
}
allGenesDf <- allGenesDf[!is.na(allGenesDf$Gene),] 
rownames(allGenesDf) <- allGenesDf$Gene
allGenesDf <- allGenesDf[,-1]
colnames(allGenesDf) <- cohort
genelist <- allGenesDf
genelist$all_gmean <- compositions::geometricmeanRow(genelist[,1:length(cohort)]) 
sig <- genelist[genelist$all_gmean > 0.4,]
sig <- as.data.frame(sig[order(sig$all_gmean,decreasing = T),])
setwd("D:/Code/data")
write.table(sig,'HYP.SIG.txt',col.names=F,row.names=F,sep="\t",quote=F)


