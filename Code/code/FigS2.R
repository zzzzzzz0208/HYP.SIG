
###===Figure S2===###

rm (list=ls())
gc()

#====loading data====####

library(reshape2)
library(ComplexHeatmap)
library(circlize)
library(data.table)
library(pROC)
library(pheatmap)

####====Fig. S2A====####
geneset<-read.table("D:/Code/data/HYP.SIG.txt",header=T,sep="\t")
colnames(geneset)<-"gene"

dir = "GDC-TCGA_expression"
file_list = list.files(path =dir, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)
for(f in 1:33){
  res <- fread(file_list[f],header = T,sep=",")
  res <- as.data.frame(res)
  rownames(res)<-res[,1]
  res<-res[,-1]
  
  del <- which(apply(res==0, 1, sum) > 0.3*ncol(res))
  qres <- res[-del,]
  
  hypdat<-matrix(0,1,ncol(res))
  colnames(hypdat)<-colnames(res)
  for (i in 1:nrow(geneset)) {
    p<-res[which(rownames(res)==geneset[i,1]),]
    hypdat<-rbind(hypdat,p)
  }
  hypdat<-hypdat[-1,]
  
  can <- hypdat[,grep("-0[1-9][A-Z]",colnames(hypdat))] #cancer sample
  nor <- hypdat[,grep("-11[A-Z]",colnames(hypdat)),drop=F] #normal sample
  
  if(ncol(nor)>=5){  
    exper <- cbind(can,nor)
    exper <- as.matrix(exper)
    logt_exper<-exper
    
    #t test
    out_re<-c()
    for(i in 1:dim(logt_exper)[1]){
      t_test<-t.test(logt_exper[i,1:ncol(can)],logt_exper[i,(ncol(can)+1):ncol(logt_exper)])
      pvalue <- t_test$p.value
      
      cancer_ave<-mean(logt_exper[i,1:ncol(can)])
      normal_ave<-mean(logt_exper[i,(ncol(can)+1):ncol(logt_exper)])
      
      log2foldchange<-cancer_ave-normal_ave
      
      result1<-cbind(rownames(logt_exper)[i],cancer_ave,normal_ave,
                     log2foldchange,pvalue)
      result1<-as.matrix(result1)
      out_re<-rbind(out_re,result1)
    }
    out_re<-as.matrix(out_re)
    fdr <- p.adjust(out_re[,5],"BH")
    result <- cbind(out_re[,1:5],fdr)
    colnames(result)[1]<-'gene'
    #save data
    cname1<-strsplit(file_list[f],split="/")[[1]][5]
    cname2<-strsplit(cname1,split="\\.")[[1]][1]
    write.table(result,paste0(cname2,'.txt'),col.names=T,row.names=F,sep='\t',quote=F)
  }
  else{
    cname1<-strsplit(file_list[f],split="/")[[1]][5]
    cname2<-strsplit(cname1,split="\\.")[[1]][1]
    print(paste(cname2,ncol(nor)))
  }
}

#画图
#数据
df<-read.table('D:/Code/data/Results/FigS2/FigS2A/33TCGA_cancer-diff_results.txt',
               header=T,sep='\t')
df$transformed_fdr<- -log10(df$fdr) #1.3

FC<-reshape2::dcast(df, gene~df$cancer,
                    value.var = 'log2foldchange')
rownames(FC)<-FC[,1]
FC<-FC[,-1]

pva<-reshape2::dcast(df, gene~df$cancer,
                     value.var = 'transformed_fdr')
rownames(pva)<-pva[,1]
pva<-pva[,-1]
mat<-as.matrix(FC)
pva <- as.matrix(pva)
mat1<-pva
mat1[mat1<1.3]<-""
mat1[mat1>=1.3]<-"*"

#Fig.S2A
#全选运行circos.heatmap2.R文件
my_color <- c("#005522", "white", "firebrick3") 
mycol=colorRamp2(c(range(FC)[1], 0, range(FC)[2] ),my_color)

circos.clear()
circos.par(gap.after = c(30)) 
circos.heatmap(FC,col = mycol,
               rownames.side = "outside", 
               dend.side = "inside", 
               cluster=T, 
               dend.track.height=0.2,
               rownames.col = 'black',
               track.height=0.5,
               mat.sig = mat1,
               rownames.cex=0.73)

circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
  if(CELL_META$sector.numeric.index == 1) {
    A = length(colnames(FC))
    circos.text(rep(CELL_META$cell.xlim[2], A) + convert_x(0.2, "mm"), 
                28+(1:A)*4,
                colnames(FC), 
                cex = 0.6, adj = c(0, 1), facing = "inside")
  }
}, bg.border = NA)

lg1=Legend(title="log2FC",col_fun=mycol,direction= c("vertical"))
grid.draw(lg1)


####====Fig. S2B====####
geneset<-read.table("D:/Code/data/HYP.SIG.txt",header=T,sep="\t")
colnames(geneset)<-"gene"

dir = "D:/GEO_expression" 
file_list = list.files(path =dir, pattern = "*.csv$",recursive = TRUE,full.names = TRUE) 

setwd('D:/Code/Results/FigS2/FigS2B/GEO-HYP.SIG_gene-auc')
for(m in 2:length(file_list)){
  exp<-read.table(file_list[m],header=T,row.names=1,sep=",")
  cname1<-strsplit(file_list[m],split="/")[[1]][5]
  cname2<-strsplit(cname1,split="_")[[1]][1]
  
  acu_result<-matrix(c("gene","auc"),1,2)
  for(i in 1:nrow(geneset)){
    score<-exp[which(rownames(exp)==geneset[i,1]),]
    
    if(nrow(score)!=0){
      #ROC
      ROC.sample<-as.data.frame(t(score))
      colnames(ROC.sample)<-'gene_exp'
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
      roc<- roc(ROC.sample$labels, ROC.sample$gene_exp,
                levels=c("Normoxia", "Hypoxia")) 
      auc_value<-auc(roc)
      x<-c(geneset[i,1],auc_value)
      acu_result<-rbind(acu_result,x)
    }
  }
  colnames(acu_result)<-acu_result[1,]
  acu_result<-acu_result[-1,]
  write.table(acu_result,paste0(cname2,'_auc.txt'),
              col.names=T,row.names=F,sep='\t',quote=F)
}
#merge results
dir = "D:/Code/Results/FigS2/FigS2B/GEO-HYP.SIG_gene-auc" 
file_list = list.files(path =dir, pattern = "*.txt$",recursive = TRUE,full.names = TRUE) 

exp<-read.table(file_list[1],header=T,sep="\t")
cname1<-strsplit(file_list[1],split="/")[[1]][5]
cname2<-strsplit(cname1,split="-")[[1]][1]
exp$geneset<-cname2

for(n in 2:length(file_list)){
  mexp<-read.table(file_list[n],header=T,sep="\t")
  if(nrow(mexp)!=0){
    cname1<-strsplit(file_list[n],split="/")[[1]][5]
    cname2<-strsplit(cname1,split="-")[[1]][1]
    mexp$geneset<-cname2
    
    exp<-rbind(exp,mexp)
  }
}
setwd('D:/Code/Results/FigS2/FigS2B')
#write.table(exp,'GEO_geneset-auc(long_data).txt',col.names=T,row.names=F,sep='\t',quote=F)

#long->wide
data_wide<-reshape2::dcast(exp, geneset~exp$gene,
                           value.var = 'auc')
rownames(data_wide)<-data_wide[,1]
data_wide<-data_wide[,-1]
write.csv(data_wide,'GEO_geneset-auc.csv')
#
Fig.S2B <- pheatmap(as.matrix(data_wide),
                    border_color = "white", 
                    cellwidth = 9, cellheight = 9,
                    cluster_row = F,cluster_cols = F,
                    color = colorRampPalette(c("#FFF8E1", "#FAD7A0", "#EB984E"))(50),
                    na_col = "#FEF9E7", 
                    display_numbers = matrix(ifelse(wide_df2 > 0.7, "*"," "), nrow(wide_df2)), 
                    number_color = "black",
                    fontsize=10)
Fig.S2B

