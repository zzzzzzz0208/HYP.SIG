
###===Figure 4===###

rm (list=ls())
gc()

#====loading data====####

library(psych)
library(GSVA)
library(reshape2)
library(tidyr)
library(circlize)
library(RColorBrewer)
library(stringr)
library(ComplexHeatmap)
library(grImport2)
library(gridBase)
library(dplyr)
library(data.table)
library(clusterProfiler)
library(ggplot2)
library(GSEABase)
library(estimate)
library(MCPcounter)
library(CIBERSORT)

####====Fig. 4A====####
setwd("D:/Code/data/Results/Fig4/Fig4A")
hallmark<-read.table("h.all.v2023.2.Hs.symbols.txt",header=F,row.names=1,sep="\t")
hallmark<-as.data.frame(t(hallmark))
rownames(hallmark)<-NULL
hallmark[hallmark==""] <- NA
#calculate hallmark pathway score
dir = "D:/GDC-TCGA_expression" 
file_list = list.files(path =dir, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)      
setwd("D:/Code/data/Results/Fig4/Fig4A/hallmark-GSVA_score")
for(f in 1:length(file_list)){
  exp<-read.table(file_list[f],header=T,row.names=1,sep=",")
  del<- which(apply(exp==0, 1, sum) > 0.3*ncol(exp))  
  qexp<- exp[-del,]
  t = as.matrix(qexp)                
  gs = as.list(hallmark)                    
  gs = lapply(gs, function(x) x[!is.na(x)]) 
  score = gsva(t, gs, method = "gsva", kcdf="Gaussian")
  
  cname1<-strsplit(file_list[f],split="/")[[1]][5]
  write.csv(score,cname1)
}
#correlation
dir1 = "D:/33TCGA-HYPSIG_score" 
file_list1 = list.files(path =dir1, pattern = "*.csv$",recursive = TRUE,full.names = TRUE) 
dir2 = "D:/Code/data/Results/Fig4/Fig4A/hallmark-GSVA_score" 
file_list2 = list.files(path =dir2, pattern = "*.csv$",recursive = TRUE,full.names = TRUE) 

xiangguan<-matrix(c("cancer","hallmark_pathway","spearman","p-value"),1,4)
for(f in 1:33){
  score<-read.table(file_list1[f],header=T,row.names=1,sep=",")
  hallmark<-read.table(file_list2[f],header=T,row.names=1,sep=",")
  print(all(rownames(score)==colnames(hallmark)))
  
  cname1<-strsplit(file_list1[f],split="/")[[1]][6]
  cname2<-strsplit(cname1,split="\\.")[[1]][1]
  for(i in 1:nrow(hallmark)){
    cor<-cor.test(as.numeric(score[,1]),as.numeric(hallmark[i,]),method = "spearman",exact=FALSE)
    xg=c(cname2,rownames(hallmark)[i],cor$estimate,cor$p.value)
    xiangguan<-rbind(xiangguan,xg)
  }
}
colnames(xiangguan)<-xiangguan[1,]
xiangguan<-as.data.frame(xiangguan[-1,])
xiangguan$fdr<-p.adjust(xiangguan$`p-value`,method = "BH")
setwd("D:/Code/data/Results/Fig4/Fig4A")
#write.table(xiangguan,"pancancer_correlation.txt",col.names=T,row.names=F,sep="\t",quote=F)

#画图数据
exp<-read.table("pancancer_correlation.txt",header=T,sep="\t")
dat_wide<-dcast(exp,hallmark_pathway~cancer,value.var = "spearman")
#save data
rownames(dat_wide)<-dat_wide[,1]
dat_wide<-dat_wide[,-1]
#write.csv(dat_wide,"画图宽数据.csv")
#
dat<-read.table("画图宽数据.csv",header=T,row.names=1,sep=",")
row_mean = as.data.frame(apply(dat,1,mean))
colnames(row_mean)<-"mean_cor"
data<-as.data.frame(row_mean[drop=F,order(row_mean$mean_cor,decreasing = T),]) 
data<-tibble::rownames_to_column(data, "hallmark") 
write.table(data,"pathway_mean(降序).txt",col.names=T,row.names=F,sep="\t",quote=F)
name<-data[1:10,1]
dat_new<-read.table("pancancer_correlation.txt",header=T,sep="\t")
dat_new<-dat_new[which(dat_new$hallmark_pathway%in%name),]
#write.table(dat_new,"pancancer_correlation(Rtop10).txt",col.names=T,row.names=F,sep="\t",quote=F)

#画图
df<-read.table("pancancer_correlation(Rtop10).txt",header=T,sep="\t")
df$hallmark_pathway<-as.character(df$hallmark_pathway)
df$hallmark_pathway = sub(".*?_", "", df$hallmark_pathway)
data$hallmark = sub(".*?_", "", data$hallmark)
group<-as.matrix(data$hallmark[1:10])
class(group[,1])
df$hallmark_pathway<- factor(df$hallmark_pathway,levels=rev(group)) 

Fig.4A <- ggplot(df,aes(x=cancer,y=hallmark_pathway))+
  geom_point(aes(color=spearman,size=-log10(p.value)))+
  scale_size_continuous(range=c(2,3.5))+ 
  scale_colour_gradientn(colours = c("#3B7FC7","yellow","#D41E2A"))+
  theme_bw()+
  theme(axis.text.x = element_text(size=8,angle = 45,hjust = 1,vjust = 1))+
  theme(axis.text.y = element_text(size=8))+
  xlab(NULL)+
  ylab(NULL)
Fig.4A


####====Fig. 4B====####
dir1 = "D:/GDC-TCGA_expression" 
file_list1 = list.files(path =dir1, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)
dir2 = "D:/GDC-TCGA_survival" 
file_list2 = list.files(path =dir2, pattern = "*.tsv$",recursive = TRUE,full.names = TRUE)
dir3 = "D:/33TCGA-HYPSIG_score" 
file_list3 = list.files(path =dir3, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)
#OS
HR_data<-matrix(c("cancer","HR","pvalue","up95","low95"),1,5)
for(f in 1:33){
  exp<-read.table(file_list1[f],header=T,row.names=1,sep=",")
  sur<-read.table(file_list2[f],header=T,row.names=1,sep="\t")
  score<-read.table(file_list3[f],header=T,row.names=1,sep=",")
  rownames(sur)<-gsub("-", "\\.", rownames(sur))
  jiaoji<-intersect(intersect(colnames(exp), rownames(sur)), rownames(score))
  
  sur_new<-sur[match(jiaoji, rownames(sur)), ]
  score_new<-score[drop=F,match(jiaoji, rownames(score)), ]
  exp_new<-subset(exp,select=jiaoji)
  texp<-as.data.frame(t(exp_new))
  
  all_dat<-cbind(sur_new[,c(1,3)],score_new,texp) 
  cname1<-strsplit(file_list3[f],split="/")[[1]][6]
  cname2<-strsplit(cname1,split="\\.")[[1]][1]
  name<-paste(cname2,".RData",sep="")
  #save(all_dat,file = name)
  tumor_dat<-all_dat[grep("\\.0[1-9][A-Z]",rownames(all_dat)),]  #tumor sample
  print(table(as.numeric(substr(rownames(tumor_dat),14,15))<10)) 
  #save(tumor_dat,file = name)
  
  #survival analysis
  group <- ifelse(tumor_dat$GSVA_score>median(tumor_dat$GSVA_score),'high','low') 
  surv_diff <- survdiff(Surv(OS.time,OS) ~ group, data = tumor_dat)
  p.val = 1 - pchisq(surv_diff$chisq, length(surv_diff$n) - 1)
  HR = (surv_diff$obs[2]/surv_diff$exp[2])/(surv_diff$obs[1]/surv_diff$exp[1])
  up95 = exp(log(HR) + qnorm(0.975)*sqrt(1/surv_diff$exp[2]+1/surv_diff$exp[1]))
  low95 = exp(log(HR) - qnorm(0.975)*sqrt(1/surv_diff$exp[2]+1/surv_diff$exp[1]))
  
  r<-c(cname2,HR,p.val,up95,low95)
  HR_data<-rbind(HR_data,r)
}
colnames(HR_data)<-HR_data[1,]
HR_data<-HR_data[-1,]
setwd("D:/Code/data/Results/Fig4/Fig4B")
#write.table(HR_data,"HR_OS.txt",col.names=T,row.names=F,sep="\t",quote=F)

#PFS
meta<-read.table("Survival_SupplementalTable_S1_20171025_xena_sp",
                 header=T,row.names=1,check.names=F,sep="\t") 
cli<-meta[,c("cancer type abbreviation","PFI.time","PFI")]  
cli<-na.omit(cli)
colnames(cli)<-c("cancer","survival_time","status")
rownames(cli)<-gsub("-", "\\.", rownames(cli))

HR_data<-matrix(c("cancer","HR","pvalue","up95","low95"),1,5)
for(f in 1:33){
  exp<-read.table(file_list1[f],header=T,row.names=1,sep=",")
  exp<-exp[,grep("A$",colnames(exp))] 
  score<-read.table(file_list2[f],header=T,row.names=1,sep=",")
  score<-score[drop=F,grep("A$",rownames(score)),]
  indd_exp <- substr(colnames(exp),1,15)
  colnames(exp)<-indd_exp
  indd_score <- substr(rownames(score),1,15)
  rownames(score)<-indd_score
  jiaoji<-intersect(intersect(colnames(exp), rownames(score)), rownames(cli))
  
  if(length(jiaoji)!=0){
    sur_new<-cli[match(jiaoji, rownames(cli)), ]
    score_new<-score[drop=F,match(jiaoji, rownames(score)), ]
    exp_new<-subset(exp,select=jiaoji)
    texp<-as.data.frame(t(exp_new))
    all_dat<-cbind(sur_new[,2:3],score_new,texp) 
    cname1<-strsplit(file_list1[f],split="/")[[1]][5]
    cname2<-strsplit(cname1,split="\\.")[[1]][1]
    name<-paste(cname2,".RData",sep="")
    #save(all_dat,file = name)
    tumor_dat<-all_dat[grep("\\.0[1-9]",rownames(all_dat)),]  
    print(table(as.numeric(substr(rownames(tumor_dat),14,15))<10))
    #save(tumor_dat,file = name)
    
    #survival analysis
    group <- ifelse(tumor_dat$GSVA_score>median(tumor_dat$GSVA_score),'high','low') 
    surv_diff <- survdiff(Surv(survival_time,status) ~ group, data = tumor_dat)
    p.val = 1 - pchisq(surv_diff$chisq, length(surv_diff$n) - 1)
    HR = (surv_diff$obs[2]/surv_diff$exp[2])/(surv_diff$obs[1]/surv_diff$exp[1])
    up95 = exp(log(HR) + qnorm(0.975)*sqrt(1/surv_diff$exp[2]+1/surv_diff$exp[1]))
    low95 = exp(log(HR) - qnorm(0.975)*sqrt(1/surv_diff$exp[2]+1/surv_diff$exp[1]))
    
    r<-c(cname2,HR,p.val,up95,low95)
    HR_data<-rbind(HR_data,r)
  }
}
colnames(HR_data)<-HR_data[1,]
HR_data<-HR_data[-1,]
#write.table(HR_data,"HR_PFS.txt",col.names=T,row.names=F,sep="\t",quote=F)

#画图数据
#OS
HR_OS<-read.table("HR_OS.txt",header=T,sep="\t")
HR_OS$type<-NA
HR_OS$type[which(HR_OS$pvalue>0.05)]<-"non"
HR_OS$type[which(HR_OS$pvalue<0.05&HR_OS$HR<1)]<-"Risk factor"
HR_OS$type[which(HR_OS$pvalue<0.05&HR_OS$HR>1)]<-"Protective factor"
HR_OS$class<-"OS"
#PFS
HR_PFS<-read.table("HR_PFS.txt",header=T,sep="\t")
HR_PFS$type<-NA
HR_PFS$type[which(HR_PFS$pvalue>0.05)]<-"non"
HR_PFS$type[which(HR_PFS$pvalue<0.05&HR_PFS$HR<1)]<-"Risk factor"
HR_PFS$type[which(HR_PFS$pvalue<0.05&HR_PFS$HR>1)]<-"Protective factor"
HR_PFS$class<-"PFS"
dat<-rbind(HR_OS,HR_PFS)

#画图
Fig.4B <- ggplot(dat,aes(x=cancer,y=class,fill=type))+
  geom_point(shape=22,color="white",size=5.5)+ 
  theme_bw()+
  theme(panel.grid = element_blank(),
        axis.text.x =element_text(angle =90,hjust =1,vjust=0.5,colour = "black"),
        axis.text.y =element_text(colour = "black"))+
  xlab(NULL) + ylab(NULL)+
  scale_fill_manual(values = c("#F2F3F4","#FFA726"))+  
  geom_vline(xintercept=c(1:33),linetype='dotted',col="#757575")+ 
  geom_hline(yintercept = c(1,2),linetype='dotted',col="#757575")+ 
  theme(axis.text =element_text(size = 8))
Fig.4B


####====Fig. 4C====####
setwd("D:/Code/data/Results/Fig4/Fig4C")
immune<-read.table("ImmuneGene.csv",header=T,row.names=1,sep=",")

dir1 = "D:/33TCGA-HYPSIG_score" 
file_list1 = list.files(path =dir1, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)
dir2 = "D:/GDC-TCGA_expression" 
file_list2 = list.files(path =dir2, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)

cor_df <- matrix(c("cancer","gene","spearman","p.value"),1,4)
for(f in 1:length(file_list1)){
  score<-read.table(file_list1[f],header=T,row.names=1,sep=",")
  exp<-fread(file_list2[f],sep=",")
  exp<-as.data.frame(exp)
  rownames(exp)<-exp[,1]
  exp<-exp[,-1]
  
  cor_Im_all <- as.data.frame(t(exp))
  cor_Im <- cor_Im_all[, colnames(cor_Im_all) %in% rownames(immune)] 
  cname1<-strsplit(file_list1[f],split="/")[[1]][6]
  cname2<-strsplit(cname1,split="\\.")[[1]][1]
  for(i in 1:ncol(cor_Im)){
    cor <- cor.test(as.numeric(cor_Im[,i]),as.numeric(score[,1]),method = "spearman",exact = FALSE)
    xg=c(cname2,colnames(cor_Im)[i],cor$estimate,cor$p.value)
    cor_df<-rbind(cor_df,xg)
  }
}
colnames(cor_df)<-cor_df[1,]
cor_df<-as.data.frame(cor_df[-1,])
cor_df$fdr<-p.adjust(cor_df$p.value,method = "BH")
write.table(cor_df,"IM75-HYPSIG_correlation.txt", col.names=T,row.names=F,sep="\t",quote=F)
#
cor_df<-as.data.frame(cor_df)
cor_wide<-dcast(cor_df,gene~cor_df$cancer,value.var = 'spearman')
rownames(cor_wide)<-cor_wide[,1]
cor_wide<-cor_wide[,-1]
df_new=cor_wide[rownames(immune),]
#write.csv(df_new,"IM75-HYPSIG_correlation(宽数据).csv")

#画图
IM75vsGSVAsig<-read.table("IM75-HYPSIG_correlation(宽数据).csv",
                          header=T,row.names=1,sep=",")
class(IM75vsGSVAsig[1,1])
Im <- fread('ImmuneGene.csv')

annotation_row <- data.frame(Genes=rownames(IM75vsGSVAsig))
annotation_row <- left_join(annotation_row,Im,by='Genes')
rownames(annotation_row) <- annotation_row$Genes
annotation_row <- annotation_row[,-1]
annotation_row['PDCD1LG2','Function'] = 'Inhibitory'
annotation_row[annotation_row$Function == 'N/A','Function'] <- 'HLA'

annotation_row$order <- annotation_row$Pathway
annotation_row$order <- str_replace_all(annotation_row[,'order'],"Atigen Presentation", '1')
annotation_row$order <- str_replace_all(annotation_row[,'order'],"Cell adhesion", '2')
annotation_row$order <- str_replace_all(annotation_row[,'order'],"Co-stimulator", '3')
annotation_row$order <- str_replace_all(annotation_row[,'order'],"Co-inhibitor", '4')
annotation_row$order <- str_replace_all(annotation_row[,'order'],"Other", '7')
annotation_row$order <- str_replace_all(annotation_row[,'order'],"Receptor", '5')
annotation_row$order <- str_replace_all(annotation_row[,'order'],"ligand", '6')

annotation_row <- annotation_row[order(annotation_row$order),]
mat <- as.matrix(IM75vsGSVAsig[rownames(annotation_row),])
#Fig.4C
circlize_plot <- function(){
  
  plot.new()
  circle_size = unit(1, "snpc") 
  pushViewport(viewport(x = 0, y = 0.5, width = circle_size, height = circle_size,
                        just = c("left", "center")))
  par(omi = gridOMI(), new = TRUE)
  
  circos.clear()
  circos.par("gap.after" = c(1,1,1,1,1,1,10),
             'start.degree' = 90)
  
  path <- data.frame(Path = annotation_row$Pathway)
  rownames(path) <- rownames(annotation_row)

  col_path <- c("#E53935","#29B6F6","#1D8348","#39546B","#E58970","#8E9ECE","#A2D9CE")
  names(col_path) <- unique(annotation_row$Pathway)
  
  circos.heatmap(path, split = path$Path, col = col_path, track.height = 0.02,rownames.side = 'outside')
  
  col_mat = colorRamp2(c(-1, 0, 1),  c("#21618C", "white", "#8D4A2A"))
  circos.heatmap(mat, split = annotation_row$Pathway, col = col_mat, track.height = 0.7)
  
  col_fun <- c("#138D75","#DCE775","#21618C")
  names(col_fun) <-  unique(annotation_row$Function)
  circos.heatmap(annotation_row$Function, col = col_fun, track.height = 0.01)
  
  circos.yaxis("left", at=1:30,labels = NULL, track.index =  3, sector.index = "Atigen Presentation",labels.cex = 0.7,tick=T,labels.niceFacing=F)
  
  lgd_path = Legend(title = "Track1-Pathway", at = names(col_path), 
                    legend_gp = gpar(fill = col_path),nrow=1)
  lgd_cor = Legend(title = "Track2-Corelation Spearman", col_fun = col_mat,direction = 'horizontal')
  
  lgd_fun = Legend(title = "Track3-Function", at = names(col_fun), 
                   legend_gp = gpar(fill = col_fun),nrow=1)
  upViewport()
  
  h = dev.size()[2]
  lgd_list = packLegend(lgd_path, lgd_cor, lgd_fun, max_height = unit(0.9*h, "inch"))
  draw(lgd_list, x = circle_size, just = "left")
}
circlize_plot()


####====Fig. 4D====####
setwd("D:/Code/data/Results/Fig4")
meta <- fread('Survival_SupplementalTable_S1_20171025_xena_sp')
meta <- as.data.frame(meta)
load("bulkExpMatrix.RData") #TCGA pan-cancer expression
bulkExpMatrix2 <- as.data.frame(bulkExpMatrix)
bulkExpMatrix2 <- tibble::rownames_to_column(bulkExpMatrix2, "ID")
#write.table(bulkExpMatrix2,'bulkExpMatrix.txt',col.names=T,row.names=F,sep='\t',quote=F)

#estimate
in.file <- 'pancancer_exp.txt' 
outfile2E <- 'ESTIMATE_input.gct' 
outputGCT(in.file, outfile2E) 
filterCommonGenes(input.f= in.file, output.f= outfile2E, id="GeneSymbol") 
estimateScore("ESTIMATE_input.gct", "ESTIMATE_score.gct") 
#plotPurity(scores="ESTIMATE_score.gct", samples="s516") 

ESTIMATE_score <- read.table("ESTIMATE_score.gct", skip = 2, header = TRUE,row.names = 1)
ESTIMATE_score <- ESTIMATE_score[,2:ncol(ESTIMATE_score)]
setwd("D:/Code/data/Results/Fig4/Fig4D")
write.csv(ESTIMATE_score,'pancancer-estimate_result.csv')

#correlation
setwd("D:/Code/data/Results/Fig4")
meta <- fread('Survival_SupplementalTable_S1_20171025_xena_sp')
load("bulkExpMatrix.RData")
load('gsvaSig.RData') #HYP.SIG score
dat<-read.table('pancancer-estimate_result.csv',header=T,row.names=1,sep=',',check.names = F)
colnames(dat)<-gsub("\\.", "-", colnames(dat))

tscore<-as.data.frame(t(gsvaSig))
tscore <- tibble::rownames_to_column(tscore, "sample")
df1<-merge(meta[,c(1,3)],tscore,by='sample')
tdat<-as.data.frame(t(dat))
tdat <- tibble::rownames_to_column(tdat, "sample")
df2<-merge(meta[,c(1,3)],tdat,by='sample')

cancer<-unique(df1$`cancer type abbreviation`)
#
a<-as.data.frame(df1[which(df1$`cancer type abbreviation`==cancer[1]),])
b<-as.data.frame(df2[which(df2$`cancer type abbreviation`==cancer[1]),]) 
print(all(a$sample == b$sample))

df<-as.data.frame(matrix(c('cancer','cell_type','cor','pvalue'),1,4))
for(i in 3:ncol(b)){
  cor <- cor.test(as.numeric(a[,3]),as.numeric(b[,i]),method = "spearman",exact = F)
  xg<-c(cancer[1],colnames(b)[i],cor$estimate,cor$p.value)
  df<-rbind(df,xg)
}
colnames(df)<-df[1,]
df<-df[-1,]

for(f in 2:30){
  a<-as.data.frame(df1[which(df1$`cancer type abbreviation`==cancer[f]),]) 
  b<-as.data.frame(df2[which(df2$`cancer type abbreviation`==cancer[f]),]) 
  print(all(a$sample == b$sample))
  
  mdf<-as.data.frame(matrix(c('cancer','cell_type','cor','pvalue'),1,4))
  for(i in 3:ncol(b)){
    cor <- cor.test(as.numeric(a[,3]),as.numeric(b[,i]),method = "spearman",exact = FALSE)
    xg<-c(cancer[f],colnames(b)[i],cor$estimate,cor$p.value)
    mdf<-rbind(mdf,xg)
  }
  colnames(mdf)<-mdf[1,]
  mdf<-mdf[-1,]
  
  df<-rbind(df,mdf)
}
df$fdr<-p.adjust(df$pvalue,method = 'BH')
#setwd("D:/Code/data/Results/Fig4/Fig4D")
#write.table(df,'pancancer_correlation.txt',col.names=T,row.names=F,sep='\t',quote=F)

df<-read.table('pancancer_correlation.txt',header=T,sep='\t')
df$label<-NA
for(i in 1:nrow(df)){
  if(df[i,4]<0.05){
    df[i,6]<-'Significant'
  }else{
    df[i,6]<-'Not significant'
  }
}
range(df$cor)
#画图
Fig.4D <- ggplot(data = df, aes(x=cancer,y=cell_type))+
  geom_point(aes(size=-log10(pvalue),color=cor,shape=label))+
  scale_size(range = c(2,4.5))+
  scale_shape_manual(values = c(15, 19))+
  theme_bw()+ 
  theme(panel.grid=element_blank())+
  scale_color_gradient2(low = "#E65100", mid = "white", high = "#21618C")+
  theme(axis.text.x = element_text(angle = 90,size = 8),
        axis.text.y = element_text(size=8),
        axis.title = element_text(size=10))+
  xlab(NULL)+ylab(NULL)
Fig.4D


####====Fig. 4E====####
setwd("D:/Code/data/Results/Fig4")
meta <- fread('Survival_SupplementalTable_S1_20171025_xena_sp')
meta <- as.data.frame(meta)
load("bulkExpMatrix.RData")

probesets <- read.table(curl("http://raw.githubusercontent.com/ebecht/MCPcounter/master/Signatures/probesets.txt"),sep="\t",stringsAsFactors=FALSE,colClasses="character")
genes <- read.table(curl("http://raw.githubusercontent.com/ebecht/MCPcounter/master/Signatures/genes.txt"),sep="\t",stringsAsFactors=FALSE,header=TRUE,colClasses="character",check.names=FALSE)
res<- MCPcounter.estimate(bulkExpMatrix,
                          featuresType="HUGO_symbols",
                          probesets=probesets,
                          genes=genes)
#setwd("D:/Code/data/Results/Fig4/Fig4E")
#write.csv(res,'pancancer-MCPcounter_result.csv')

#correlation
setwd("D:/Code/data/Results/Fig4")
meta <- fread('Survival_SupplementalTable_S1_20171025_xena_sp')
load("bulkExpMatrix.RData")
load('gsvaSig.RData')
setwd("D:/Code/data/Results/Fig4/Fig4E")
dat<-read.table('pancancer-MCPcounter_result.csv',
                header=T,row.names=1,sep=',',check.names = F)

tscore<-as.data.frame(t(gsvaSig))
tscore <- tibble::rownames_to_column(tscore, "sample")
df1<-merge(meta[,c(1,3)],tscore,by='sample')
tdat<-as.data.frame(t(dat))
tdat <- tibble::rownames_to_column(tdat, "sample")
df2<-merge(meta[,c(1,3)],tdat,by='sample')

cancer<-unique(df1$`cancer type abbreviation`)
#
a<-as.data.frame(df1[which(df1$`cancer type abbreviation`==cancer[1]),]) 
b<-as.data.frame(df2[which(df2$`cancer type abbreviation`==cancer[1]),])
print(all(a$sample == b$sample))

df<-as.data.frame(matrix(c('cancer','cell_type','cor','pvalue'),1,4))
for(i in 3:ncol(b)){
  cor <- cor.test(as.numeric(a[,3]),as.numeric(b[,i]),method = "spearman",exact = F)
  xg<-c(cancer[1],colnames(b)[i],cor$estimate,cor$p.value)
  df<-rbind(df,xg)
}
colnames(df)<-df[1,]
df<-df[-1,]

for(f in 2:30){
  a<-as.data.frame(df1[which(df1$`cancer type abbreviation`==cancer[f]),]) 
  b<-as.data.frame(df2[which(df2$`cancer type abbreviation`==cancer[f]),])
  print(all(a$sample == b$sample))
  
  mdf<-as.data.frame(matrix(c('cancer','cell_type','cor','pvalue'),1,4))
  for(i in 3:ncol(b)){
    cor <- cor.test(as.numeric(a[,3]),as.numeric(b[,i]),method = "spearman",exact = FALSE)
    xg<-c(cancer[f],colnames(b)[i],cor$estimate,cor$p.value)
    mdf<-rbind(mdf,xg)
  }
  colnames(mdf)<-mdf[1,]
  mdf<-mdf[-1,]
  
  df<-rbind(df,mdf)
}
df$fdr<-p.adjust(df$pvalue,method = 'BH')
setwd("D:/Code/data/Results/Fig4/Fig4E")
write.table(df,'pancancer_correlation.txt',col.names=T,row.names=F,sep='\t',quote=F)

df<-read.table('pancancer_correlation.txt',header=T,sep='\t')
df$label<-NA
for(i in 1:nrow(df)){
  if(df[i,4]<0.05){
    df[i,6]<-'Significant'
  }else{
    df[i,6]<-'Not significant'
  }
}
range(df$cor)
#画图
Fig.4E<-ggplot(data = df, aes(x=cancer,y=cell_type))+
  geom_point(aes(size=-log10(pvalue),color=cor,shape=label))+
  scale_size(range = c(2,4.5))+
  scale_shape_manual(values = c(15, 19))+
  theme_bw()+ 
  theme(panel.grid=element_blank())+
  scale_color_gradient2(low = "#E65100", mid = "white", high = "#21618C",midpoint = 0)+
  theme(axis.text.x = element_text(angle = 45,size = 8,hjust = 1,vjust = 1),
        axis.text.y = element_text(size=8),
        axis.title = element_text(size=10))+
  theme(axis.text.x = element_blank())+ 
  theme(axis.text.y = element_blank())+ 
  theme(legend.position = "none")+ 
  xlab(NULL)+ylab(NULL)
Fig.4E


####====Fig. 4F====####
setwd("D:/Code/data/Results/Fig4")
meta <- fread('Survival_SupplementalTable_S1_20171025_xena_sp')
meta <- as.data.frame(meta)
load("bulkExpMatrix.RData")
#cibersort
bulkExpMatrix2 = 2^bulkExpMatrix-1 
Res <- cibersort(sig_matrix, bulkExpMatrix, perm = 1000, QN = F)
setwd("D:/Code/data/Results/Fig4/Fig4F")
#write.csv(Res,'pancancer-cibersort_result.csv')

#correlation
setwd("D:/Code/data/Results/Fig4")
meta <- fread('Survival_SupplementalTable_S1_20171025_xena_sp')
meta<-as.data.frame(meta)
load("bulkExpMatrix.RData")
load('gsvaSig.RData')
setwd("D:/Code/data/Results/Fig4/Fig4F")
dat<-read.table('pancancer-cibersort_result.csv',
                header=T,row.names=1,sep=',',check.names = F)

tscore<-as.data.frame(t(gsvaSig))
tscore <- tibble::rownames_to_column(tscore, "sample")
df1<-merge(meta[,c(1,3)],tscore,by='sample')
tdat <- tibble::rownames_to_column(dat, "sample")
df2<-merge(meta[,c(1,3)],tdat,by='sample')
df2<-df2[,-c(25:27)]

cancer<-unique(df1$`cancer type abbreviation`)
#
a<-as.data.frame(df1[which(df1$`cancer type abbreviation`==cancer[1]),])
b<-as.data.frame(df2[which(df2$`cancer type abbreviation`==cancer[1]),]) 
print(all(a$sample == b$sample))

df<-as.data.frame(matrix(c('cancer','cell_type','cor','pvalue'),1,4))
for(i in 3:ncol(b)){
  cor <- cor.test(as.numeric(a[,3]),as.numeric(b[,i]),method = "spearman",exact = F)
  xg<-c(cancer[1],colnames(b)[i],cor$estimate,cor$p.value)
  df<-rbind(df,xg)
}
colnames(df)<-df[1,]
df<-df[-1,]

for(f in 2:30){
  a<-as.data.frame(df1[which(df1$`cancer type abbreviation`==cancer[f]),]) 
  b<-as.data.frame(df2[which(df2$`cancer type abbreviation`==cancer[f]),]) 
  print(all(a$sample == b$sample))
  
  mdf<-as.data.frame(matrix(c('cancer','cell_type','cor','pvalue'),1,4))
  for(i in 3:ncol(b)){
    cor <- cor.test(as.numeric(a[,3]),as.numeric(b[,i]),method = "spearman",exact = FALSE)
    xg<-c(cancer[f],colnames(b)[i],cor$estimate,cor$p.value)
    mdf<-rbind(mdf,xg)
  }
  colnames(mdf)<-mdf[1,]
  mdf<-mdf[-1,]
  df<-rbind(df,mdf)
}
df$fdr<-p.adjust(df$pvalue,method = 'BH')
setwd("D:/Code/data/Results/Fig4/Fig4F")
#write.table(df,'pancancer_correlation.txt',col.names=T,row.names=F,sep='\t',quote=F)

df<-read.table('pancancer_correlation.txt',header=T,sep='\t')
df$label<-NA
for(i in 1:nrow(df)){
  if(is.na(df[i,4])==F){
    if(df[i,4]<0.05){
      df[i,6]<-'Significant'
    }else{
      df[i,6]<-'Not significant'
    }
  }
}
range(df$cor)
#画图
Fig.4F <- ggplot(data = df, aes(x=cancer,y=cell_type))+
  geom_point(aes(size=-log10(pvalue),color=cor,shape=label))+
  scale_size(range = c(2,4.5))+
  scale_shape_manual(values = c(15, 19))+
  theme_bw()+ 
  theme(panel.grid=element_blank())+
  scale_color_gradient2(low = "#E65100", mid = "white", high = "#21618C")+
  theme(axis.text.x = element_text(angle = 48,size = 8,hjust = 1,vjust = 1),
        axis.text.y = element_text(size=8),
        axis.title = element_text(size=10))+
  theme(axis.text.x = element_blank())+ 
  theme(axis.text.y = element_blank())+ 
  theme(legend.position = "none")+ 
  xlab(NULL)+ylab(NULL)
Fig.4F

