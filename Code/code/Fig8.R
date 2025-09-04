
###===Figure 8===###

rm (list=ls())
gc()

#====loading data====####

library(data.table)
library(dplyr)
library(ggsci)
library(ggradar)
library(ComplexHeatmap)
library(circlize)
library(scales)
library(ggplot2)
library(plyr)
library(eulerr)

####====Fig. 8A====####
setwd('D:/Code/data/Results/Fig8')
load('68_HYP.SIG.Rdata')
load('crispr.Rdata')
source('sig_others.R')

rank <- apply(crispr,1,function(z){ mean(z,na.rm=T)})
rank <- data.frame(meanZ=rank,row.names = rownames(crispr))
rank$genes <- rownames(crispr)
rank <- rank[order(rank$meanZ),]
rank$order <- order(rank$meanZ)

#signatures with immune resistant genes
num <- c('Hyp.Sig', 
         'ImmuneCells.Sig',
         'TcellExc.Sig',
         'IMS.Sig',
         'LRRC15.CAF.Sig',
         'CRMA.Sig')

compare_crs <- data.frame(row.names = num)
row <- data.frame(row.names =  rank$genes)
ft <- data.frame()

for(i in c(0.03,0.05,0.1,0.15)){ #top3% 5% 10% 15%
  for(j in num){
    if ( j == "ImmuneCells.Sig"){
      sig <- readRDS('F:/ImSig.rds')
    }else if (j == 'TcellExc.Sig'){
      load("F:/FINAL_Tcell_Exclusion.sig.RData")
      sig <- exc.sig$exc.up
    } else if (j == 'TRS.Sig'){
      sig <- TRS.Sig
    } else if (j == 'LRRC15.CAF.Sig'){
      sig <- LRRC15.CAF.Sig
    } else if (j == 'IPRES.Sig'){
      sig <- IPRES.Sig
    } else if (j == "CRMA.Sig"){
      sig <- CRMA.Sig
    } else if (j == 'Hyp.Sig') {
      sig <- Hyp.Sig
    } 
    row[,j] <- ifelse(rank$genes %in% sig,'p','n')
    
    r <- rank[rank$genes %in% sig,]
    
    compare_crs[j,paste(i)] <- sum(r$order<=nrow(rank)*i) / nrow(r) 
    
    ft[paste(i,'1'),j] <- sum(r$order<=nrow(rank)*i)
    ft[paste(i,'0'),j] <- nrow(r)-sum(r$order<=nrow(rank)*i)
    
    print(paste(j , i*100,'%' , sum(r$order<=nrow(rank)*i),nrow(r)))
  }
}
compare_crs <- as.data.frame(t(compare_crs))
compare_crs$sig <- as.character(paste('top',as.numeric(rownames(compare_crs))*100,'%','top-ranked genes'))
compare_crs$sig <- factor(compare_crs$sig,levels = compare_crs$sig)
compare_crs <- compare_crs[,c(ncol(compare_crs),1:(ncol(compare_crs)-1))]

#画图
Fig.8A <- ggradar(compare_crs,
                  values.radar = c("0","10.3%","20.6%"),
                  grid.min = 0,
                  grid.mid = 0.103,
                  grid.max = 0.206,
                  axis.label.size=4,
                  grid.label.size=4, 
                  group.point.size=3.5,
                  group.line.width=1.2, 
                  legend.position='right',
                  group.colours = c("#FAD7A0",'#FFCA28','#FFA726','#D68910'))
Fig.8A


####====Fig. 8B====####
exp<-fread('D:/CRISPRGeneEffect.23Q2.csv') 
exp<-as.data.frame(exp)
rownames(exp)<-exp[,1]
exp<-exp[,-1]

for(i in 1:ncol(exp)){
  colnames(exp)[i]<-strsplit(colnames(exp)[i],split=" ")[[1]][1]
}

df_rank <- as.data.frame(t(exp))

rank <- apply(df_rank,1,function(z){ mean(z,na.rm=T)})
rank <- data.frame(meanZ=rank,row.names = rownames(df_rank))
rank$genes <- rownames(df_rank)
rank <- rank[order(rank$meanZ),]
rank$order <- order(rank$meanZ)

r <- rank[rank$genes %in% Hyp.Sig,]
df_rank <- df_rank[rownames(r)[r$order<nrow(rank)*0.15],] #top 15% genes
df_rank$`mean Z Scores` <- rank[rownames(df_rank),'meanZ']
df_rank <- t(df_rank)

df_rank2 <- df_rank[c(1:10, (nrow(df_rank)-10):nrow(df_rank)),]
range(df_rank2,na.rm=T)

row_ha = rowAnnotation(cohort = rownames(df_rank2),
                       col = list(cohort = c("ACH-000004" = "#FFCC80", 
                                             "ACH-000005" = "#27AE60", 
                                             "ACH-000007" = "#A2D9CE",
                                             "ACH-000009" = "#FCF3CF",
                                             "ACH-000011" = "#FFCDD2", 
                                             "ACH-000012" = "#A9CCE3", 
                                             "ACH-000013" = "#90A4AE",
                                             "ACH-000014" = "#BCAAA4", 
                                             "ACH-000015" = "#9FA8DA", 
                                             "ACH-000017" = "#DCE775",
                                             "ACH-002283" = "#AED581", 
                                             "ACH-002284" = "#FFB300", 
                                             "ACH-002285" = "#FFF176",
                                             "ACH-002294" = "#80DEEA", 
                                             "ACH-002295" = "#B3E5FC", 
                                             "ACH-002296" = "#B39DDB",
                                             "ACH-002297" = "#CE93D8",
                                             "ACH-002298" = "#FF7043", 
                                             "ACH-002304" = "#F48FB1",
                                             "ACH-002305" = "#CD6155",
                                             "mean Z Scores" = "#212121")))
Fig.8B <- Heatmap(df_rank2, name = "CRISPR Scores",
                  row_title = NULL,
                  cluster_rows = F,
                  cluster_columns = F,
                  col = colorRamp2(c(-3, 0, 1), c("#2471A3","#EAEDED","#BA4A00")),
                  show_row_names = T, show_column_names = T,
                  width = ncol(df_rank2)*unit(5, "mm"), 
                  height = nrow(df_rank2)*unit(5, "mm"),
                  rect_gp = gpar(col = "black", lwd = 2),
                  na_col = 'white',
                  row_split = c(rep('a',10),rep('b',11)),
                  column_names_side = c('top'),
                  right_annotation = row_ha)
Fig.8B


####====Fig. 8C====####
load('D:/Code/data/Results/Fig8/crispr.Rdata')
df_rank <- crispr

rank <- apply(crispr,1,function(z){ mean(z,na.rm=T)})
rank <- data.frame(meanZ=rank,row.names = rownames(crispr))
rank$genes <- rownames(crispr)
rank <- rank[order(rank$meanZ),]
rank$order <- order(rank$meanZ)

r <- rank[rank$genes %in% Hyp.Sig,]
df_rank <- df_rank[rownames(r)[r$order<nrow(rank)*0.15],] #top 15% genes
df_rank$`mean Z Scores` <- rank[rownames(df_rank),'meanZ']
df_rank <- t(df_rank)

range(df_rank,na.rm=T)

row_ha = rowAnnotation(cohort = rownames(df_rank),
                       col = list(cohort = c("Freeman 2019--NK--Melanoma--B16" = "#FFCC80", 
                                             "Freeman 2019--OT1--Melanoma--B16" = "#27AE60", 
                                             "Kearney 2018--NK_10--Colon--MC38" = "#A2D9CE",
                                             "Kearney 2018--T_IgG--Colon--MC38" = "#FCF3CF",
                                             "Kearney 2018--T_PD1--Colon--MC38" = "#FFCDD2", 
                                             "Lawson 2020--Mid_CTL--Breast--EMT6HA" = "#A9CCE3", 
                                             "Lawson 2020--Mid_CTL--Breast--X4T1HA" = "#90A4AE",
                                             "Lawson 2020--Mid_CTL--Colon--CT26HA" = "#BCAAA4", 
                                             "Lawson 2020--Mid_CTL--Colon--MC38OVA" = "#9FA8DA", 
                                             "Lawson 2020--Mid_CTL--Melanoma--B16OVA" = "#DCE775",
                                             "Lawson 2020--Mid_CTL--Renal--RencaHA" = "#AED581", 
                                             "Manguso 2017--GVAX--Melanoma--B16" = "#FFB300", 
                                             "Manguso 2017--GVAX+PD1--Melanoma--B16" = "#FFF176",
                                             "Pan 2018--OT1--Melanoma--B16" = "#80DEEA", 
                                             "Pan 2018--Pmel1--Melanoma--B16" = "#FF7043", 
                                             "Patel 2017--1--Melanoma--Mel624" = "#F48FB1",
                                             "Vredevoogd 2019--MART1--Melanoma--D10 IFNGR1-" = "#CD6155",
                                             "mean Z Scores" = "#212121")))
Fig.8C <- Heatmap(df_rank, name = "CRISPR immune Scores",
                  row_title = NULL,
                  cluster_rows = F,
                  cluster_columns = F,
                  col = colorRamp2(c(-2, 0, 2), c("#2471A3","#EAEDED","#DC7633")),
                  show_row_names = T, show_column_names = T,
                  width = ncol(df_rank)*unit(5, "mm"), 
                  height = nrow(df_rank)*unit(5, "mm"),
                  rect_gp = gpar(col = "black", lwd = 2),
                  na_col = 'white',
                  column_names_side = c('top'),
                  right_annotation = row_ha)
Fig.8C


####====Fig. 8D====####
setwd('D:/Code/data/Results/Fig8')
load('17cohort-top15%genes.Rdata') #sig1
load('1078cell_line-top15%genes.Rdata') #sig2
#
length(sig1) <- 16
dat<-data.frame(sig1,sig2)
colnames(dat)<-c('17cohort','1078cell line')

venn_list <- as.list(dat) 
venn_list <- purrr::map(venn_list, na.omit)
venn_list <- lapply(venn_list, function(x) x[x != ""]) 
venn_list <- lapply(venn_list, unique)

Fig.8D <- plot(euler(
  venn_list,
  shape = "circle"),  
  quantities = list(type = c("percent","counts"),cex=1),
  labels=list(cex=1),
  edges = list(col = "#8D6E63", lex = 1.5), 
  fills = list(fill = c("#BCCFD3","#FB8C00"),alpha=0.7))
Fig.8D


####====Fig. 8E====####
setwd('D:/Code/data/Results/Fig8')
anno<-fread('GSE115978_cell.annotations.csv.gz')
anno<-as.data.frame(anno)

exp<-fread('D:/GSE115978_counts.csv.gz') #expression
exp<-as.data.frame(exp)
rownames(exp)<-exp[,1]
exp<-exp[,-1]

#malignant cell
cell<-anno[which(anno$cell.types=='Mal'),]
maldata<-exp[,which(colnames(exp) %in% cell$cells)]

table(cell$treatment.group) 

NT_cell<-cell[which(cell$treatment.group=='treatment.naive'),1]
NTdata<-maldata[,which(colnames(maldata) %in% NT_cell)]
NR_cell<-cell[which(cell$treatment.group=='post.treatment'),1]
NRdata<-maldata[,which(colnames(maldata) %in% NR_cell)]

#
load('1078cell_line+17cohort-gene.Rdata')
expcell<-as.data.frame(matrix(c('gene','group1','group2','freq','percent'),1,5))
for(f in 1:length(sig_all)){
  NTdat<-NTdata[rownames(NTdata)== sig_all[f],]
  NRdat<-NRdata[rownames(NRdata)== sig_all[f],]
  
  a<-length(which((NTdat[1,]!=0)))
  freq1<-a/ncol(NTdat)
  freq2= 1-freq1
  
  b<-length(which((NRdat[1,]!=0)))
  freq3<-b/ncol(NRdat)
  freq4= 1-freq3
  
  x1<-c(sig_all[f],'NT','Exp',a,freq1)
  x2<-c(sig_all[f],'NT','Non-exp',ncol(NTdat)-a,freq2)
  x3<-c(sig_all[f],'NR','Exp',b,freq3)
  x4<-c(sig_all[f],'NR','Non-exp',ncol(NRdat)-b,freq4)
  expcell<-rbind(expcell,x1,x2,x3,x4)
}
colnames(expcell)<-expcell[1,]
expcell<-expcell[-1,]
write.table(expcell,'免疫治疗患者肿瘤细胞中表达特定基因的百分比.txt',
            col.names=T,row.names=F,sep='\t',quote=F)

#画图
expcell$percent<- expcell$percent*100
expcell$label = paste0(sprintf("%.1f", as.numeric(expcell$percent)), "%")

for(i in 1:length(sig_all)){
  dat<-expcell[expcell$gene==sig_all[i],]
  
  pvalue <- chisq.test(c(dat$freq,ncol=2))$p.value  
  
  pdf(paste0(sig_all[i],'.pdf'),height = 2.5,width = 1.9)
  Fig.8E <- ggplot(dat,aes(group1,percent,fill=group2))+
    geom_bar(stat="identity",position = position_stack())+
    scale_fill_manual(values = c("#2471A3","#DB423E"),
                      label=c("Expressed","Non-expressed"))+
    scale_y_continuous(labels = scales::percent_format(scale = 1))+ 
    labs(x=NULL,y="Percent Weidght",
         fill="")+
    geom_text(aes(label=label),vjust=2,size=4,color="black")+
    annotate(geom = "text",
             cex=4.5,
             x=1.5, y=105, 
             label=paste0("P ", ifelse(pvalue<0.001, "< 0.001", paste0("= ",round(pvalue,3)))), 
             color="black")+
    theme_classic()+
    theme(legend.position = "top",
          legend.text = element_text(size=8),
          axis.text = element_text(size=8),
          axis.title = element_text(size=8))
  print(Fig.8E)
  dev.off()
}

