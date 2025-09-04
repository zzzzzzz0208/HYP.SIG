
###===Figure 1===###

rm (list=ls())
gc()

#====loading data====####

library(circlize)
library(RColorBrewer)
library(graphics)
library(circlize)
library(RColorBrewer)
library(stringr)
library(ComplexHeatmap)
library(grImport2)
library(gridBase)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)

####====Fig. 1B====####
circos.clear()
Set3 <- brewer.pal(12,"Set3")
Set2 <- brewer.pal(8,"Set2")
Set1 <- brewer.pal(9,"Set1")
col <- c(Set3,Set2,Set1)

dataset<-read.table("38cancer.txt",header=F,sep="\t")
colnames(dataset)<-"dataset"
rownames(dataset)<-dataset[,1]
col_cancer <- c(col[1], col[2], col[3],col[4],rep(col[5],3),col[6],rep(col[7],2),
                rep(col[8],3),rep(col[9],3),col[10],col[11],rep(col[12],2),col[13],
                rep(col[14],4),rep(col[15],2),rep(col[16],3),rep(col[17],4),
                rep(col[18],2),col[19],col[20])
names(col_cancer) <- dataset$dataset

#画图
circos.clear()
circos.par(gap.degree = 2, cell.padding = c(0, 0, 0, 0),
           track.margin = c(0.01, 0.01))
circos.heatmap(dataset, split = dataset$dataset, col = col_cancer, track.height = 0.02,rownames.side = 'outside')

circos.track(ylim = c(0, 1), track.height=0.15, bg.border = "#EEEEEE", panel.fun = function(x, y) {
  circos.raster(image, CELL_META$xcenter, CELL_META$ycenter, 
                width = "0.3cm",
                facing = "inside")
  
})
sectors<-as.character(dataset$dataset)
circos.track(ylim = c(0, 1), sectors = sectors,
             bg.col = "#8190A5", bg.border = "#EEEEEE" , track.height = 0.18)
circos.trackText(x = rep(0.5, 38), y = rep(0.5, 38),
                 labels = paste0(rep('G',38), 1:38),
                 cex = 0.5, sectors = sectors, col = "white", font = 2, facing = "clockwise",
                 niceFacing=T)
draw.sector(center = c(0, 0), start.degree = 0, end.degree = 360,
            rou1 = 0.2, col = "#4D6381", border = "#EEEEEE")
text(0,0,"Hyp.sig",col = 'white',cex = 1,font = 2)

cohort<-c()
for(p in 1:nrow(dataset)){
  cname1<-strsplit(dataset[p,1],split="_")[[1]][1]
  cohort <- c(cohort,cname1)
}
cancer <- unique(col_cancer)
names(cancer) <- unique(cohort)
lgd_cancer = Legend(title = "Cancer", at = names(cancer),
                    legend_gp = gpar(fill = cancer))
draw(lgd_cancer, x = unit(1.2, "snpc"), just = "left")


####====Fig. 1C====####
geneset<-read.table("D:/Code/data/HYP.SIG-ENTREZ_ID.txt",header=T,sep="\t")
setwd("E:/Code/data/Results/Fig1")
#GO
EGO_ALL <- enrichGO(gene = geneset$ENTREZID, 
                    OrgDb = org.Hs.eg.db, 
                    ont = "ALL", 
                    pAdjustMethod = "BH", 
                    pvalueCutoff = 1, 
                    qvalueCutoff = 1, 
                    readable = TRUE) 
res_go <- EGO_ALL@result
write.csv(res_go,"ALL-GO_pathway.csv")
sig_res_go <- res_go[which(res_go$pvalue<0.05),] 
sig_res_go <- sig_res_go[order(sig_res_go$pvalue),]
write.csv(sig_res_go,"GO_pathway(p0.05).csv")
#KEGG
KK <- enrichKEGG(gene = geneset$ENTREZID, 
                 organism = "hsa", 
                 pvalueCutoff =1, 
                 qvalueCutoff = 1)
KK2 = setReadable(KK,
                  OrgDb = "org.Hs.eg.db",
                  keyType = "ENTREZID") 
res_kegg <- KK2@result
write.csv(res_kegg,"ALL-KEGG_pathway.csv")
sig_res_kegg <- res_kegg[which(res_kegg$pvalue<0.05),]
sig_res_kegg <- sig_res_kegg[order(sig_res_kegg$pvalue),]
write.csv(sig_res_kegg,"KEGG_pathway(p0.05).csv")
#Reactome
res_reactome <- enrichPathway(gene = geneset$ENTREZID, 
                              organism='human',
                              pAdjustMethod = "BH", 
                              pvalueCutoff = 1, 
                              qvalueCutoff = 1, 
                              readable = TRUE) 
write.csv(res_reactome,"ALL-Reactome_pathway.csv")
sig_res_reactome <- res_reactome[which(res_reactome$pvalue<0.05),]
sig_res_reactome <- sig_res_reactome[order(sig_res_reactome$pvalue),]
write.csv(sig_df,"Reactome_pathway(p0.05).csv")

#画图
data<-read.table('3pathway_results(p0.05).csv',header=T,sep=',')
pdf('enrichment_pathway.pdf',height=5,width=8)
Fig.1C<- ggplot(data,aes(x=Description, y=Count))+
  geom_bar(stat = "identity",
           position="dodge",
           aes(fill= -log10(pvalue)),width =0.75)+
  scale_fill_gradient2(low="#FFFDE7",mid="#FFE082",high="#B71C1C",
                       midpoint = mean(-log10(data$pvalue)))+
  theme_classic()+ 
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
  theme(
    axis.text.x = element_text(size=7,angle = 90,hjust = 1,vjust = 0.3),
    axis.text.y = element_text(size=7))+
  xlab(NULL)+ylab(NULL)
Fig.1C
dev.off()

