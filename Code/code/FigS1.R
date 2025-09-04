
###===Figure S1===###

rm (list=ls())
gc()

#====loading data====####

library(hdf5r)
library(Seurat)
library(scales)
library(dplyr)
library(msigdbr)
library(GSVA)
library(ggplot2)
library(ggsci)
library(RColorBrewer)
library(scales)

####====Fig. S1====####
cell_anno<-read.table("D:/TISCH2_data/LIHC_GSE125449_CellMetainfo_table.tsv",header = T,sep = "\t") #meta information
pbmc.data <- Read10X_h5("D:/TISCH2_data/LIHC_GSE125449_expression.h5") #scRNA_expression 
#dim(pbmc.data)
table(cell_anno$Cell==colnames(pbmc.data)) 
pbmc <- CreateSeuratObject(pbmc.data,
                           project = "pbmc.data",
                           min.cells = 3,
                           min.features = 200) 
table(cell_anno$Cell==colnames(pbmc))
pbmc@meta.data<-cbind(pbmc@meta.data,cell_anno) 
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-") 
pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5) 

#hypoxia geneset
geneset<-read.table("D:/Code/data/Nature Metabolism-15.txt",header=F,sep="\t")
colnames(geneset)<-"Hypoxia"
gene_list<-as.list(geneset)
#GSVA
matrix <- as.matrix(pbmc@assays$RNA@data)
data_ES <- gsva(matrix,gene_list,method="ssgsea",kcdf="Gaussian",abs.ranking=TRUE)
score<-t(data_ES)
colnames(score)<-"GSVA_score"
pbmc@meta.data<-cbind(pbmc@meta.data,score)
save(pbmc,file="D:/LIHC_GSE125449_GSVA.RData")

#UMAP图
load('D:/LIHC_GSE125449_GSVA.RData') #pbmc
ggplot(pbmc@meta.data, aes(UMAP_1, UMAP_2,color=Celltype..major.lineage.))+
  geom_point(size=0.5,alpha = 0.5)+
  labs(colour = "Cell type")+
  theme_classic()+
  theme(axis.title.x =element_text(size=12), axis.title.y =element_text(size=12))+
  theme(axis.text.x =element_text(size=10), axis.text.y= element_text(size=10))

#GSVA_score图
ggplot(pbmc@meta.data, aes(UMAP_1, UMAP_2,color=GSVA_score))+
  geom_point(size=0.5)+
  scale_colour_gradient2(low = "#3498DB",mid = "#FCF3CF",high = "#F44336")+
  labs(colour = "GSVA score")+theme_classic()+
  theme(axis.title.x =element_text(size=12), axis.title.y =element_text(size=12))+
  theme(axis.text.x =element_text(size=10), axis.text.y= element_text(size=10))

#山脊图
df<-as.data.frame(pbmc@meta.data)
ggplot(df, aes(x = GSVA_score, y = Celltype..major.lineage., fill = Celltype..major.lineage.)) + 
  geom_density_ridges(scale = 3)+
  theme_classic()+
  theme(legend.position = "none")+ 
  xlab("GSVA Score") +
  ylab(NULL)+
  theme(axis.title.x = element_text(size=12))+
  theme(axis.text = element_text(size=10))
Fig.S1

