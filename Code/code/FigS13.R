
###===Figure S13===###

rm (list=ls())
gc()

#====loading data====####

library(ggplot2)
library(ggpubr)

####====Fig. S13====####
setwd('D:/Code/data/Results/FigS13/HYP.SIG_expression+lables')
exp<-read.table('GS4630.csv',header=T,row.names=1,sep=',')
#GSE109110
expnew <- exp[c(4:6,10:12),] #肿瘤相关巨噬细胞
#GSE70214
expnew<-exp[seq(2, nrow(exp), by = 2), ] #未经处理的NK细胞

groups<-list(c("Normoxia","Hypoxia"))
Fig.S13 <- ggplot(expnew, aes(x = labels, y = SLC2A1, fill = labels)) + 
  geom_boxplot(size=0.4,width=0.4,linetype="dashed") +
  stat_boxplot(aes(ymin = after_stat(lower), ymax = after_stat(upper)),
               outlier.fill="white",outlier.color="white",
               width=0.4,size=0.4)+  
  stat_boxplot(geom = "errorbar",aes(ymin=..ymax..),width=0.1,color="black")+
  stat_boxplot(geom = "errorbar",aes(ymax=..ymin..),width=0.1,color="black")+
  scale_fill_manual(values = c("#deac92","#a9bcce"))+ 
  stat_compare_means(comparisons=groups,
                     label = "p.format", size=2,
                     label.y= 1, 
                     method = "t.test")+ 
  theme(axis.text =element_text(size=8,color="black"))+
  ylab("Expression")+xlab(NULL)+
  theme(legend.position = "none") 
Fig.S13

