
###===Figure S6===###

rm (list=ls())
gc()

#====loading data====####

library(data.table)
library(dplyr)
library(reshape2)

####====Fig. S6A====####
setwd("D:/Code/data/Results/FigS6")
load("TMB.RData") 
load("gsvaSig.RData")
load("medianTMB.RData")
info <- data.table::fread('D:/Code/data/Results/Fig4/Survival_SupplementalTable_S1_20171025_xena_sp')

p<-matrix(c("CancerType","mHyp.Sig"),1,2)
for(i in 1:nrow(medianTMB)){
  sample<-info[which(info$cancer==medianTMB[i,1]),]
  sample<-sample$sample
  df<-as.data.frame(t(gsvaSig[,colnames(gsvaSig) %in% sample,drop=F]))
  medianvalue<-median(df$MC.Hyp.Sig)
  g<-c(medianTMB[i,1],medianvalue)
  p<-rbind(p,g)
}
colnames(p)<-p[1,]
p<-p[-1,]
p<-merge(medianTMB,p,by="CancerType")
p<-p[,-3]

score<-as.data.frame(t(gsvaSig))
score <- tibble::rownames_to_column(score, "sample") 
q<-merge(TMB,score,by="sample")
q<-q[,-2]
colnames(q)[5]<-"Hyp.Sig"

TMB_new <- as.data.frame(t(q))
colnames(TMB_new) <- TMB_new['sample',]
TMB_new <- TMB_new[c(5,3,4),]
rownames <- rownames(TMB_new)

TMB_new <- apply(TMB_new,2,as.numeric)
TMB_new <- as.data.frame(TMB_new)
rownames(TMB_new) <- rownames

cancer <- data.frame(sample=colnames(TMB_new))
cancer <- left_join(cancer,info[,c(1,3)],by='sample')
CA <- unique(cancer$`cancer type abbreviation`)
CA <- CA[!is.na(CA)]

TMB_new['cancer',] <- cancer$`cancer type abbreviation`

#
for(i in CA){
  TMB_new['group_Hyp.Sig',TMB_new['cancer',]==i]  = ifelse(as.numeric(TMB_new[1,TMB_new['cancer',]==i]) > p[p[,'CancerType'] ==i, 4], 'High Hyp.Sig', 'Low Hyp.Sig')
  TMB_new['group_TMB',TMB_new['cancer',]==i]  = ifelse(as.numeric(TMB_new[2,TMB_new['cancer',]==i]) > p[p[,'CancerType'] ==i, 2], 'High TMB', 'Low TMB')
}

for(i in colnames(TMB_new)){
  if (TMB_new['group_Hyp.Sig',i] == 'High Hyp.Sig' & TMB_new['group_TMB',i] == 'High TMB' ){
    TMB_new['group',i] = 'HSHT' #高gsva高tmb
  } else if (TMB_new['group_Hyp.Sig',i] == 'High Hyp.Sig' & TMB_new['group_TMB',i] == 'Low TMB'){
    TMB_new['group',i] = 'HSLT' #高gsva低tmb
  } else if (TMB_new['group_Hyp.Sig',i] == 'Low Hyp.Sig' & TMB_new['group_TMB',i] == 'High TMB'){
    TMB_new['group',i] = 'LSHT' #低gsva高tmb
  } else if (TMB_new['group_Hyp.Sig',i] == 'Low Hyp.Sig' & TMB_new['group_TMB',i] == 'Low TMB'){
    TMB_new['group',i] = 'LSLT' #低gsva低tmb
  }
}
setwd("D:/Code/data/Results/FigS6")
write.csv(TMB_new,"group.csv")

#MCPcounter
load("MCPcounter.RData")
id <- intersect(colnames(MCPcounter),colnames(TMB_new))
mcp <- as.data.frame(MCPcounter[,id])
mcp$cells <- rownames(MCPcounter[,id])
mcp <- reshape2::melt(mcp,value.name='MCPcounter scores',id='cells',variable.name='id')

group <- TMB_new[c('group','cancer'),]
group <- as.data.frame(t(group))
group$id <- rownames(group)

mcp <- left_join(mcp,group,by='id')
mcp$group2 <- ifelse(grepl('LS',mcp$group),'LS','HS')
mcp$group3 <- ifelse(grepl('LT',mcp$group),'LT','HT')
write.table(mcp,"MCP_score-group.txt",col.names=T,row.names=F,sep="\t",quote=F)

#画图
setwd("D:/Code/data/Results/FigS6")
df<-read.table("MCP_score-group.txt",header=T,sep="\t",check.names = F)
#high/low-HYP.SIG
Fig.S5A <- ggplot(data = df, aes(x =cells , y= `MCPcounter scores`, fill = group2))+
  geom_boxplot(size=0.5,outlier.size = 0.6)+
  theme_classic()+
  scale_fill_manual(values=c("#FFA000","#FDEBD0"))+ 
  theme(axis.line.x = element_line(size = 0.75))+ 
  theme(axis.line.y = element_line(size = 0.75))+
  theme(axis.text = element_text(size=8,color = "black"))+
  stat_compare_means(aes(group = group2),method = "wilcox.test",label = "p.signif")+
  labs(title = "Low HYP.SIG vs High HYP.SIG")+
  coord_flip()
#high/low-TMB
Fig.S6A <- ggplot(data = df, aes(x =cells , y= `MCPcounter scores`, fill = group3))+
  geom_boxplot(size=0.5,outlier.size = 0.6)+
  theme_classic()+
  scale_fill_manual(values=c("#FFA000","#FDEBD0"))+ 
  theme(axis.line.x = element_line(size = 0.75))+ 
  theme(axis.line.y = element_line(size = 0.75))+
  theme(axis.text = element_text(size=8,color = "black"))+
  stat_compare_means(aes(group = group3),method = "wilcox.test",label = "p.signif")+
  labs(title = "Low TMB vs High TMB")+
  coord_flip()
Fig.S6A


####====Fig. S6B====####
setwd("D:/Code/data/Results/FigS6")
df<-read.table("MCP_score-group.txt",header=T,sep="\t",check.names = F)

ls_p <- list()
ls_compare1 <- list(c('HSHT','HSLT'),c('HSHT','LSHT'),c('HSHT','LSLT'),c('HSLT','LSHT'),c('HSLT','LSLT'),c('LSHT','LSLT'))
for(i in unique(df$cells)[1:7]){
  ls_p[[i]] <- ggplot(data = df[df$cells==i,], aes(x = group, y= `MCPcounter scores`, fill = group), title = i)+
    geom_boxplot(outlier.size = 0.6)+
    theme_classic()+
    scale_fill_manual(values=c("#2E9FDF","#D4E6F1","#FFA000","#FDEBD0"))+
    theme(axis.line.x = element_line(size = 0.8))+
    theme(axis.line.y = element_line(size = 0.8))+
    theme(axis.text = element_text(size=8,color = "black"))+
    stat_compare_means(comparison=ls_compare1,method = "wilcox.test",label = "p.signif")+
    labs(title = i)
}
Fig.S6B <- ggarrange(plotlist = ls_p[1:7],nrow = 2,ncol = 4,
                     common.legend = T)
print(Fig.S6B)

