
###===Figure 2===###

rm (list=ls())
gc()

#====loading data====####

library(pROC)
library(GSVA)
library(RColorBrewer)
library(tidyr)
library(reshape2)
library(pheatmap)
library(fmsb)
library(ggplot2)
library(ggrepel)
library(ggpubr)

####====Fig. 2A====####
m_df1<-read.table("D:/Code/data/Results/Fig2/Fig2A/GEO-expression_HYP.SIG_score1.csv",header=T,row.names=1,sep=",")
m_df2<-read.table("D:/Code/data/Results/Fig2/Fig2A/GEO-expression_HYP.SIG_score2.csv",header=T,row.names=1,sep=",")
m_df3<-read.table("D:/Code/data/Results/Fig2/Fig2A/GEO-expression_HYP.SIG_score3.csv",header=T,row.names=1,sep=",")

groups<-list(c("Normoxia","Hypoxia"))
Fig2A_1<-ggplot(m_df1, aes(x=labels, y=GSVA_score,fill =labels ))+ 
  geom_boxplot(size=0.4,width=0.4,
               linetype="dashed")+
  stat_boxplot(aes(ymin = after_stat(lower), ymax = after_stat(upper)),
               outlier.fill="white",outlier.color="white",
               width=0.4,size=0.4)+  
  geom_jitter(aes(shape=group),size=0.9, color="#424949",position = position_jitter(0.2))+
  scale_shape_manual(values = c(15,16,17,18,3,4,6,7,8,9))+ #0,1,2,5
  geom_line(aes(group=group), linetype="dashed", color="#424949",linewidth=0.3)+
  stat_boxplot(geom = "errorbar",aes(ymin=..ymax..),width=0.15,color="black")+
  stat_boxplot(geom = "errorbar",aes(ymax=..ymin..),width=0.15,color="black")+
  scale_fill_manual(values = c("#FFAB91","#A9CCE3"))+ 
  scale_x_discrete(limits = c("Normoxia", "Hypoxia"))+  
  stat_compare_means(comparisons=groups,
                     label = "p.format", size=2,
                     label.y= 0.4, 
                     method = "t.test")+ 
  ylim(-0.5, 0.5)+
  theme_bw()+ 
  theme(panel.border = element_blank())+  
  theme(panel.grid.major=element_blank(), 
        panel.grid.minor=element_blank())+
  theme(axis.line = element_line(colour = "black"))+ 
  theme(axis.text =element_text(size=7,color="black"))+
  ylab("Hypoxia score")+xlab(NULL)+  
  theme(legend.position = "none")+
  facet_wrap(~sample,nrow = 2,ncol=8,scales = "free")+
  theme(strip.text = element_text(size = 7, color = "black"),
        strip.background = element_rect(fill = "#E5E7E9",colour = "white"))
print(Fig2A_1)
dev.off()

#
groups<-list(c("Normoxia","Hypoxia"))
Fig2A_2 <- ggplot(m_df2, aes(x=labels, y=GSVA_score,fill =labels )) + 
  geom_boxplot(size=0.4,width=0.4,
               linetype="dashed")+
  stat_boxplot(aes(ymin = after_stat(lower), ymax = after_stat(upper)),
               outlier.fill="white",outlier.color="white",
               width=0.4,size=0.4)+ 
  stat_boxplot(geom = "errorbar",aes(ymin=..ymax..),width=0.15,color="black")+
  stat_boxplot(geom = "errorbar",aes(ymax=..ymin..),width=0.15,color="black")+
  scale_fill_manual(values = c("#FFAB91","#A9CCE3"))+ 
  scale_x_discrete(limits = c("Normoxia", "Hypoxia"))+ 
  stat_compare_means(comparisons=groups,
                     label = "p.format", size=2,
                     label.y= 0.4, 
                     method = "t.test")+ 
  ylim(-0.5, 0.5)+
  theme_bw()+ 
  theme(panel.border = element_blank())+  
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank())+
  theme(axis.line = element_line(colour = "black"))+
  theme(axis.text =element_text(size=7,color="black"))+
  ylab("Hypoxia score")+xlab(NULL)+  
  theme(legend.position = "none")+
  facet_wrap(~sample,nrow = 2,ncol=8,scales = "free")+
  theme(strip.text = element_text(size = 7, color = "black"),
        strip.background = element_rect(fill = "#E5E7E9",colour = "white"))
print(Fig2A_2)
dev.off()


#GSE18494
m_df3_1<-as.data.frame(m_df3[1:36,])
groups1 <- list(c("control","4h"),c("control","8h"),c("control","12h")) 
Fig2A_3_1 <- ggplot(m_df3_1, aes(x=labels, y=GSVA_score,fill =labels )) + 
  geom_boxplot(size=0.4,width=0.4,
               linetype="dashed")+
  stat_boxplot(aes(ymin = after_stat(lower), ymax = after_stat(upper)),
               outlier.fill="white",outlier.color="white",
               width=0.4,size=0.4)+ 
  stat_boxplot(geom = "errorbar",aes(ymin=..ymax..),width=0.15,color="black")+
  stat_boxplot(geom = "errorbar",aes(ymax=..ymin..),width=0.15,color="black")+
  scale_fill_manual(values = c("#FFAB91","#FBE9E7","#FFCCBC","#A9CCE3"))+
  scale_x_discrete(limits = c("control", "4h","8h","12h"))+ 
  stat_compare_means(comparisons=groups1,
                     label = "p.format", size=2,
                     label.y= c(0.27,0.35,0.45), 
                     method = "t.test",ref.group = "control")+ 
  ylim(-0.5, 0.5)+
  theme_bw()+ 
  theme(panel.border = element_blank())+  
  theme(panel.grid.major=element_blank(),  
        panel.grid.minor=element_blank())+
  theme(axis.line = element_line(colour = "black"))+  
  theme(axis.text =element_text(size=7,color="black"))+
  ylab("Hypoxia score")+xlab(NULL)+ 
  theme(legend.position = "none")+
  facet_wrap(~sample,nrow = 2,ncol=8,scales = "free")+
  theme(strip.text = element_text(size = 7, color = "black"),
        strip.background = element_rect(fill = "#E5E7E9",colour = "white"))
print(Fig2A_3_1)
dev.off()

#GSE70805
m_df3_2<-as.data.frame(m_df3[37:45,])
groups2 <- list(c("control","8h"),c("control","24h")) 
Fig2A_3_2 <- ggplot(m_df3_2, aes(x=labels, y=GSVA_score,fill =labels )) +
  geom_boxplot(size=0.4,width=0.4,
               linetype="dashed")+
  stat_boxplot(aes(ymin = after_stat(lower), ymax = after_stat(upper)),
               outlier.fill="white",outlier.color="white",
               width=0.4,size=0.4)+ 
  stat_boxplot(geom = "errorbar",aes(ymin=..ymax..),width=0.15,color="black")+
  stat_boxplot(geom = "errorbar",aes(ymax=..ymin..),width=0.15,color="black")+
  scale_fill_manual(values = c("#FFAB91","#FFCCBC","#A9CCE3"))+
  scale_x_discrete(limits = c("control","8h","24h"))+ 
  stat_compare_means(comparisons=groups2,
                     label = "p.format", size=2,
                     label.y= c(0.25,0.4), 
                     method = "t.test",ref.group = "control")+
  ylim(-0.5, 0.5)+
  theme_bw()+ 
  theme(panel.border = element_blank())+  
  theme(panel.grid.major=element_blank(),  
        panel.grid.minor=element_blank())+
  theme(axis.line = element_line(colour = "black"))+ 
  theme(axis.text =element_text(size=7,color="black"))+
  ylab("Hypoxia score")+xlab(NULL)+  
  theme(legend.position = "none")+
  facet_wrap(~sample,nrow = 2,ncol=8,scales = "free")+
  theme(strip.text = element_text(size = 7, color = "black"),
        strip.background = element_rect(fill = "#E5E7E9",colour = "white"))
print(Fig2A_3_2)
dev.off()

#Fig.2A
print(Fig2A_1+Fig2A_2+Fig2A_3_1+Fig2A_3_2+facet_wrap(~sample,nrow = 2,ncol=8,scales = "free_x")+
        theme(strip.text = element_text(size = 7, color = "black"),
              strip.background = element_rect(fill = "#E5E7E9",colour = "white")))


####====Fig. 2B====####
c6<-read.table("D:/Code/data/Results/Fig2/Fig2B/c6.all.v2023.1.Hs.symbols.csv",header=T,sep=",")
c6[c6==""] <- NA

dir = "D:/GDC-TCGA_expression" 
file_list = list.files(path =dir, pattern = "*.csv$",recursive = TRUE,full.names = TRUE) 
#GSVA
setwd('D:/Code/data/Results/Fig2/c6_gsva_score')
for(f in 1:length(file_list)){
  exp<-read.table(file_list[f],header=T,row.names=1,sep=",")
  del<- which(apply(exp==0, 1, sum) > 0.3*ncol(exp))  
  qexp<- exp[-del,]
  t = as.matrix(qexp)  
  gs = as.list(c6)    
  gs = lapply(gs, function(x) x[!is.na(x)]) 
  score = gsva(t, gs, method = "gsva", kcdf="Gaussian")
  
  cname1<-strsplit(file_list[f],split="/")[[1]][5]
  write.csv(score,cname1)
}

#spearman correlation
dir1 = "D:/33TCGA-HYPSIG_score"
file_list1 = list.files(path =dir1, pattern = "*.csv$",recursive = TRUE,full.names = TRUE) 
dir2 = "D:/Code/data/Results/Fig2/Fig2B/c6_gsva_score"
file_list2 = list.files(path =dir2, pattern = "*.csv$",recursive = TRUE,full.names = TRUE) 

xiangguan<-matrix(c("cancer","c6_pathway","spearman","p-value"),1,4)
for(f in 1:33){
  score<-read.table(file_list1[f],header=T,row.names=1,sep=",")
  c6_score<-read.table(file_list2[f],header=T,row.names=1,sep=",")
  print(all(rownames(score)==colnames(c6_score))) 
  
  cname1<-strsplit(file_list1[f],split="/")[[1]][6]
  cname2<-strsplit(cname1,split="\\.")[[1]][1]
  for(i in 1:nrow(c6_score)){
    cor<-cor.test(as.numeric(score[,1]),as.numeric(c6_score[i,]),method = "spearman",exact=FALSE)
    xg=c(cname2,rownames(c6_score)[i],cor$estimate,cor$p.value)
    xiangguan<-rbind(xiangguan,xg)
  }
}
colnames(xiangguan)<-xiangguan[1,]
xiangguan<-as.data.frame(xiangguan[-1,])
xiangguan$fdr<-p.adjust(xiangguan$`p-value`,method = "BH")
write.table(xiangguan,"pancancer-spearman_cor.txt",
            col.names=T,row.names=F,sep="\t",quote=F)

dat_wide<-dcast(xiangguan,c6_pathway~cancer,value.var = "spearman")
rownames(dat_wide)<-dat_wide[,1]
dat_wide<-dat_wide[,-1]
write.csv(dat_wide,"D:/Code/data/Results/Fig2/Fig2B/画图数据.csv")

#画图
group_pos<-read.table("pos_pathway.txt",header=F,sep="\t")
group_neg<-read.table("neg_pathway.txt",header=F,sep="\t")
colnames(group_neg)<-"c6_pathway"
colnames(group_pos)<-"c6_pathway"

row_mean = as.data.frame(apply(dat,1,mean))
colnames(row_mean)<-"mean_cor"
group_pos$mean_cor<-NA
for(i in 1:nrow(group_pos)){
  group_pos[i,2]<- row_mean[which(rownames(row_mean)==group_pos[i,1]),1] 
}
group_neg$mean_cor<-NA
for(i in 1:nrow(group_neg)){
  group_neg[i,2]<- row_mean[which(rownames(row_mean)==group_neg[i,1]),1] 
}

#排序
group_neg<-group_neg[order(group_neg$mean_cor),] 
group_pos<-group_pos[order(group_pos$mean_cor,decreasing = T),] 
factor_neg<-as.data.frame(group_neg$c6_pathway)
factor_pos<-as.data.frame(group_pos$c6_pathway)
colnames(factor_neg)<-"c6"
colnames(factor_pos)<-"c6"
group<-rbind(factor_neg,factor_pos)
write.table(group,"D:/Code/data/Results/Fig2/Fig2B/pathway_order.txt",
            col.names=F,row.names=F,sep="\t",quote=F)

#画图
group.vector<-as.vector(unlist(group))
dat_new<- dat_wide[group.vector, ]
dat_new<-as.matrix(dat_new)

col= c("#08519C","#2171B5","#6BAED6", "#C6DBEF","#DEEBF7","#F7FBFF",
       "#FFF7EC", "#FEE8C8", "#FDD49E","#FC8D59", "#D7301F", "#B30000")
Fig.2B <- pheatmap(dat_new,
                  cluster_row = FALSE,cluster_cols = FALSE,
                  border_color = "#E0E0E0", 
                  angle_col=90,
                  cellwidth = 6.5, cellheight = 8, 
                  display_numbers = F, 
                  number_format="%.2f", 
                  number_color = "black",
                  fontsize_number=7, 
                  fontsize=6,
                  color = col)
Fig.2B
dev.off()


####====Fig. 2C====####
setwd("D:/Code/data/Results/Fig2/Fig2C")
dat1<-read.table("sample_score.txt",header=T,row.names=1,sep="\t")
group<-read.table("group.txt",header=T,row.names=1,sep="\t")
type<-read.table("cancer_type.txt",header=T,sep="\t") #
dat2<-group
#
issue<-read.table("cancer-issue.txt",header=T,row.names=1,sep="\t")
dat3<-group
dat3$issue<-NA
for(i in 1:nrow(dat3)){
  dat3[i,2]=issue[which(rownames(issue)==dat3[i,1]),1]         
}
dat3_new<-dat3[,-1,drop=F]
dat3<- tibble::rownames_to_column(dat3, "sample")
col1<-colorRamp2(c(-1,-0.5, 0, 0.5, 1), c("#F1F8E9", "#C5E1A5","#9CCC65","#138D75","#0E6655")) 
col2<-c("#A9CCE3","#5DADE2","#E0F7FA","#80DEEA","#B2EBF2","#F0F4C3",
        "#DCE775","#F9FBE7","#9E9E9E","#BCAAA4","#8D6E63","#E8DAEF",
        "#F5B7B1","#FFEBEE","#FFCDD2","#66BB6A","#A5D6A7","#D7DBDD",
        "#D4E6F1","#DC7633","#FFB74D","#FFF59D","#B39DDB","#EDE7F6",
        "#C39BD3","#D7BDE2","#EBDEF0","#CD6155","#EF5350","#E57373",
        "#5499C7","#EAF2F8","#BBDEFB")
names(col2)<-type$type_2 
split<-factor(group$cancer,levels=type$type_2)

d_issue<-as.data.frame(unique(issue$issue))
colnames(d_issue)<-"issue"
split3<-factor(dat3$issue,levels=d_issue$issue)
col3<-c("#7FB3D5","#3498DB","#B2EBF2","#4DD0E1","#E6EE9C","#D4E157",
        "#F0F4C3","#616161","#A1887F","#D2B4DE","#F1948A","#FCE4EC",
        "#81C784","#BDBDBD","#EDBB99","#FFE0B2","#FFF176","#D1C4E9",
        "#D1C4E9","#F3E5F5","#922B21","#F5B7B1","#2980B9","#7FB3D5",
        "#BB8FCE")
names(col3)<-d_issue$issue
#
location<-read.table("cancer-location.txt",header=T,row.names=1,sep="\t")
dat4<-group
dat4$location<-NA
for(i in 1:nrow(group)){
  dat4[i,2]=location[which(rownames(location)==dat4[i,1]),1]         
}
dat4_new<-dat4[,-1,drop=F]
dat4<- tibble::rownames_to_column(dat4, "sample")

d_location<-as.data.frame(unique(location$location))
colnames(d_location)<-"location"
split4<-factor(dat4$location,levels=d_location$location)
col4<-c("#90CAF9","#CDDC39","#616161","#F48FB1","#616161","#FF7043",
        "#616161","#9575CD","#616161","#F1948A","#2471A3")
names(col4)<-d_location$location

#画图
circos.clear()
circos.par(cell.padding = c(0, 0, 0, 0), 
           gap.after=0 
)
circos.heatmap(dat1, split=split,col = col1,
               track.height = 0.12,
               show.sector.labels = F 
)

circos.heatmap(dat2, split=split,col = col2, 
               bg.border =NA, 
               track.height = 0.17, 
               show.sector.labels = F, 
               track.margin = c(0.015,0.015)
)
circos.heatmap(dat3_new, split=split3,col = col3, 
               bg.border =NA,
               track.height = 0.14,
               show.sector.labels = F, 
               track.margin = c(0,0)
)
circos.heatmap(dat4_new, split=split4,col = col4, 
               bg.border =NA, 
               track.height = 0.025,
               show.sector.labels = T, 
               track.margin = c(0,0.05)
)
dev.off()

#图例
pvalue_legend <- Legend(
  title = 'HYP.SIG',
  col_fun = col_fun, 
  legend_height = unit(3, 'cm'), labels_gp = gpar(fontsize = 8),
  direction = "vertical", 
  title_gp = gpar(fontsize = 9), 
  title_position = 'topleft')
lgd_list_vertical <- packLegend(pvalue_legend)
draw(lgd_list_vertical)


####====Fig. 2D====####
dir = "D:/Code/data/Results/Fig2D/29GTEx-HYPSIG_score" 
file_list = list.files(path =dir, pattern = "*.csv$",recursive = TRUE,full.names = TRUE) 
all_ave_score<-matrix(c("tissue","ave_score"),1,2)
for(f in 1:length(file_list)){
  m_df<-read.table(file_list[f],header=T,row.names=1,sep=",")
  m_df<-as.data.frame(t(m_df))
  ave_score<-mean(m_df$Hyp.Sig)
  cname1<-strsplit(file_list[f],split="/")[[1]][6]
  cname2<-strsplit(cname1,split="\\.")[[1]][1]
  xg<-c(cname2,ave_score)
  all_ave_score<-rbind(all_ave_score,xg)
}
colnames(all_ave_score)<-all_ave_score[1,]
all_ave_score<-all_ave_score[-1,]
write.table(all_ave_score,"画图数据-average_score.txt",
            col.names=T,row.names=F,sep="\t",quote=F)

#画图
all_ave_score$ave_score<-as.numeric(all_ave_score$ave_score) 
data.scale<-(all_ave_score$ave_score-min(all_ave_score$ave_score))/(max(all_ave_score$ave_score)-min(all_ave_score$ave_score))
all_ave_score$ave_score<-data.scale
class(all_ave_score$ave_score)

col= brewer.pal(9, 'YlGnBu')[c(1,2,3,4,5,7)]
Fig.2D <- ggplot(all_ave_score)+
  geom_bar(stat="identity",aes(y=ave_score,x=reorder(tissue, ave_score),fill=ave_score))+
  coord_polar()+
  scale_fill_gradientn(colors = col)+ 
  theme_bw()+
  theme(axis.text.y = element_blank(),
        axis.text.x = element_text(colour = 'black', face = 'bold',size = 9),
        panel.border = element_blank())+
  xlab(label = "")+ylab(label = "")
Fig.2D


####====Fig. 2E====####
setwd("D:/Code/data/Results/Fig2/Fig2D")
dat<-read.table("TCGA-cancer_normal_HYP.SIG_score.csv",header=T,row.names=1,sep=",")

mycomparisons <- list(c("cancer", "normal")) 
Fig.2E <- ggplot(dat,aes(x=cancer,y=score,fill=factor(type)))+ 
  labs(fill = "type")+  
  geom_point(aes(fill=type,colour=type),position = position_jitterdodge(0.2), 
             shape = 21,size=1.5,alpha=0.4) +
  scale_fill_manual(values=c("#FF9800","#616161"))+
  scale_color_manual(values=c("#FF9800","#616161"))+
  theme_bw()+ 
  theme_classic()+ 
  theme(axis.text.x=element_text(size=8,angle = 90))+  
  theme(axis.text.y=element_text(size=8))+ 
  xlab(NULL)+
  ylab("Hypoxia score")+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+ 
  stat_compare_means(aes(group = type),method = "t.test",label = "p.signif", 
                     hide.ns = TRUE,label.y = 0.65) 
Fig.2E

