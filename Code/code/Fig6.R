
###===Figure 1===###

rm (list=ls())
gc()

#====loading data====####

library(survminer)
library(survival)
library(data.table)
library(limma)
library(glmnet)
library(randomForestSRC)
library(CoxBoost)
library(tidyverse)
library(reshape2)
library(corrplot)

####====Fig. 6A and 6B====####
load("D:/TCGA-pancancer-exp+survival.RData") #df
geneset<-read.table("D:/Code/data/HYP.SIG.txt",header=T,sep="\t")
colnames(geneset)<-"gene"
sig <- as.vector(geneset$gene)

#LASSO
x1 <- as.matrix(df[,colnames(df) %in% sig])
x2 <- as.matrix(Surv(df$OS.time,df$OS))

set.seed(1)
model_lasso <- glmnet(x1, x2,family = "binomial",alpha=1)

setwd("D:/Code/data/Results/Fig6/Fig6A and 6B")
plot(model_lasso,xvar="lambda")

fit1 <- cv.glmnet(x1, x2,family = "cox",alpha = 1,nfolds = 10)
plot(fit1)

coefficient <- coef(fit1, s=fit1$lambda.min)
gene1 <- rownames(coefficient)[which(as.numeric(coefficient) != 0)]
print(length(gene1))
write.table(gene1,"lasso_63gene.txt",col.names=F,row.names=F,sep="\t",quote=F)

#RSF
edat <- as.data.frame(df[,colnames(df) %in% c('OS.time','OS',sig)])
set.seed(3)
fit2 <- rfsrc(Surv(OS.time,OS)~.,data = edat,
              ntree = 1000,nodesize = 10,
              splitrule = 'logrank',
              importance = T,
              proximity = T,
              forest = T,
              seed = 3)
fit2
plot(fit2,30) #top 30

data <- as.data.frame(fit2$importance)
#data <- tibble::rownames_to_column(data, "gene")
#colnames(data)[2]<-"coef"
gene2<-rownames(data)[order(data[,1],decreasing=TRUE)[1:30]]
write.table(gene2,"RSF_top30gene.txt",col.names=F,row.names=F,sep="\t",quote=F)

#CoxBoost
set.seed(1)
pen <- optimCoxBoostPenalty(df[,'OS.time'],df[,'OS'],as.matrix(df[,colnames(df) %in% sig]),
                            trace=FALSE,start.penalty=500,parallel = T)
cv.res <- cv.CoxBoost(df[,'OS.time'],df[,'OS'],as.matrix(df[,colnames(df) %in% sig]),
                      maxstepno=500,K=10,type="verweij",penalty=pen$penalty)
fit3 <- CoxBoost(df[,'OS.time'],df[,'OS'],as.matrix(df[,colnames(df) %in% sig]),
                 stepno=cv.res$optimal.step,penalty=pen$penalty)
data2<-as.data.frame(coef(fit3))
gene3<-rownames(data2)[data2[,1]!=0]
write.table(gene3,"CoxBoost_60gene.txt",
            col.names=F,row.names=F,sep="\t",quote=F)
#
jiaoji<-intersect(gene1[,1],intersect(gene2[,1],gene3[,1]))
write.table(jiaoji,'29signature-lasso_seed1+RSF-top30_seed3+CoxBoost_seed1.txt',
            col.names=F,row.names=F,sep='\t',quote=F)

#
load("D:/TCGA-pancancer-exp+survival.RData") #df
set.seed(123)
trainIndex <- createDataPartition(df$OS, p = .8,  # 80% training set; 20% validation set
                                  list = FALSE, 
                                  times = 1)
training <- df[trainIndex,] 
validation <- df[-trainIndex,]
#save(training, file='training.RData')
#save(validation, file='validation.RData')

Train_exp <- training[,colnames(training) %in% c('OS.time','OS', jiaoji)]
Inter_test_exp  <- validation[,colnames(validation) %in% c('OS.time','OS',jiaoji)]

#model
model <- coxph(Surv(OS.time, OS) ~., data = Train_exp)
model2 <- step(model,direction = 'both')
multiCoxSum <- summary(model2)

coef=as.data.frame(multiCoxSum$coefficients[,'coef'])
colnames(coef)<-'coef'
coef <- tibble::rownames_to_column(coef, "gene")
write.table(coef,'17mutilCox_coef.txt',col.names=T,row.names=F,sep='\t',quote=F)

#输出模型参数
out_multi <- data.frame()
out_multi <- cbind(
  coef=multiCoxSum$coefficients[,"coef"],
  HR=multiCoxSum$conf.int[,"exp(coef)"],
  HR.95L=multiCoxSum$conf.int[,"lower .95"],
  HR.95H=multiCoxSum$conf.int[,"upper .95"],
  pvalue=multiCoxSum$coefficients[,"Pr(>|z|)"])
out_multi <- as.data.frame(cbind(id=row.names(out_multi),out_multi))
#write.csv(out_multi, '17mutilCox_result.csv')

#calculated score
#Training
Train <- training[,colnames(training) %in% c('OS.time','OS', coef$gene)]
Inter_test  <- validation[,colnames(validation) %in% c('OS.time','OS',coef$gene)]

texp<-t(Train[,-c(1,2)]) 
score<-matrix(0,1,ncol(texp))
colnames(score)<-colnames(texp)
rownames(score)<-"cox_score"
for(j in 1:ncol(texp)){
  bb= texp[1,j]*coef[rownames(texp)[1]==coef$gene,2]
  for(i in 2:nrow(texp)){
    aa= texp[i,j]*coef[rownames(texp)[i]==coef$gene,2]
    bb= bb+aa
  }
  score[1,j]<-bb
}
training_score<-as.data.frame(t(score))
training_score <- tibble::rownames_to_column(training_score, "sample")
#write.table(training_score,"training-multiCox_score.txt",col.names=T,row.names=F,sep="\t",quote=F)

#validation
texp<-t(Inter_test[,-c(1,2)])
score<-matrix(0,1,ncol(texp))
colnames(score)<-colnames(texp)
rownames(score)<-"cox_score"

for(j in 1:ncol(texp)){
  bb= texp[1,j]*coef[rownames(texp)[1]==coef$gene,2]
  for(i in 2:nrow(texp)){
    aa= texp[i,j]*coef[rownames(texp)[i]==coef$gene,2]
    bb= bb+aa
  }
  score[1,j]<-bb
}
Inter_test_score<-as.data.frame(t(score))
Inter_test_score <- tibble::rownames_to_column(Inter_test_score, "sample")
#write.table(Inter_test_score,"validation-multiCox_score.txt",col.names=T,row.names=F,sep="\t",quote=F)

#group
training_score$group <- as.numeric(training_score$cox_score >median(training_score$cox_score))
training_score$group[training_score$group==1]<-"high"
training_score$group[training_score$group==0]<-"low"
write.table(training_score,"training-multiCox_score-group.txt",
            col.names=T,row.names=F,sep="\t",quote=F)

Inter_test_score$group <- as.numeric(Inter_test_score$cox_score >median(Inter_test_score$cox_score))
Inter_test_score$group[Inter_test_score$group==1]<-"high"
Inter_test_score$group[Inter_test_score$group==0]<-"low"
write.table(Inter_test_score,"validation-multiCox_score-group.txt",
            col.names=T,row.names=F,sep="\t",quote=F)
#画图数据
#training
info_train<-training[,colnames(training) %in% c('OS.time','OS')]
info_train <- tibble::rownames_to_column(info_train, "sample")
dat_train<-merge(training_score,info_train,by="sample")

fit1<-survfit(Surv(OS.time,OS)~group,data=dat_train)
ggsurvplot(fit1,pval = TRUE)

#validation
info_inter_test<-validation[,colnames(validation) %in% c('OS.time','OS')]
info_inter_test <- tibble::rownames_to_column(info_inter_test, "sample")
dat_inter_test<-merge(Inter_test_score,info_inter_test,by="sample")

fit2<-survfit(Surv(OS.time,OS)~group,data=dat_inter_test)
ggsurvplot(fit2,pval = TRUE)

#画图
Fig.6A <- ggsurvplot(fit1,
                     pval = TRUE, 
                     risk.table = TRUE, 
                     legend.title = "Risk group",
                     legend.labs = c("High score", "Low score"),
                     ggtheme = theme_bw(), 
                     palette = c("#FF8A65","#7FB3D5"))
Fig.6A

Fig.6B <- ggsurvplot(fit2,
           pval = TRUE, 
           risk.table = TRUE, 
           legend.title = "Risk group",
           legend.labs = c("High score", "Low score"),
           ggtheme = theme_bw(), #
           palette = c("#FF8A65","#7FB3D5"))
Fig.6B


####====Fig. 6C====####
load('D:/TCGA-pancancer-exp+stage.RData') #df
setwd("D:/Code/data/Results/Fig6/Fig6A and 6B")
xishu<-read.table("17mutilCox_coef.txt",header=T,sep="\t")

data <- df[,colnames(df) %in% c('cancer_type','stage', xishu$gene)]
#calculate score
texp<-t(data[,-c(1,2)])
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

info<-data[,c(1,2)]
info <- tibble::rownames_to_column(info, "sample")
exper<-merge(info,score,by="sample")
setwd("D:/Code/data/Results/Fig6/Fig6C")
write.table(exper,"画图数据.txt",col.names=T,row.names=F,sep="\t",quote=F)

#画图
Fig.6C <- ggplot(exper, aes(x=stage, y=cox_score)) + 
  geom_boxplot()+
  stat_compare_means()+
  stat_compare_means(method = "kruskal.test") 
Fig.6C


####====Fig. 6D====####
geneset<-read.table("D:/Code/data/Results/Fig6/Fig6D/9pathway_geneset.txt",
                    header=T,sep="\t",check.names=F)
dir = 'D:/GDC-TCGA_expression'
file_list = list.files(path =dir, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)  #获得文件列表   
setwd("D:/Code/data/Results/Fig6/Fig6D/pathway-GSVA_score")
for(f in 1:length(file_list)){
  
  exp<-read.table(file_list[f],header=T,row.names=1,sep=",")
  t = as.matrix(exp) 
  gs = as.list(geneset)   
  gs = lapply(gs, function(x) x[!is.na(x)]) 
  score = gsva(t, gs, method = "gsva", kcdf="Gaussian")
  
  cname1<-strsplit(file_list[f],split="/")[[1]][5]
  write.csv(score,cname1)
}

#correlation
dir1 = 'D:/Code/data/Results/Fig6/Fig6D/33TCGA-risk_score'
file_list1 = list.files(path =dir1, pattern = "*.txt$",recursive = TRUE,full.names = TRUE)   
dir2 = 'D:/Code/data/Results/Fig6/Fig6D/pathway-GSVA_score'
file_list2 = list.files(path =dir2, pattern = "*.csv$",recursive = TRUE,full.names = TRUE)   

setwd("D:/Code/data/Results/Fig6/Fig6D/pathway-risk_score_correlation")
for(f in 1:33){
  riskscore<-read.table(file_list1[f],header=T,row.names=1,sep="\t")
  gsvascore<-read.table(file_list2[f],header=T,row.names=1,sep=",")
  colnames(gsvascore)<-gsub("\\.", "-", colnames(gsvascore))
  
  print(all(rownames(riskscore)== colnames(gsvascore)))
  
  xiangguan <- matrix(c("pathway","spearman","p-value"),1,3)
  for(i in 1:nrow(gsvascore)){
    cor<-cor.test(as.numeric(gsvascore[i,]), as.numeric(riskscore[,1]),method = "spearman")
    xg=c(rownames(gsvascore)[i],cor$estimate,cor$p.value)
    xiangguan<-rbind(xiangguan,xg)
  }
  colnames(xiangguan)<-xiangguan[1,]
  xiangguan<-as.data.frame(xiangguan[-1,])
  xiangguan$fdr<-p.adjust(xiangguan$`p-value`,method = 'BH')
  
  cname1<-strsplit(file_list1[f],split="/")[[1]][7]
  write.table(xiangguan,cname1,col.names=T,row.names=F,sep="\t",quote=F)
}

#画图
setwd('D:/Code/data/Results/Fig6/Fig6D')
dat<-read.table('pancancer_correlation.txt',header=T,sep='\t')
dat_wide <- reshape2::dcast(dat,pathway~dat_new$cancer,value.var = 'spearman')
dat_wide <- column_to_rownames(dat_wide, "pathway")
#
Fig.6D <- corrplot(corr = as.matrix(dat_wide), 
                   method = "pie",
                   col = color,
                   tl.cex = 0.6,tl.col = 'black',tl.srt = 45)
Fig.6D


####====Fig. 6E====####
setwd('D:/Code/data/Results/Fig6/Fig6D')
dat<-read.table('pancancer-Risk_score+survival.txt',header=T,sep='\t',check.names = F)
table(dat$`cancer type abbreviation`)
name<-unique(dat$`cancer type abbreviation`)

#单因素cox
result1<-matrix(c("cancer","HR","Low.95.CI","High.95.CI","pvalue"),1,5)
for(i in 1:length(name)){
  exp <- dat[dat$`cancer type abbreviation`==name[i],c(1:5)] #OS/DSS/DFI/PFI
  exp <- na.omit(exp) 
  
  if(nrow(exp)>=3 & sum(exp$OS==1)>=10){
    res.cox<-coxph(Surv(OS.time,OS)~ cox_score, data =exp ) #OS/DSS/DFI/PFI
    
    resum <- summary(res.cox)
    pvalue <- resum$coefficients[,5]
    hr <- resum$coefficients[,2]
    #CI <-as.vector(exp(confint(res.cox))) #置信区间
    
    x=c(name[i],hr,resum$conf.int[,3],resum$conf.int[,4],pvalue)
    result1<-rbind(result1,x)
  }else{
    x=c(name[i],NA,NA,NA,NA)
    result1<-rbind(result1,x)
  }
}
colnames(result1)<-result1[1,]
result1<-result1[-1,]
write.table(result1,'OS-单因素cox.txt',
            col.names=T,row.names=F,sep='\t',quote=F)

#log-rank test
result2<-matrix(c("cancer","HR","Low.95.CI","High.95.CI","pvalue"),1,5)
for( i in 1:length(name)){
  exp <- dat[dat$`cancer type abbreviation`==name[i],c(1:5)]
  exp <- na.omit(exp) 
  
  if(nrow(exp)>=3 & sum(exp$OS==1)>=10){
    exp$group<-ifelse(exp$cox_score>median(exp$cox_score),'high','low')
    
    surv_diff <- survdiff(Surv(OS.time,OS) ~ group, data = exp)
    p.val = 1 - pchisq(surv_diff$chisq, length(surv_diff$n) - 1)
    HR = (surv_diff$obs[2]/surv_diff$exp[2])/(surv_diff$obs[1]/surv_diff$exp[1])
    up95 = exp(log(HR) + qnorm(0.975)*sqrt(1/surv_diff$exp[2]+1/surv_diff$exp[1]))
    low95 = exp(log(HR) - qnorm(0.975)*sqrt(1/surv_diff$exp[2]+1/surv_diff$exp[1])) 
    
    y=c(name[i],HR,low95,up95,p.val)
    result2<-rbind(result2,y)
  }else{
    y=c(name[i],NA,NA,NA,NA)
    result2<-rbind(result2,y)
  }
}
colnames(result2)<-result2[1,]
result2<-result2[-1,]
write.table(result2,'OS-log_rank.txt',
            col.names=T,row.names=F,sep='\t',quote=F)

#整理数据
DFI1<-read.table('DFI-单因素cox.txt',header=T,sep='\t')
DFI2<-read.table('DFI-log_rank.txt',header=T,sep='\t')

DSS1<-read.table('DSS-单因素cox.txt',header=T,sep='\t')
DSS2<-read.table('DSS-log_rank.txt',header=T,sep='\t')

OS1<-read.table('OS-单因素cox.txt',header=T,sep='\t')
OS2<-read.table('OS-log_rank.txt',header=T,sep='\t')

PFI1<-read.table('PFI-单因素cox.txt',header=T,sep='\t')
PFI2<-read.table('PFI-log_rank.txt',header=T,sep='\t')

exper1<-merge(DFI1[,c(1,2,5)],DFI2[,c(1,2,5)],by='cancer')
colnames(exper1)<-c('cancer','DFI-HR-cox','DFI-pvalue-cox',
                    'DFI-HR-log_rank','DFI-pvalue-log_rank')
exper2<-merge(DSS1[,c(1,2,5)],DSS2[,c(1,2,5)],by='cancer')
colnames(exper2)<-c('cancer','DSS-HR-cox','DSS-pvalue-cox',
                    'DSS-HR-log_rank','DSS-pvalue-log_rank')
exper3<-merge(OS1[,c(1,2,5)],OS2[,c(1,2,5)],by='cancer')
colnames(exper3)<-c('cancer','OS-HR-cox','OS-pvalue-cox',
                    'OS-HR-log_rank','OS-pvalue-log_rank')
exper4<-merge(PFI1[,c(1,2,5)],PFI2[,c(1,2,5)],by='cancer')
colnames(exper4)<-c('cancer','PFI-HR-cox','PFI-pvalue-cox',
                    'PFI-HR-log_rank','PFI-pvalue-log_rank')

#画图
exp<-read.table('画图数据.csv',header=T,row.names=1,sep=',')
newdat<-exp[!rownames(exp)%in%c('TGCT','THYM','DLBC','KICH','PCPG','LAML'),]
#删掉OS=1的样本数小于10的癌症类型,且LAML只有OS有数据

group<-c('SARC','SKCM','HNSC','UVM',
         'THCA','ACC',
         'UCEC','OV','UCS','CESC',
         'PRAD','KIRC','KIRP','BLCA', 
         'BRCA',
         'STAD','READ','ESCA','CHOL','COAD',
         'PAAD','LIHC',
         'MESO','LUSC','LUAD', 
         'GBM','LGG')
rownames(newdat)<-factor(rownames(newdat),levels =group)
newdat2 <- newdat[match(group, rownames(newdat)), ]   

col = structure(c('#FFA000','#F5F5F5','#C5CAE9','#CFD8DC'), 
                names = c('Risky','Nonsense','Protective','N/A'))
column_ha = HeatmapAnnotation(SurvivalType = colnames(newdat2),
                              Method = c('cox','log-rank','cox','log-rank',
                                         'cox','log-rank','cox','log-rank'),
                              col = list(SurvivalType = c("DFI_cox" = "#1E8449", 
                                                          "DFI_log_rank" = "#1E8449", 
                                                          "DSS_cox" = "#F7DC6F",
                                                          "DSS_log_rank" = "#F7DC6F",
                                                          "OS_cox" = "#922B21",
                                                          "OS_log_rank" = "#922B21",
                                                          "PFI_cox" = "#BCCFD3",
                                                          "PFI_log_rank" = "#BCCFD3"),
                                         Method = c("cox" = "#C5D5DD", 
                                                    "log-rank" = "#F5CBA7")))
row_ha = rowAnnotation(cohort = rownames(newdat2),
                       col = list(cohort = c("SARC" = "#FFECB3", 
                                             "SKCM" = "#FFECB3", 
                                             "HNSC" = "#FFECB3",
                                             "UVM" = "#FFECB3",
                                             "THCA" = "#BCAAA4", 
                                             "ACC" = "#BCAAA4", 
                                             "UCEC" = "#9FA8DA",
                                             "OV" = "#9FA8DA", 
                                             "UCS" = "#9FA8DA", 
                                             "CESC" = "#9FA8DA",
                                             "PRAD" = "#FFAB91", 
                                             "KIRC" = "#FFAB91", 
                                             "KIRP" = "#FFAB91",
                                             "BLCA" = "#FFAB91", 
                                             "BRCA" = "#CE93D8", 
                                             "STAD" = "#A2D9CE",
                                             "READ" = "#A2D9CE",
                                             "ESCA" = "#A2D9CE", 
                                             "CHOL" = "#A2D9CE",
                                             "COAD" = "#A2D9CE",
                                             "PAAD" = "#A9CCE3",
                                             "LIHC" = "#A9CCE3", 
                                             "MESO" = "#EDBB99",
                                             "LUSC" = "#EDBB99",
                                             "LUAD" = "#EDBB99",
                                             "GBM" = "#EF9A9A",
                                             "LGG" = "#EF9A9A")))
Fig.6E <- Heatmap(as.matrix(newdat2),col = col,
                  column_title = NULL,
                  row_title = NULL,
                  cluster_rows = F,
                  cluster_columns = F,
                  show_row_names = T, 
                  show_column_names = F,
                  width = ncol(newdat)*unit(4, "mm"), 
                  height = nrow(newdat)*unit(4, "mm"),
                  rect_gp = gpar(col = "#FFFFFF", lwd = 2), 
                  na_col = '#E5E7E9',
                  column_names_side = c('top'),
                  row_names_side = c('left'),
                  column_split = c(rep('a',2),rep('b',2),rep('c',2),rep('d',2)),
                  row_split = c(rep('a',4),rep('b',2),rep('c',4),rep('d',4),rep('e',1),
                                rep('f',5),rep('g',2),rep('h',3),rep('i',2)),
                  top_annotation = column_ha,
                  right_annotation = row_ha,
                  border = F)
Fig.6E
#
df<-read.table('OS-单因素cox.txt',header=T,sep='\t')
data<-df[!df$cancer %in% c('TGCT','THYM','DLBC','KICH','PCPG','LAML'),]
group<-c('SARC','SKCM','HNSC','UVM',
         'THCA','ACC',
         'UCEC','OV','UCS','CESC',
         'PRAD','KIRC','KIRP','BLCA', 
         'BRCA',
         'STAD','READ','ESCA','CHOL','COAD',
         'PAAD','LIHC',
         'MESO','LUSC','LUAD', 
         'GBM','LGG')
data$cancer<-factor(data$cancer,levels =rev(group))

data$type<-NA
data[which(data$pvalue<0.05),6]<-'sig'
data[which(data$pvalue>0.05),6]<-'non'
data$type2<-NA
data[which(data$pvalue<0.05 & data$HR >=1),7]<-'Risky factor(p<0.05)'
data[which(data$pvalue>0.05 & data$HR >=1),7]<-'Risky factor(p>=0.05)'
data[which(data$pvalue>0.05 & data$HR <1),7]<-'Protective factor(p>=0.05)'
data$logHR<-log2(data$HR)

Fig.6E <- ggplot(data,aes(x=logHR,y=cancer,color=type2))+ 
  geom_errorbarh(aes(xmax=log2(High.95.CI),xmin=log2(Low.95.CI),
                     color=type2),
                 height=0.2, 
                 linewidth=0.6)+
  geom_point(aes(x=logHR,y=cancer),size=1.5,shape=19)+
  geom_vline(xintercept=0,linetype="dashed",linewidth=0.7)+ 
  scale_x_continuous(limits = c(-2,8))+
  scale_colour_manual(values = c("#A9CCE3", "#DC7633", "#F5CBA7"))+ 
  ylab("")+xlab("log2(HR)")+
  labs(color="pvalue")+
  theme_bw() +
  theme(axis.text = element_text(size = 7,color='black'))+
  theme(axis.title =element_text(size=8))
Fig.6E

