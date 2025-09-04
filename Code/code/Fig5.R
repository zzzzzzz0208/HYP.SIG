
###===Figure 5===###

rm (list=ls())
gc()

#====loading data====####

library(GSVA)
library(ggplot2)
library(ggpubr)
library(stringr)
library(gridExtra)
library(future)
library(sva)
library(e1071)
library(pROC)
library(ROCit)
library(caret)
library(doParallel)
library(dplyr)
library(reshape2)
library(RColorBrewer)
library(circlize)
library(ComplexHeatmap)
library(ggsci)

####====Fig. 5A====####
#GSE123813
setwd("D:/scRNA/BCC_GSE123813_aPD1")
load('scRNA.Rdata')
load('phenotype.Rdata')
cell <- phenotype[phenotype$cellType == 'Malignant cells' ,'Cell'] 
response <- phenotype[phenotype$cellType == 'Malignant cells' ,'Response']
names(response) <- phenotype[phenotype$cellType == 'Malignant cells' ,'Cell']
scRNA <- scRNA[,colnames(scRNA) %in% cell]
scRNA <- as.data.frame(scRNA)

#HYP.SIG score
geneset<-read.table("D:/Code/data/HYP.SIG.txt",header=T,sep="\t")
colnames(geneset)<-"gene"
gs = as.list(geneset) 
matrix <- as.matrix(scRNA)
data_ES <- GSVA::gsva(matrix,gs,method="gsva",kcdf="Gaussian")
score<-as.data.frame(t(data_ES))
colnames(score)<-"GSVA_score"
resp<-phenotype[phenotype$Cell%in%rownames(score),]
score <- tibble::rownames_to_column(score, "Cell") 
dat<-merge(score,resp,by="Cell")
setwd("D:/Code/data/Results/Fig5/Fig5A")
write.table(dat,"GSE123813-HYPSIG_score+response.txt",
            col.names=T,row.names=F,sep="\t",quote=F)
#画图
Fig.5A <- ggplot(data = dat, aes(x = Response, y = GSVA_score, 
                             fill = Response))+
  geom_boxplot()+
  scale_fill_manual(values=c("#D4E6F1","#FDEBD0"))+
  theme(axis.line.x = element_line(size = 0.8))+
  theme(axis.line.y = element_line(size = 0.8))+
  theme(axis.text = element_text(size=8,color = "black"))+
  stat_compare_means(aes(group = Response),method = "wilcox.test",
                     hide.ns = TRUE,label.y = 0.6,size=3)+
  theme_bw() + 
  theme(panel.grid=element_blank())+ 
  xlab(NULL)+
  ylab(NULL)+
  coord_flip() 
Fig.5A

#PMID29443960
setwd("D:/scRNA/PMID29443960")
load(file = "exp_IMvigor210.Rdata") 
load(file = "cli_IMvigor210.Rdata") 

#HYP.SIG score
geneset<-read.table("D:/Code/data/HYP.SIG.txt",header=T,sep="\t")
colnames(geneset)<-"gene"
qexp = as.matrix(eset) 
gs = as.list(geneset)   
gs = lapply(gs, function(x) x[!is.na(x)]) 
score <- gsva(qexp,gs,method="gsva",kcdf="Poisson")
GSVA_score<-as.data.frame(t(score))
colnames(GSVA_score)<-"GSVA_score"
score <- tibble::rownames_to_column(GSVA_score, "ID") 
dat<-merge(score,pdata,by="ID")
dat<-dat[,1:3]
colnames(dat)<-c("Patien_ID","GSVA_score","response")
setwd("D:/Code/data/Results/Fig5/Fig5A")
write.table(dat,"PMID29443960-HYPSIG_score+response.txt",
            col.names=T,row.names=F,sep="\t",quote=F)
#画图
Fig.5A <- ggplot(data = dat, aes(x = response, y = GSVA_score, 
                             fill = response))+
  geom_boxplot()+
  scale_fill_manual(values=c("#D4E6F1","#FDEBD0"))+
  theme(axis.line.x = element_line(size = 0.8))+
  theme(axis.line.y = element_line(size = 0.8))+
  theme(axis.text = element_text(size=8,color = "black"))+
  stat_compare_means(aes(group = response),method = "wilcox.test",
                     hide.ns = TRUE,label.y = 0.6,size=3)+
  theme_bw() + 
  theme(panel.grid=element_blank())+ 
  xlab(NULL)+
  ylab(NULL)+
  coord_flip() 
Fig.5A


####====Fig. 5C====####
setwd('D:/Code/data/Results/Fig5/Fig5C and 5D')
load('immunotherapy_cohorts(去批次).RData')
grp <- unique(ios$batch);grp

# training and validation set
combat <- ios[!ios$batch %in% grp[c(6,7,8,9)],] 
grp1 <- unique(combat$batch);grp1

geneset<-read.table("D:/Code/data/HYP.SIG.txt",header=T,sep="\t")
colnames(geneset)<-"gene"
Hyp.Sig <- as.vector(geneset$gene)

#建模
set.seed(8900) 
trainIndex <- createDataPartition(combat$response, p = .8,  #80% training set; 20% validation set
                                  list = FALSE, 
                                  times = 1) 
training <- combat[trainIndex,]
validation  <- combat[-trainIndex,]
training$response <- ifelse(training$response=='0','NR','R') %>% factor(.,levels = c('R','NR'))
validation$response <- ifelse(validation$response=='0','NR','R')%>% factor(.,levels = c('R','NR'))

CompareModel <- function(training, validation, method,sig){
  
  training <- training[,colnames(training) %in% c('response', sig)]
  validation  <- validation[,colnames(validation) %in% c('response',sig)]
  
  #Grid search for parameter tuning
  Grid <- list( nb = expand.grid(fL =  c(0,0.5,1,1.5,2.0), usekernel = TRUE, adjust = c(0.5,0.75,1,1.25,1.5)),
                svmRadialWeights = expand.grid(sigma = c(0.0005 ,0.001 ,0.005 ,0.01 ,0.05),C = c( 1 ,3 ,5 ,10 ,20), Weight = c(0.1 ,0.5 ,1 ,2 ,3 ,5 ,10)),
                rf = expand.grid(mtry = c(2,42,83,124,165,205,246,287,328,369)),
                kknn = expand.grid(kmax = c(5,7,9,11,13), distance = 2 , kernel = 'optimal'),
                adaboost = expand.grid(nIter = c(50,100,150,200,250) ,method= c('Adaboost.M1','Real adaboost')),
                LogitBoost = expand.grid(nIter = c(11,21,31,41,51,61,71,81,91,101) )
  )
  TuneLength =  list( nb = nrow(Grid[['nb']]),
                      svmRadialWeights = nrow(Grid[['svmRadialWeights']]) ,
                      rf = nrow(Grid[['rf']]),
                      kknn =nrow(Grid[['kknn']]) ,
                      adaboost = nrow(Grid[['adaboost']]),
                      LogitBoost =  nrow(Grid[['LogitBoost']])
  )
  
  #model training with different algorithms
  ls_model <- lapply(method,function(m){
    
    f = 10
    r = 5 
    n = f*r
    seeds <- vector(mode = "list", length = n + 1)
    for(i in 1:n) seeds[[i]] <- sample.int(n=1000, TuneLength[[m]])
    seeds[[n+1]]<-sample.int(1000, 1)
    
    ctrl <- trainControl(method="repeatedcv",
                         number = f, 
                         summaryFunction=twoClassSummary, # Use AUC to pick the best model
                         classProbs=TRUE,
                         repeats = r, 
                         seeds = seeds
    )
    model.tune <- train(response ~ .,
                        data = training,
                        method = m,
                        metric="ROC",
                        trControl=ctrl,
                        tuneGrid = Grid[[m]]
    )
    print(m)
    return(model.tune)
  }
  )
  #validation
  auc <- lapply(ls_model,function(model.tune){
    prob <- predict(model.tune,validation[,-1],type = "prob")
    pre <- predict(model.tune,validation[,-1])
    test_set <- data.frame(obs = validation$response, NR = prob[,'NR'], R = prob[,'R'], pred=pre)
    test_set$obs <-as.factor(test_set$obs)
    auc <- twoClassSummary(test_set, lev = levels(test_set$obs))
    
    return(auc)
  }) %>% do.call(rbind,.)
  
  rownames(auc) <- method
  
  res <- list()
  res[['model']] <- ls_model
  res[['auc']] <- auc
  return(res)
}
res <- CompareModel(training = training,
                    validation = validation,
                    method = c('nb','svmRadialWeights','rf','kknn','adaboost','LogitBoost'),
                    sig = Hyp.Sig)
auc_value<-as.data.frame(res$auc)
res[[3]]<-aaa
names(res)[[3]]<-"auc"
class(res$model[[which.max(res$auc$ROC)]]$finalModel)
save(res,file="final_model.RData")

#test
test <- ios[ios$batch %in% grp[c(6,7,8,9)],]
edat <- test[,3:ncol(test)]
edat <- edat[!is.na(edat$response),]
edat  <- edat[,colnames(edat) %in% c('batch','response',Hyp.Sig)]
edat$response  <- ifelse(edat$response=='0','NR','R')%>% factor(.,levels = c('R','NR'))

prob2 <- predict(res[['model']][[which.max(res$auc$ROC)]],edat[,-1],type = "prob")
pre2 <- predict(res[['model']][[which.max(res$auc$ROC)]],edat[,-1])
test_set2 <- data.frame(obs = edat$response, NR = prob2[,'NR'], R = prob2[,'R'], pred=pre2)
roc <- ROCit::rocit(score = test_set2$NR,
                    class = test_set2$obs,
                    negref = 'R')
auc2 <- twoClassSummary(test_set2, lev = levels(test_set2$obs))

#画图
setwd('D:/Code/data/Results/Fig5/Fig5C and 5D')
load("validation.RData")
load("test.RData")
load("final_model.RData")

models <-  c('svmRadialWeights','nb','rf','kknn','LogitBoost','adaboost')
roc <- lapply(1:6,function(i){
  prob <- predict(res[['model']][[i]],validation[,-1],type = "prob") 
  pre <- predict(res[['model']][[i]],validation[,-1]) 
  test_set <- data.frame(obs = validation$response, NR = prob[,'NR'], R = prob[,'R'], pred=pre)
  roc <- rocit(score = test_set$NR,
               class = test_set$obs,
               negref = 'R')
})
#Fig.5C
colset <- pal_lancet("lanonc", alpha = 0.7)(6)
plot(roc[[1]], col = colset[1], 
     legend = FALSE, YIndex = F)
for(i in 2:6){
  lines(roc[[i]]$TPR~roc[[i]]$FPR, 
        col = colset[i], lwd = 2)
}
legend("topleft", 
       col = colset[1:6],
       paste(models, 'AUC', round(res[['auc']]$ROC,2)), 
       lwd = 2)

####====Fig. 5D====####
setwd('D:/Code/data/Results/Fig5/Fig5C and 5D')
load("validation.RData")
load("test.RData")
load("final_model.RData")

rocplot <- function(data){
  prob <- predict(res[['model']][[which.max(res$auc$ROC)]],data[,-1],type = "prob")
  pre <- predict(res[['model']][[which.max(res$auc$ROC)]],data[,-1]) 
  test_set <- data.frame(obs = data$response, NR = prob[,'NR'], R = prob[,'R'], pred=pre)
  roc <- ROCit::rocit(score = test_set$NR,
                      class = test_set$obs,
                      negref = 'R')
  plot(roc,legend=F,YIndex = F,col="#2874A6") 
  title(deparse(substitute(data)))
  text(x=0.5,y=0.6,labels = paste0("AUC: ",round(roc$AUC,2), " (95%CI: ",round(as.numeric(ciAUC(roc)[5]),2),'-',round(as.numeric(ciAUC(roc)[6]),2),")"))
}
#Fig.5D
rocplot(validation) # validation
rocplot(edat) # testing


####====Fig. 5E====####
setwd("D:/Code/data/Results/Fig5/Fig5E")
source('sig_others.R')
ImmmunCells.Sig <- readRDS('ImSig.rds')
load('TcellExc.Sig.Rdata')
load('FINAL_Tcell_Exclusion.sig.RData')

geneset<-read.table("D:/Code/data/HYP.SIG.txt",header=T,sep="\t")
colnames(geneset)<-"gene"
Hyp.Sig <- as.vector(geneset$gene)

ls_sig <- list('Hyp.Sig' = Hyp.Sig,
               'ImmmunCells.Sig' = ImmmunCells.Sig,
               'TcellExc.Sig' = TcellExc.Sig,
               'IFNG.Sig' = IFNG.Sig,
               'T.cell.inflamed.Sig' = T.cell.inflamed.Sig,
               'Cytotoxic.Sig' = Cytotoxic.Sig,
               'NLRP3.Sig' = NLRP3.Sig,
               'LRRC15.CAF.Sig' = LRRC15.CAF.Sig,
               'PDL1.Sig' = PDL1.Sig,
               'CRMA.Sig' = CRMA.Sig,
               'TRS.Sig' = TRS.Sig
)
#
load("final_model.RData") #res
validation_new  <- validation[,colnames(validation) %in% c('response',Hyp.Sig)]
test_new  <- test[,colnames(test) %in% c('response',Hyp.Sig)]

AUC_Hyp.sig <- lapply(c('validation', 'testing',grp[c(6,7,8,9)]), function(g){
  if(g == 'validation') {
    new = validation_new
  }else if (g == 'testing'){
    new <- test_new
  } else{
    new <- test[test$batch == g, colnames(test) %in% c('response',Hyp.Sig)]
  }
  prob <- predict(res[['model']][[which.max(res$auc$ROC)]],new[,-1],type = "prob") # use 'nb' model
  pre <- predict(res[['model']][[which.max(res$auc$ROC)]],new[,-1]) # use 'nb' model
  test_set <- data.frame(obs = new$response, NR = prob[,'NR'], R = prob[,'R'], pred=pre)
  
  roc <- ROCit::rocit(score = test_set$NR,
                      class = test_set$obs,
                      negref = 'R')
  auc <- roc$AUC
}) %>% do.call(rbind,.) %>% `rownames<-`(c('validation', 'testing',grp[c(6,7,8,9)]))  %>% `colnames<-`('AUC')
AUC_Hyp.sig

#5.1 IFNG.Sig
#IFNG.Sig use average gene expression as prediction socres

sig = ls_sig[['IFNG.Sig']];sig
AUC_INFG.Sig <- lapply(c('validation', 'testing',grp[c(6,7,8,9)]), function(g){
  if(g == 'validation') {
    new = validation[,colnames(training) %in% c('response', sig)]
  }else if (g == 'testing'){
    new <- test[,colnames(training) %in% c('response', sig)]
  } else{
    new <- test[test$batch == g, colnames(test) %in% c('response',sig)]
  }
  roc <- ROCit::rocit(score =rowMeans(new[,2:7]),
                      class = new$response,
                      negref = 'NR')
  auc <- roc$AUC
  return(auc)
}) %>% do.call(rbind,.) %>% `rownames<-`(c('validation', 'testing',grp[c(6,7,8,9)]))  %>% `colnames<-`('AUC')
AUC_INFG.Sig


#5.2 T.cell.inflamed.Sig
#T.cell.inflamed.Sig use average gene expression as prediction socres

sig = ls_sig[['T.cell.inflamed.Sig']];sig
AUC_T.cell.inflamed.Sig <- lapply(c('validation', 'testing',grp[c(6,7,8,9)]), function(g){
  if(g == 'validation') {
    new = validation[,colnames(training) %in% c('response', sig)]
  }else if (g == 'testing'){
    new <- test[,colnames(training) %in% c('response', sig)]
  } else{
    new <- test[test$batch == g, colnames(test) %in% c('response',sig)]
  }
  roc <- ROCit::rocit(score =rowMeans(new[,2:18]),
                      class = new$response,
                      negref = 'NR')
  auc <- roc$AUC
  return(auc)
}) %>% do.call(rbind,.) %>% `rownames<-`(c('validation', 'testing',grp[c(6,7,8,9)]))  %>% `colnames<-`('AUC')

AUC_T.cell.inflamed.Sig

#5.3 PDL1.Sig
#PDL1.Sig was the expression of PD-L10

sig = ls_sig[['PDL1.Sig']];sig
AUC_PDL1.Sig <- lapply(c('validation', 'testing',grp[c(6,7,8,9)]), function(g){
  if(g == 'validation') {
    new = validation[,colnames(training) %in% c('response', sig)]
  }else if (g == 'testing'){
    new <- test[,colnames(training) %in% c('response', sig)]
  } else{
    new <- test[test$batch == g, colnames(test) %in% c('response',sig)]
  }
  roc <- ROCit::rocit(score =new$PDCD1,
                      class = new$response,
                      negref = 'NR')
  auc <- roc$AUC
  return(auc)
}) %>% do.call(rbind,.) %>% `rownames<-`(c('validation', 'testing',grp[c(6,7,8,9)]))  %>% `colnames<-`('AUC')

AUC_PDL1.Sig

#5.4 LRRC15.CAF.Sig
#LRRC15.CAF.Sig use eigenWeightedMean method in multiGSEA package to calculate the prediction scores

library(multiGSEA) 
sig = ls_sig[['LRRC15.CAF.Sig']];sig
AUC_LRRC15.CAF.Sig <- lapply(c('validation', 'testing',grp[c(6,7,8,9)]), function(g){
  if(g == 'validation') {
    new = validation[,colnames(training) %in% c('response', sig)]
  }else if (g == 'testing'){
    new <- test[,colnames(training) %in% c('response', sig)]
  } else{
    new <- test[test$batch == g, colnames(test) %in% c('response',sig)]
  }
  expr <- as.data.frame(t(new[,-1]))
  
  scores <- eigenWeightedMean(expr)$score
  
  roc <- ROCit::rocit(score = scores,
                      class = new$response,
                      negref = 'R')
  auc <- roc$AUC
  return(auc)
}) %>% do.call(rbind,.) %>% `rownames<-`(c('validation', 'testing',grp[c(6,7,8,9)]))  %>% `colnames<-`('AUC')
AUC_LRRC15.CAF.Sig

####5.5 NLRP3.Sig
#NLRP3.Sig was calculated using ssGSEA

library(GSVA)
library(GSEABase)
sig <- NLRP3.Sig

setwd("D:/Code/data/Results/Fig5/Fig5E")
gmt <- getGmt('NLRP3.Sig.gmt')
all(duplicated(names(gmt))) 

AUC_NLRP3.Sig <- lapply(c('validation', 'testing',grp[c(6,7,8,9)]), function(g){
  if(g == 'validation') {
    new = data[rownames(validation), ]
  } else if (g == 'testing'){
    new <- data[data$batch %in% grp[c(6,7,8,9)], ]
  } else{
    new <- data[data$batch == g,]
  }
  new$response <- ifelse(new$response=='0','NR','R')%>% factor(.,levels = c('R','NR'))
  
  expr <- as.matrix(t(new[,-c(1:3)]))
  gsva <- gsva(expr,gmt,method='ssgsea',parallel.sz=1)
  score <- as.numeric(gsva)
  
  roc <- ROCit::rocit(score = score,
                      class = new$response,
                      negref = 'NR')
  auc <- roc$AUC
  return(auc)
}) %>% do.call(rbind,.) %>% `rownames<-`(c('validation', 'testing',grp[c(6,7,8,9)]))  %>% `colnames<-`('AUC')
AUC_NLRP3.Sig

#5.6 Cytotoxic.Sig
#Cytotoxic.Sig use use geometric mean of gene expression as prediction socres

sig = ls_sig[['Cytotoxic.Sig']];sig
#expression profile
load('D:/immunotherapy_cohorts.RData')
for(i in 1:length(ios)){
  if(i == 1){
    cm = colnames(ios[[1]])
  } else{
    cm = intersect(cm,colnames(ios[[i]]))
  }
}
ios_bc <- lapply(ios,function(z){ return(z[,cm])}) %>% do.call(rbind,.)
ios_bc <- cbind(rownames(ios_bc),ios_bc)
colnames(ios_bc)[1] <- 'batch'
ios_bc$batch <- str_split_fixed(ios_bc$batch,'\\.',2)[,1]
rownames(ios_bc) <- ios_bc$ID
Cytotoxic_combat<- ios_bc[,4:ncol(ios_bc)]
#log2 changes should be removed for the following geometric mean calculation
Cytotoxic_combat <- Cytotoxic_combat^2
Cytotoxic_combat <- cbind(ios_bc[,1:3],Cytotoxic_combat)
rownames(Cytotoxic_combat) <- ios_bc$ID
Cytotoxic_combat <-  Cytotoxic_combat[!is.na(Cytotoxic_combat$response),]
Cytotoxic_data <- Cytotoxic_combat

Cytotoxic_data$response[Cytotoxic_data$response==0]<-"NR"
Cytotoxic_data$response[Cytotoxic_data$response==1]<-"R"
Cytotoxic_data$response[Cytotoxic_data$response==" NR"]<-"NR"
Cytotoxic_data$response[Cytotoxic_data$response==" R"]<-"R"
table(Cytotoxic_data$response)

Cytotoxic_combat <- Cytotoxic_data[!Cytotoxic_data$batch %in% grp[c(6,7,8,9)],] #validation

AUC_Cytotoxic.Sig <- lapply(c('validation', 'testing',grp[c(6,7,8,9)]), function(g){
  if(g == 'validation') {
    new = Cytotoxic_data[rownames(validation) ,colnames(Cytotoxic_data) %in% c('response',sig)]
  } else if (g == 'testing'){
    new <- Cytotoxic_data[Cytotoxic_data$batch %in% grp[c(6,7,8,9)], colnames(Cytotoxic_data) %in% c('response',sig)]
  } else{
    new <- Cytotoxic_data[Cytotoxic_data$batch == g, colnames(Cytotoxic_data) %in% c('response',sig)]
  }
  
  roc <- ROCit::rocit(score = compositions::geometricmeanRow(new[,2:ncol(new)]),
                      class = new$response,
                      negref = 'NR')
  auc <- roc$AUC
  return(auc)
}) %>% do.call(rbind,.) %>% `rownames<-`(c('validation', 'testing',grp[c(6,7,8,9)]))  %>% `colnames<-`('AUC')
AUC_Cytotoxic.Sig

#save data
AUC <- list(pancancer = list())
AUC[['pancancer']] <- list(Hyp.Sig = AUC_Hyp.sig,
                           INFG.Sig = AUC_INFG.Sig,
                           T.cell.inflamed.Sig = AUC_T.cell.inflamed.Sig,
                           Cytotoxic.Sig = AUC_Cytotoxic.Sig,
                           PDL1.Sig = AUC_PDL1.Sig,
                           LRRC15.CAF.Sig = AUC_LRRC15.CAF.Sig,
                           NLRP3.Sig = AUC_NLRP3.Sig
)
AUC[['pancancer']] <- lapply(AUC[['pancancer']],as.data.frame)
setwd("D:/Code/data/Results/Fig5/Fig5E")
save(AUC,file='ImmSIG_AUC.Rdata')

#画图
cohort <- rownames(AUC[['pancancer']]$Hyp.Sig)
rename <- c('Validation Cohort',
            'Testing Cohort',
            'Rian 2017 SKCM',
            'Van 2015 SKCM',
            'Kim 2018 GC',
            'Synder 2017 UC'
)
auc <- AUC[['pancancer']]

ls_AUC <- lapply(cohort,function(c){
  cc <-lapply(auc,function(auc){auc[c,'AUC']}) %>% do.call(rbind,.)
  names(cc) <- names(auc) 
  cc <- as.data.frame(cc)
  colnames(cc) <- 'AUC'
  return(cc)
}) %>% `names<-`(rename)

#Fig.5E
circos_cormpare <- function(ls_AUC){
  bardata <- do.call(cbind, ls_AUC)
  bardata <- as.data.frame(bardata)
  colnames(bardata) <- names(ls_AUC)
  bardata <- as.data.frame(t(bardata))
  
  bardata$cohort <- rownames(bardata)
  bardata_m <- melt(bardata,value.name = 'y',variable.name = 'x')
  colnames(bardata_m)[1] <- 'sectors'
  bardata_m$y[is.na(bardata_m$y)] = 0
  
  df <- bardata_m
  col <- c("#D6604D", "#F4A582", "#FDDBC7","#FEE08B", "#D1E5F0", "#92C5DE", "#4393C3")
  
  sectors <- bardata_m$cohort
  x <- bardata_m$x
  y <- bardata_m$y
  x1 <- rep(1:(ncol(bardata)-1),nrow(bardata))
  
  x1 <- x1[order(x1)]
  df$x1 <- x1
  df$sectors <- factor(df$sectors,levels=unique(df$sectors))
  
  circos.clear()
  circos.par(gap.degree = c(rep(2,nrow(bardata)-1),15), cell.padding = c(0, 0, 0, 0),
             track.margin = c(0.01, 0.01),start.degree=90)
  circos.initialize(df$sectors, xlim=c(0,ncol(bardata)))
  bgcol = c('#1A1A1A',rep('#999999',5))
  circos.track(df$sectors, y = df$y,track.height =0.03, bg.col=bgcol,bg.border='white',
               panel.fun = function(x, y) {
                 circos.text(CELL_META$xcenter, 
                             CELL_META$cell.ylim[2] + mm_y(3), 
                             # CELL_META$ycenter,
                             CELL_META$sector.index,
                             facing = 'inside',
                             niceFacing = T,
                             cex = 1,
                             font = 2)
               })
  circos.track(df$sectors,ylim=c(0,0.85),track.height=0.78,bg.border='white')
  for(i in unique(df$sectors)){
    circos.barplot(df[df$sectors==i,'y'],pos = df[df$sectors==i,'x1'],sector.index = i,col=col[1:7])
  }
  circos.yaxis(side='left', at=seq(0,1,0.2), labels=T, sector.index = unique(df$sectors)[1], track.index=2)
  
  draw.sector(center = c(0, 0), start.degree = 0, end.degree = 360,
              rou1 = 0.15, col = "black", border = "#EEEEEE")
  
  text(0,0,"AUC",col = 'white',cex =1.5,font = 2 )
  
  sig <- col[1:(ncol(bardata)-1)]
  names(sig) <- unique(df$x)
  lgd_cancer = Legend(title = "Signature", at = names(sig),
                      legend_gp = gpar(fill = sig)) 
  draw(lgd_cancer, x = unit(1.3, "snpc"), just = "left")
}
circos_cormpare(ls_AUC[-1])


####====Fig. 5F====####
hdata <- ls_AUC[-c(1)] %>% do.call(cbind,.) %>% `colnames<-`(names(ls_AUC)[-1])
hdata <- hdata[order(hdata[,1],decreasing = T) ,]
Fig.5F <- Heatmap(as.matrix(hdata), name = "AUC",
                  cluster_rows = F,
                  cluster_columns = F,
                  col = colorRamp2(c( 0.5, 0.80), c("#FFFFE3",  "#7FB3D5")),
                  # show_row_names = T, show_column_names = F,
                  rect_gp = gpar(col = "black", lwd = 2),
                  width = nrow(hdata)*unit(5, "mm"),
                  height = nrow(hdata)*unit(5, "mm"),
                  column_split = c('Combined',rep('Individual',4))
)
Fig.5F

