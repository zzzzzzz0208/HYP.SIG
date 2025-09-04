
###===Figure S8===###

rm (list=ls())
gc()

#====loading data====####

library(glmnet)
library(survival)
library(survminer)
library(caret)

####====Fig. S8A and S8B====####
load("D:/TCGA-pancancer-exp+phenotype.RData") #df
geneset<-read.table("D:/Code/data/HYP.SIG.txt",header=T,sep="\t")
colnames(geneset)<-"gene"
sig <- as.vector(geneset$gene)

#LASSO
x1 <- as.matrix(dat[,colnames(dat) %in% sig])
x2 <- as.matrix(Surv(dat$OS.time,dat$OS))

set.seed(1)
model_lasso <- glmnet(x1, x2,family = "binomial",alpha=1)

fit <- cv.glmnet(x1, x2,family = "cox",alpha = 1,nfolds = 10)
Fig.S8A <- plot(fit)
Fig.S8A

Fig.S8B <- plot(model_lasso,xvar="lambda")
Fig.S8B


####====Fig. S8C====####
setwd("D:/Code/data/Results/Fig6/Fig6A and 6B")
jiaoji<-read.table('29signature-lasso_seed1+RSF-top30_seed3+CoxBoost_seed1.txt',
                   header=F,sep='\t')
jiaoji<-as.character(jiaoji[,1])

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

#画图
Fig.S8C <- ggforest(model2, 
                    data = Train_exp,
                    main = "Hazard ratio",
                    cpositions = c(0.02,-0.15, 0.25), 
                    fontsize = 0.8, 
                    boxsize = 0.2, 
                    refLabel = "reference", 
                    noDigits = 2) 
Fig.S8C

