
###===Figure S11===###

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

####====Fig. S11A====####
exp1<-fread('D:/Code/data/Results/Fig8/CRISPRGeneEffect.23Q2.csv') 
exp1<-as.data.frame(exp1)
rownames(exp1)<-exp1[,1]
exp1<-exp1[,-1]

df1 <- as.data.frame(t(exp1))
df1$mean <- apply(df1,1,function(z){mean(z,na.rm=T)})
df1 <- df1[order(df1$mean),]
df1 <- df1[c(1:10, (nrow(df1)-9):nrow(df1)),c(1:10, (ncol(df1)-10):ncol(df1))] 
range(df1,na.rm=T)

#画图
column_ha = HeatmapAnnotation(cohort = colnames(df1),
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
                                                    "mean" = "#212121")))
Fig.S11A <- Heatmap(as.matrix(df1), name = "z scores",
                    column_title = NULL,
                    row_title = NULL,
                    cluster_rows = F,
                    cluster_columns = F,
                    col = colorRamp2(c(-3, 0, 1), c("#2471A3","#EAEDED","#BA4A00")),
                    show_row_names = T, show_column_names = F,
                    rect_gp = gpar(col = "black", lwd = 2),
                    width = ncol(df1)*unit(5, "mm"), 
                    height = nrow(df1)*unit(5, "mm"),
                    na_col = 'white',
                    column_names_side = c('top'),
                    row_split = c(rep('a',10),rep('b',10)),
                    column_split = c(rep('a',10),rep('b',10),'c'),
                    top_annotation = column_ha)
Fig.S11A


####====Fig. S11B====####
load('D:/Code/data/Results/Fig8/crispr.Rdata')
df <- crispr
df$mean <- apply(df,1,function(z){mean(z,na.rm=T)})
df <- df[order(df$mean),]
df <- df[c(1:10, (nrow(df)-9):nrow(df)),] 
range(df,na.rm=T)

#画图
column_ha = HeatmapAnnotation(cohort = colnames(df),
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
                                                    "mean" = "#212121")))
Fig.S11B <- Heatmap(as.matrix(df), name = "z scores",
                    column_title = NULL,
                    row_title = NULL,
                    cluster_rows = F,
                    cluster_columns = F,
                    col = colorRamp2(c(-2, 0, 2), c("#2471A3","#EAEDED","#DC7633")), 
                    show_row_names = T, show_column_names = F,
                    rect_gp = gpar(col = "black", lwd = 2),
                    width = ncol(df)*unit(5, "mm"), 
                    height = nrow(df)*unit(5, "mm"),
                    na_col = 'white',
                    column_names_side = c('top'),
                    row_split = c(rep('a',10),rep('b',10)),
                    column_split = c(rep('a',17),'b'),
                    top_annotation = column_ha)
Fig.S11B

