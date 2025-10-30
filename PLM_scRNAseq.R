library(magrittr)
library(kableExtra)
library(data.table)
library(BiocParallel)
library(DelayedArray)
library(DiffBind)
library(IRanges)
library(S4Vectors)
library(SC3)
library(Seurat)
library(SingleCellExperiment)
library(VennDiagram)
library(batchelor)
library(beachmat)
library(circlize)
library(cowplot)
library(dplyr)
library(edgeR)
library(ggplot2)
library(openxlsx)
library(patchwork)
library(scales)
library(scater)
library(SingleR)
library(sctransform)
library(sparseMatrixStats)
library(stringr)
library(venn)
require(mdatools)
library(mdatools)
library(pROC)
library(pheatmap)
library(ggpubr)
options(object.size=Inf)
theme_set(theme_cowplot())
#-------------------------------

#Setwd
setwd("/data/petersonrod/Yoshimi_Akahata/PostCovid_V2/CSF/")


B_seuratclustering<-readRDS("B_seuratclustering.rds")


for (i in 1:dim(table(B_seuratclustering@meta.data$cluster_celltype))) {
  print(i)
  name<-rownames(table(B_seuratclustering@meta.data$cluster_celltype))[i]
  name1<-gsub(" ","_",name)
  Idents(B_seuratclustering) <- "cluster_celltype"
  assign(name1,subset(x = B_seuratclustering, idents = name))
  dt<-get(name1) 
  dt@meta.data$orig.ident<-gsub("_","-",dt@meta.data$orig.ident)
  name2<-paste0(name1,"_exp")
  assign(name2,AverageExpression(dt, group.by = "orig.ident"))
  exp<-get(name2)
  assign(name2,exp[["RNA"]])
  mat<-get(name2)
  assign(name2,as.data.frame(mat))
  mat1<-get(name2)
  rownames(mat1) <- paste0(rownames(mat),"_",name1)
  assign(name2,mat1)
}


CD4_T_seuratclustering<-readRDS("CD4_T_seuratclustering.rds")

for (i in 1:dim(table(CD4_T_seuratclustering@meta.data$cluster_celltype))) {
  print(i)
  name<-rownames(table(CD4_T_seuratclustering@meta.data$cluster_celltype))[i]
  name1<-gsub(" ","_",name)
  Idents(CD4_T_seuratclustering) <- "cluster_celltype"
  assign(name1,subset(x = CD4_T_seuratclustering, idents = name))
  dt<-get(name1) 
  dt@meta.data$orig.ident<-gsub("_","-",dt@meta.data$orig.ident)
  name2<-paste0(name1,"_exp")
  assign(name2,AverageExpression(dt, group.by = "orig.ident"))
  exp<-get(name2)
  assign(name2,exp[["RNA"]])
  mat<-get(name2)
  assign(name2,as.data.frame(mat))
  mat1<-get(name2)
  rownames(mat1) <- paste0(rownames(mat),"_",name1)
  assign(name2,mat1)
}



CD8_T_seuratclustering<-readRDS("CD8_T_seuratclustering.rds")
for (i in 1:dim(table(CD8_T_seuratclustering@meta.data$cluster_celltype))) {
  print(i)
  name<-rownames(table(CD8_T_seuratclustering@meta.data$cluster_celltype))[i]
  name1<-gsub(" ","_",name)
  Idents(CD8_T_seuratclustering) <- "cluster_celltype"
  assign(name1,subset(x = CD8_T_seuratclustering, idents = name))
  dt<-get(name1) 
  dt@meta.data$orig.ident<-gsub("_","-",dt@meta.data$orig.ident)
  name2<-paste0(name1,"_exp")
  assign(name2,AverageExpression(dt, group.by = "orig.ident"))
  exp<-get(name2)
  assign(name2,exp[["RNA"]])
  mat<-get(name2)
  assign(name2,as.data.frame(mat))
  mat1<-get(name2)
  rownames(mat1) <- paste0(rownames(mat),"_",name1)
  assign(name2,mat1)
}



DC_seuratclustering<-readRDS("DC_seuratclustering.rds")
for (i in 1:dim(table(DC_seuratclustering@meta.data$cluster_celltype))) {
  print(i)
  name<-rownames(table(DC_seuratclustering@meta.data$cluster_celltype))[i]
  name1<-gsub(" ","_",name)
  Idents(DC_seuratclustering) <- "cluster_celltype"
  assign(name1,subset(x = DC_seuratclustering, idents = name))
  dt<-get(name1) 
  dt@meta.data$orig.ident<-gsub("_","-",dt@meta.data$orig.ident)
  name2<-paste0(name1,"_exp")
  assign(name2,AverageExpression(dt, group.by = "orig.ident"))
  exp<-get(name2)
  assign(name2,exp[["RNA"]])
  mat<-get(name2)
  assign(name2,as.data.frame(mat))
  mat1<-get(name2)
  rownames(mat1) <- paste0(rownames(mat),"_",name1)
  assign(name2,mat1)
}


Mono_seuratclustering<-readRDS("Mono_seuratclustering.rds")
for (i in 1:dim(table(Mono_seuratclustering@meta.data$cluster_celltype))) {
  print(i)
  name<-rownames(table(Mono_seuratclustering@meta.data$cluster_celltype))[i]
  name1<-gsub(" ","_",name)
  Idents(Mono_seuratclustering) <- "cluster_celltype"
  assign(name1,subset(x = Mono_seuratclustering, idents = name))
  dt<-get(name1) 
  dt@meta.data$orig.ident<-gsub("_","-",dt@meta.data$orig.ident)
  name2<-paste0(name1,"_exp")
  assign(name2,AverageExpression(dt, group.by = "orig.ident"))
  exp<-get(name2)
  assign(name2,exp[["RNA"]])
  mat<-get(name2)
  assign(name2,as.data.frame(mat))
  mat1<-get(name2)
  rownames(mat1) <- paste0(rownames(mat),"_",name1)
  assign(name2,mat1)
}


NK_seuratclustering<-readRDS("NK_seuratclustering_temp.rds")
for (i in 1:dim(table(NK_seuratclustering@meta.data$cluster_celltype))) {
  print(i)
  name<-rownames(table(NK_seuratclustering@meta.data$cluster_celltype))[i]
  name1<-gsub(" ","_",name)
  Idents(NK_seuratclustering) <- "cluster_celltype"
  assign(name1,subset(x = NK_seuratclustering, idents = name))
  dt<-get(name1) 
  dt@meta.data$orig.ident<-gsub("_","-",dt@meta.data$orig.ident)
  name2<-paste0(name1,"_exp")
  assign(name2,AverageExpression(dt, group.by = "orig.ident"))
  exp<-get(name2)
  assign(name2,exp[["RNA"]])
  mat<-get(name2)
  assign(name2,as.data.frame(mat))
  mat1<-get(name2)
  rownames(mat1) <- paste0(rownames(mat),"_",name1)
  assign(name2,mat1)
}



other_seuratclustering<-readRDS("other_seuratclustering.rds")
for (i in 1:dim(table(other_seuratclustering@meta.data$cluster_celltype))) {
  print(i)
  name<-rownames(table(other_seuratclustering@meta.data$cluster_celltype))[i]
  name1<-gsub(" ","_",name)
  Idents(other_seuratclustering) <- "cluster_celltype"
  assign(name1,subset(x = other_seuratclustering, idents = name))
  dt<-get(name1) 
  dt@meta.data$orig.ident<-gsub("_","-",dt@meta.data$orig.ident)
  name2<-paste0(name1,"_exp")
  assign(name2,AverageExpression(dt, group.by = "orig.ident"))
  exp<-get(name2)
  assign(name2,exp[["RNA"]])
  mat<-get(name2)
  assign(name2,as.data.frame(mat))
  mat1<-get(name2)
  rownames(mat1) <- paste0(rownames(mat),"_",name1)
  assign(name2,mat1)
}



other_T_seuratclustering<-readRDS("other_T_seuratclustering.rds")
for (i in 1:dim(table(other_T_seuratclustering@meta.data$cluster_celltype))) {
  print(i)
  name<-rownames(table(other_T_seuratclustering@meta.data$cluster_celltype))[i]
  name1<-gsub(" ","_",name)
  Idents(other_T_seuratclustering) <- "cluster_celltype"
  assign(name1,subset(x = other_T_seuratclustering, idents = name))
  dt<-get(name1) 
  dt@meta.data$orig.ident<-gsub("_","-",dt@meta.data$orig.ident)
  name2<-paste0(name1,"_exp")
  assign(name2,AverageExpression(dt, group.by = "orig.ident"))
  exp<-get(name2)
  assign(name2,exp[["RNA"]])
  mat<-get(name2)
  assign(name2,as.data.frame(mat))
  mat1<-get(name2)
  rownames(mat1) <- paste0(rownames(mat),"_",name1)
  assign(name2,mat1)
}


library(dplyr)
library(purrr)
library(tidyr)

# list of all matrices
df_list <- list(
  `0_::_B_memory_kappa_exp`, `0_::_CD16_Mono_exp`, `0_::_CD4_TCM_3_exp`, `0_::_CD8_TEM_1_exp`,
  `0_::_cDC2_2_exp`, `0_::_dnT_2_exp`, `0_::_ILC_exp`, `0_::_NK_CD56bright_exp`,
  `1_::_B_intermediate_kappa_exp`, `1_::_CD14_Mono_exp`, `1_::_CD4_TCM_1_exp`, `1_::_CD8_TCM_1_exp`,
  `1_::_cDC2_1_exp`, `1_::_gdT_1_exp`, `1_::_HSPC_exp`, `1_::_NK_4_exp`,
  `2_::_CD16_Mono_exp`, `2_::_CD4_TCM_3_exp`, `2_::_CD8_TEM_2_exp`, `2_::_MAIT_exp`,
  `2_::_NK_4_exp`, `2_::_pDC_exp`, `3_::_CD4_TCM_3_exp`, `3_::_CD8_TCM_2_exp`,
  `3_::_cDC2_1_exp`, `3_::_dnT_2_exp`, `3_::_NK_CD56bright_exp`, `4_::_CD4_TCM_2_exp`,
  `4_::_CD8_TEM_6_exp`, `4_::_cDC2_2_exp`, `4_::_gdT_3_exp`, `4_::_NK_2_exp`,
  `5_::_CD4_TCM_2_exp`, `5_::_CD8_TEM_1_exp`, `5_::_cDC2_2_exp`, `5_::_dnT_2_exp`,
  `6_::_CD4_TCM_1_exp`, `6_::_CD8_TEM_1_exp`, `6_::_cDC1_exp`, `7_::_CD8_TEM_6_exp`,
  `7_::_cDC2_1_exp`, `7_::_Treg_Memory_exp`, `8_::_CD4_Proliferating_exp`, `8_::_CD8_TEM_1_exp`,
  `9_::_CD4_TCM_3_exp`
)

# Ensure each matrix becomes a clean data frame with rownames as column "gene"
df_list <- lapply(df_list, function(x) {
  df <- as.data.frame(x)
  # remove any stray columns like "V1"
  df <- df[, !names(df) %in% "V1", drop = FALSE]
  df$gene <- rownames(x)
  df
})

# Merge all by column names, aligning samples, filling NAs with 0
all_mat <- bind_rows(df_list) %>%
  mutate(across(everything(), ~replace_na(., 0)))

# Move gene column back to rownames
rownames(all_mat) <- all_mat$gene
all_mat$gene <- NULL



non_zero_cols <- rowSums(all_mat != 0) > 0
filtered_mat <- all_mat[non_zero_cols,]

#-------------------------------------------------------------------------------
# Perform Noise Modeling
#-------------------------------------------------------------------------------
#for each group this needs to be run 
#expr_mat <- t(all_mat)  

temp<-grep("HV",colnames(filtered_mat))
HV_temp <- filtered_mat[,temp]
keep_rows_HV <- rowSums(HV_temp) > 0
HV_temp<- HV_temp[keep_rows_HV, ]
dim(HV_temp)

temp<-grep("PC",colnames(filtered_mat))
PC_temp <- filtered_mat[,temp]
keep_rows_PC <- rowSums(PC_temp) > 0
PC_temp<- PC_temp[keep_rows_PC, ]
dim(PC_temp)



group1 <- HV_temp
g1.mean <- apply(group1,1,mean)
g1.sd <- apply(group1,1,sd)
g1.cv <- (g1.sd/g1.mean)*100
lowess.g1 <- lowess(g1.cv~g1.mean,f=1/64)



group2 <- PC_temp
g2.mean <- apply(group2,1,mean)
g2.sd <- apply(group2,1,sd)
g2.cv <- (g2.sd/g2.mean)*100
lowess.g2 <- lowess(g2.cv~g2.mean,f=1/64)



#-------------------------------------------------------------------------------
# Generate Noise Model Plot
#-------------------------------------------------------------------------------

#dev.off()
#par(mfrow=c(1,2))
#make a decision where the gross linear loss
print("means")
print(summary(c(g1.mean,g2.mean)))
mean.pick <- 0.0251
print("cvs")
print(summary(c(g1.cv,g2.cv)))
cv.pick <- 98.230

svg("AllNoise.svg")
xrange <- range(c(0, 290))
yrange <- range(c(0:420))
plot(xrange,yrange,type='n',xlab="Mean",ylab="Coefficient of Variation")
points(g1.mean,g1.cv,pch=21,col=8)
points(g2.mean,g2.cv,pch=21,col=8)
lines(lowess.g1,col=1,lwd=2,lty=1)
lines(lowess.g2,col=2,lwd=2,lty=1)
abline(h=0)
box()

abline(v=mean.pick,lwd=2,lty=2) 
abline(h=cv.pick,lwd=2,lty=2)
dev.off()

#-------------------------------------------------------------------------------
# Remove Noise & Floor
#-------------------------------------------------------------------------------
# Floor
rrr <- as.matrix(filtered_mat)
rrr[!is.na(rrr) & rrr < mean.pick] <- mean.pick

# Subset groups
HV_temp <- rrr[, grep("HV", colnames(rrr))]
PC_temp <- rrr[, grep("PC", colnames(rrr))]

# Filter rows with real data
HV_temp <- HV_temp[rowSums(HV_temp, na.rm = TRUE) > 0, ]
PC_temp <- PC_temp[rowSums(PC_temp, na.rm = TRUE) > 0, ]

# Get shared rows
shared_rows <- intersect(rownames(HV_temp), rownames(PC_temp))

# CV calc
g1.mean <- rowMeans(HV_temp[shared_rows, ], na.rm = TRUE)
g1.sd <- apply(HV_temp[shared_rows, ], 1, sd, na.rm = TRUE)
g1.cv <- (g1.sd / g1.mean) * 100

g2.mean <- rowMeans(PC_temp[shared_rows, ], na.rm = TRUE)
g2.sd <- apply(PC_temp[shared_rows, ], 1, sd, na.rm = TRUE)
g2.cv <- (g2.sd / g2.mean) * 100

# Filter on mean and CV thresholds
pass.mean <- rowMeans(rrr[shared_rows, ]) > mean.pick
pass.cv <- (g1.cv < cv.pick) & (g2.cv < cv.pick)
keepers <- shared_rows[pass.mean & pass.cv]

# Final data
Final.working.data <- rrr[keepers, ]



#each group will have its own line 
xrange <- range(c(0,300))
yrange <- range(c(0:450))
svg("Post_filter.svg")
plot(xrange,yrange,type='n',xlab="Mean (CyclicLoess(Average CF)",ylab="Coefficient of Variation")
points(g1.mean[keepers],g1.cv[keepers],pch=21,col=1)
points(g2.mean[keepers],g2.cv[keepers],pch=21,col=2)

abline(v=mean.pick,lwd=2,lty=2)
abline(h=cv.pick,lwd=2,lty=2)
# add groups 
abline(h=0)
#legend("topright",c("To ANOVA Test"),col=8,pch=21)
box()
abline(v=mean.pick,lwd=2,lty=2)
abline(h=cv.pick,lwd=2,lty=2)
dev.off()


print("start prediction")

expr_mat <- t(Final.working.data)  
class<-gsub(".*-","",row.names(expr_mat))
response.class<- data.frame(samples=row.names(expr_mat),response=class)
#print(response.class)
rownames(response.class)<- response.class$samples
response.class <- response.class[,-1]
temp <- ifelse(response.class=="HV","1","2")
temp <- as.numeric(temp)
yc_num <- data.frame(Class=factor(temp))

# Xc: samples x genes (as you already create)
Xc <- t(Final.working.data)   # samples × genes
yc <- response.class

# filter: expressed in at least N samples (e.g. 3)
min_samples <- 3
expr_mask <- colSums(Xc > 0) >= min_samples
Xc_filt1 <- Xc[, expr_mask, drop = FALSE]

# compute gene variances (colVars on samples-by-genes)
gene_vars <- colVars(Xc_filt1)
top_n <- 10000
if (ncol(Xc_filt1) > top_n) {
  keep_idx <- order(gene_vars, decreasing = TRUE)[1:top_n]
  Xc_reduced <- Xc_filt1[, keep_idx, drop = FALSE]
} else {
  Xc_reduced <- Xc_filt1
}

# scale once to avoid internal copies later
Xc_scaled <- scale(Xc_reduced)


print("modeling start") 


# Fit full model with max components you want to test
m <- plsda(Xc_scaled, yc, ncomp = 15,cv=1,ncomp.selcrit = "min")
print("before ncomps selection")
summary(m)
# Perform leave-one-out cross-validation




#Distance plot, RMSE and plot with predicted and measured y-values have points for both calibration and test set.
#CV = test set 
svg("RMSE_plot.svg")
plotRMSE(m)
dev.off()

print("reg coeffs")
ccc <- getRegcoeffs(m, ncomp = 9, full = TRUE)

svg("Prediction_Plots.svg")
plotPredictions(m)
dev.off()

# calc

preds <- unlist(m$res$cal$y.pred)
preds <- preds[,9,]
preds <- cbind(yc_num[,1],preds)
roc.2.plot <- roc(preds[,1], preds[,2])
auc.4.roc <- round(auc(preds[,1], preds[,2]),4)
p1 <- ggroc(roc.2.plot, colour = 'black', size = 1) + ggtitle(paste0('ROC Curve for PLSR Prediction (cal), AUC = ', auc.4.roc)) + theme_minimal()
preds.cal <- preds 

# cv
preds <- unlist(m$res$cv$y.pred)
preds <- preds[,9,]
preds <- cbind(yc_num[,1],preds)
write.table(preds,"cv_preds.txt",sep="\t")
roc.2.plot <- roc(preds[,1], preds[,2])
auc.4.roc <- round(auc(preds[,1], preds[,2]),4)
p2 <- ggroc(roc.2.plot, colour = 'black', size = 1) + ggtitle(paste0('ROC Curve for PLSR Prediction (cv), AUC = ', auc.4.roc)) + theme_minimal()

lll <- lm(preds[,2]~preds.cal[,2])
lll.s <- summary(lll)
plot(preds.cal[,2],preds[,2],xlab="PLSR Prediction (cal)",ylab="PLSR Prediction (cv)",pch=19,main=paste(c("Adjusted R-squared = ",round(lll.s[[8]],2)),sep="",collapse=""))
abline(lll,col=1,lwd=2)

svg("PC_vs_HV_classification_model_predictions_plot_v2.svg")
plot(preds.cal[,2],preds[,2],xlab="PLSR Prediction (cal)",ylab="PLSR Prediction (cv)",pch=19,main=paste(c("Adjusted R-squared = ",round(lll.s[[8]],2)),sep="",collapse=""))
abline(lll,col=1,lwd=2)
dev.off()

ggarrange(p1,p2,ncol = 2, nrow = 1)
svg("PC_vs_HV_classification_model_roc_plots.svg",width=14)
ggarrange(p1,p2,ncol = 2, nrow = 1)
dev.off()

vip = vipscores(m, ncomp = 9)

write.csv(vip,file ="vipscore.csv")

print("rerun with vip")
#rerun model with genes vip score >= 1

vip_filt <- vip[vip[,2] >= 1, ]
Xc_vip <- Xc_scaled[, colnames(Xc_scaled) %in% rownames(vip_filt), drop = FALSE]
print(Xc_vip)


# Fit full model with max components you want to test
m <- plsda(Xc_vip, yc, ncomp = 15,cv=1,ncomp.selcrit = "min")
print("after vip filter")
summary(m)

plotRMSE(m)
svg("RMSE_plot_vip_filt.svg")
plotRMSE(m)
dev.off()

print("reg coeffs")
ccc <- getRegcoeffs(m, ncomp = 5, full = TRUE)
#print(ccc)

plotPredictions(m)
svg("Prediction_Plots_vip_filt.svg")
plotPredictions(m)
dev.off()

# calc
preds <- unlist(m$res$cal$y.pred)
preds <- preds[,5,]
preds <- cbind(yc_num[,1],preds)
roc.2.plot <- roc(preds[,1], preds[,2])
auc.4.roc <- round(auc(preds[,1], preds[,2]),4)
p1 <- ggroc(roc.2.plot, colour = 'black', size = 1) + ggtitle(paste0('ROC Curve for PLSR Prediction (cal), AUC = ', auc.4.roc)) + theme_minimal()
preds.cal <- preds 

# cv
preds <- unlist(m$res$cv$y.pred)
preds <- preds[,5,]
preds <- cbind(yc_num[,1],preds)
write.table(preds,"cv_preds.txt",sep="\t")
roc.2.plot <- roc(preds[,1], preds[,2])
auc.4.roc <- round(auc(preds[,1], preds[,2]),4)
p2 <- ggroc(roc.2.plot, colour = 'black', size = 1) + ggtitle(paste0('ROC Curve for PLSR Prediction (cv), AUC = ', auc.4.roc)) + theme_minimal()

lll <- lm(preds[,2]~preds.cal[,2])
lll.s <- summary(lll)
plot(preds.cal[,2],preds[,2],xlab="PLSR Prediction (cal)",ylab="PLSR Prediction (cv)",pch=19,main=paste(c("Adjusted R-squared = ",round(lll.s[[8]],2)),sep="",collapse=""))
abline(lll,col=1,lwd=2)

svg("PC_vs_HV_classification_model_predictions_plot_vip_filt.svg")
plot(preds.cal[,2],preds[,2],xlab="PLSR Prediction (cal)",ylab="PLSR Prediction (cv)",pch=19,main=paste(c("Adjusted R-squared = ",round(lll.s[[8]],2)),sep="",collapse=""))
abline(lll,col=1,lwd=2)
dev.off()

ggarrange(p1,p2,ncol = 2, nrow = 1)
svg("PC_vs_HV_classification_model_roc_plots_vip_filt.svg",width=14)
ggarrange(p1,p2,ncol = 2, nrow = 1)
dev.off()

vip_final = vipscores(m, ncomp = 5)

write.csv(vip_final,file ="vipscore_vip_filt.csv")
