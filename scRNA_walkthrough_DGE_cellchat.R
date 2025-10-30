library(Azimuth)
library(magrittr)
library(kableExtra)
library(Matrix.utils)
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
library(clustree)
library(cowplot)
library(devtools)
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
library(VennDiagram)
library(pheatmap)
library(harmony)
library(Seurat)
library(scDblFinder)
options(object.size=Inf)
theme_set(theme_cowplot())
#-------------------------------
# This file contains the GEX,CSF


#Setwd
setwd("/data/petersonrod/Yoshimi_Akahata/PostCovid_V2/CSF/")

#HV
HAND04_HV <- Read10X_h5("HAND-4_count_filtered_feature_bc_matrix.h5") # HV 
HAND08_HV <- Read10X_h5("HAND-8_count_filtered_feature_bc_matrix.h5") # HV 
HAND20_HV <- Read10X_h5("HAND-20_count_filtered_feature_bc_matrix.h5") # HV 
HAND46_HV <- Read10X_h5("HAND-46_count_filtered_feature_bc_matrix.h5") # HV 
HAND50_HV <- Read10X_h5("HAND-50_count_filtered_feature_bc_matrix.h5") # HV 
HAND52_HV <- Read10X_h5("HAND-52_count_filtered_feature_bc_matrix.h5") # HV 
HAND88_HV <- Read10X_h5("HAND-88_count_filtered_feature_bc_matrix.h5") # HV 
HAND98_HV <- Read10X_h5("HAND98_count_filtered_feature_bc_matrix.h5") # HV 
HAND100_HV <- Read10X_h5("HAND100_count_filtered_feature_bc_matrix.h5") # HV 
HAND102_HV <- Read10X_h5("HAND102_count_filtered_feature_bc_matrix.h5") # HV 

### PC

YA66_PC  <- Read10X_h5("YA66_count_filtered_feature_bc_matrix.h5") # PC 
YA68_PC <- Read10X_h5("YA-68_count_filtered_feature_bc_matrix.h5") # PC 
YA70_PC <- Read10X_h5("YA-70_count_filtered_feature_bc_matrix.h5") # PC
YA72_PC <- Read10X_h5("YA-72_count_filtered_feature_bc_matrix.h5") # PC
YA74_PC <- Read10X_h5("YA-74_count_filtered_feature_bc_matrix.h5") # PC
YA76_PC <- Read10X_h5("YA-76_count_filtered_feature_bc_matrix.h5") # PC
YA78_PC  <- Read10X_h5("YA-78_count_filtered_feature_bc_matrix.h5") # PC
YA80_PC <- Read10X_h5("YA-80_count_filtered_feature_bc_matrix.h5") # PC
YA82_PC <- Read10X_h5("YA82_count_filtered_feature_bc_matrix.h5") # PC
YA84_PC <- Read10X_h5("YA84_count_filtered_feature_bc_matrix.h5") # PC
YA88_PC <- Read10X_h5("YA88_count_filtered_feature_bc_matrix.h5") # PC
YA90_PC <- Read10X_h5("YA90_count_filtered_feature_bc_matrix.h5") # PC
YA92_PC <- Read10X_h5("YA92_count_filtered_feature_bc_matrix.h5") # PC
YA94_PC <- Read10X_h5("YA94_count_filtered_feature_bc_matrix.h5") # PC
YA96_PC <- Read10X_h5("YA96_count_filtered_feature_bc_matrix.h5") # PC
YA100_PC <- Read10X_h5("YA100_count_filtered_feature_bc_matrix.h5") # PC
YA102_PC <- Read10X_h5("YA102_count_filtered_feature_bc_matrix.h5") # PC
YA104_PC <- Read10X_h5("YA104_count_filtered_feature_bc_matrix.h5") # PC
YA106_PC <- Read10X_h5("YA106_count_filtered_feature_bc_matrix.h5") # PC
YA110_PC <- Read10X_h5("YA110_count_filtered_feature_bc_matrix.h5") # PC
#------------------------------------------------------------------------------
# cast as seurat objects
#------------------------------------------------------------------------------
#setwd("/data/petersonrod/Yoshimi_Akahata/HV_PC_CSF_2024/")


#HV
HAND04_HV <- CreateSeuratObject(counts = HAND04_HV, project = "HAND04_HV", min.cells = 3, min.features = 200)
HAND08_HV <- CreateSeuratObject(counts = HAND08_HV, project = "HAND08_HV", min.cells = 3, min.features = 200)
HAND20_HV <- CreateSeuratObject(counts = HAND20_HV, project = "HAND20_HV", min.cells = 3, min.features = 200)
HAND46_HV <- CreateSeuratObject(counts = HAND46_HV, project = "HAND46_HV", min.cells = 3, min.features = 200)
HAND50_HV <- CreateSeuratObject(counts = HAND50_HV, project = "HAND50_HV", min.cells = 3, min.features = 200)
HAND52_HV <- CreateSeuratObject(counts = HAND52_HV, project = "HAND52_HV", min.cells = 3, min.features = 200)
HAND88_HV <- CreateSeuratObject(counts = HAND88_HV, project = "HAND88_HV", min.cells = 3, min.features = 200)
HAND98_HV <- CreateSeuratObject(counts = HAND98_HV, project = "HAND98_HV", min.cells = 3, min.features = 200)
HAND100_HV <- CreateSeuratObject(counts = HAND100_HV, project = "HAND100_HV", min.cells = 3, min.features = 200)
HAND102_HV <- CreateSeuratObject(counts = HAND102_HV, project = "HAND102_HV", min.cells = 3, min.features = 200)

### PC
YA66_PC <- CreateSeuratObject(counts = YA66_PC, project = "YA66_PC", min.cells = 3, min.features = 200)
YA68_PC <- CreateSeuratObject(counts = YA68_PC, project = "YA68_PC", min.cells = 3, min.features = 200)
YA70_PC <- CreateSeuratObject(counts = YA70_PC, project = "YA70_PC", min.cells = 3, min.features = 200)
YA72_PC <- CreateSeuratObject(counts = YA72_PC, project = "YA72_PC", min.cells = 3, min.features = 200)
YA74_PC <- CreateSeuratObject(counts = YA74_PC, project = "YA74_PC", min.cells = 3, min.features = 200)
YA76_PC <- CreateSeuratObject(counts = YA76_PC, project = "YA76_PC", min.cells = 3, min.features = 200)
YA78_PC <- CreateSeuratObject(counts = YA78_PC, project = "YA78_PC", min.cells = 3, min.features = 200)
YA80_PC <- CreateSeuratObject(counts = YA80_PC, project = "YA80_PC", min.cells = 3, min.features = 200)
YA82_PC <- CreateSeuratObject(counts = YA82_PC, project = "YA82_PC", min.cells = 3, min.features = 200)
YA84_PC <- CreateSeuratObject(counts = YA84_PC, project = "YA84_PC", min.cells = 3, min.features = 200)
YA88_PC <- CreateSeuratObject(counts = YA88_PC, project = "YA88_PC", min.cells = 3, min.features = 200)
YA90_PC <- CreateSeuratObject(counts = YA90_PC, project = "YA90_PC", min.cells = 3, min.features = 200)
YA92_PC <- CreateSeuratObject(counts = YA92_PC, project = "YA92_PC", min.cells = 3, min.features = 200)
YA94_PC <- CreateSeuratObject(counts = YA94_PC, project = "YA94_PC", min.cells = 3, min.features = 200)
YA96_PC <- CreateSeuratObject(counts = YA96_PC, project = "YA96_PC", min.cells = 3, min.features = 200)
YA100_PC <- CreateSeuratObject(counts = YA100_PC, project = "YA100_PC", min.cells = 3, min.features = 200)
YA102_PC <- CreateSeuratObject(counts = YA102_PC, project = "YA102_PC", min.cells = 3, min.features = 200)
YA104_PC <- CreateSeuratObject(counts = YA104_PC, project = "YA104_PC", min.cells = 3, min.features = 200)
YA106_PC <- CreateSeuratObject(counts = YA106_PC, project = "YA106_PC", min.cells = 3, min.features = 200)
YA110_PC <- CreateSeuratObject(counts = YA110_PC, project = "YA110_PC", min.cells = 3, min.features = 200)


#------------------------------------------------------------------------------
# calculate cell stats
#------------------------------------------------------------------------------
#hv
HAND04_HV <- PercentageFeatureSet(HAND04_HV, pattern = "^MT-", col.name = "percent.mt")
HAND08_HV <- PercentageFeatureSet(HAND08_HV, pattern = "^MT-", col.name = "percent.mt")
HAND20_HV <- PercentageFeatureSet(HAND20_HV, pattern = "^MT-", col.name = "percent.mt")
HAND46_HV <- PercentageFeatureSet(HAND46_HV, pattern = "^MT-", col.name = "percent.mt")
HAND50_HV <- PercentageFeatureSet(HAND50_HV, pattern = "^MT-", col.name = "percent.mt")
HAND52_HV <- PercentageFeatureSet(HAND52_HV, pattern = "^MT-", col.name = "percent.mt")
HAND88_HV <- PercentageFeatureSet(HAND88_HV, pattern = "^MT-", col.name = "percent.mt")
HAND98_HV <- PercentageFeatureSet(HAND98_HV, pattern = "^MT-", col.name = "percent.mt")
HAND100_HV <- PercentageFeatureSet(HAND100_HV, pattern = "^MT-", col.name = "percent.mt")
HAND102_HV <- PercentageFeatureSet(HAND102_HV, pattern = "^MT-", col.name = "percent.mt")


###PC 
YA66_PC <- PercentageFeatureSet(YA66_PC, pattern = "^MT-", col.name = "percent.mt")
YA68_PC <- PercentageFeatureSet(YA68_PC, pattern = "^MT-", col.name = "percent.mt")
YA70_PC <- PercentageFeatureSet(YA70_PC, pattern = "^MT-", col.name = "percent.mt")
YA72_PC <- PercentageFeatureSet(YA72_PC, pattern = "^MT-", col.name = "percent.mt")
YA74_PC <- PercentageFeatureSet(YA74_PC, pattern = "^MT-", col.name = "percent.mt")
YA76_PC <- PercentageFeatureSet(YA76_PC, pattern = "^MT-", col.name = "percent.mt")
YA78_PC <- PercentageFeatureSet(YA78_PC, pattern = "^MT-", col.name = "percent.mt")
YA80_PC <- PercentageFeatureSet(YA80_PC, pattern = "^MT-", col.name = "percent.mt")
YA82_PC <- PercentageFeatureSet(YA82_PC, pattern = "^MT-", col.name = "percent.mt")
YA84_PC <- PercentageFeatureSet(YA84_PC, pattern = "^MT-", col.name = "percent.mt")
YA88_PC <- PercentageFeatureSet(YA88_PC, pattern = "^MT-", col.name = "percent.mt")
YA90_PC <- PercentageFeatureSet(YA90_PC, pattern = "^MT-", col.name = "percent.mt")
YA92_PC <- PercentageFeatureSet(YA92_PC, pattern = "^MT-", col.name = "percent.mt")
YA94_PC <- PercentageFeatureSet(YA94_PC, pattern = "^MT-", col.name = "percent.mt")
YA96_PC <- PercentageFeatureSet(YA96_PC, pattern = "^MT-", col.name = "percent.mt")
YA100_PC <- PercentageFeatureSet(YA100_PC, pattern = "^MT-", col.name = "percent.mt")
YA102_PC <- PercentageFeatureSet(YA102_PC, pattern = "^MT-", col.name = "percent.mt")
YA104_PC <- PercentageFeatureSet(YA104_PC, pattern = "^MT-", col.name = "percent.mt")
YA106_PC <- PercentageFeatureSet(YA106_PC, pattern = "^MT-", col.name = "percent.mt")
YA110_PC <- PercentageFeatureSet(YA110_PC, pattern = "^MT-", col.name = "percent.mt")


#------------------------------------------------------------------------------
# Characterize Number of Cells
#------------------------------------------------------------------------------

temp <-c(dim(HAND04_HV)[2],dim(HAND08_HV)[2],dim(HAND20_HV)[2],dim(HAND46_HV)[2],dim(HAND50_HV)[2],dim(HAND52_HV)[2],dim(HAND88_HV)[2],dim(HAND98_HV)[2],dim(HAND100_HV)[2],dim(HAND102_HV)[2],dim(YA66_PC)[2],dim(YA68_PC)[2],dim(YA70_PC)[2],dim(YA72_PC)[2],dim(YA74_PC)[2],dim(YA76_PC)[2],dim(YA78_PC)[2],dim(YA80_PC)[2],dim(YA82_PC)[2],dim(YA84_PC)[2],dim(YA88_PC)[2],dim(YA90_PC)[2],dim(YA92_PC)[2],dim(YA94_PC)[2],dim(YA96_PC)[2],dim(YA100_PC)[2],dim(YA102_PC)[2],dim(YA104_PC)[2],dim(YA106_PC)[2],dim(YA110_PC)[2])
names(temp) <- c("HAND04_HV","HAND08_HV","HAND20_HV","HAND46_HV","HAND50_HV","HAND52_HV","HAND88_HV","HAND98_HV","HAND100_HV","HAND102_HV","YA66_PC","YA68_PC","YA70_PC","YA72_PC","YA74_PC","YA76_PC","YA78_PC","YA80_PC","YA82_PC","YA84_PC","YA88_PC","YA90_PC","YA92_PC","YA94_PC","YA96_PC","YA100_PC","YA102_PC","YA104_PC","YA106_PC","YA110_PC")
barplot(temp,col=c(rep(3,10),rep(2,20)),las=2,ylab="Number of Cells")
abline(h=0)

svg("1_Bar_Plot_Number_of_Cells_Per_Sample.svg")
barplot(temp,col=c(rep(3,10),rep(2,20)),las=2,ylab="Number of Cells")
abline(h=0)
dev.off()

#------------------------------------------------------------------------------
# Remove Erythrocytes
#------------------------------------------------------------------------------

bm.counts.HAND04_HV <- as.matrix(GetAssayData(HAND04_HV, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.HAND04_HV <- apply(bm.counts.HAND04_HV, 2, max) > 0
bm.counts.HAND04_HV <- names(bm.counts.HAND04_HV)[bm.counts.HAND04_HV == TRUE]

bm.counts.HAND08_HV <- as.matrix(GetAssayData(HAND08_HV, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.HAND08_HV <- apply(bm.counts.HAND08_HV, 2, max) > 0
bm.counts.HAND08_HV <- names(bm.counts.HAND08_HV)[bm.counts.HAND08_HV == TRUE]

bm.counts.HAND20_HV <- as.matrix(GetAssayData(HAND20_HV, layer = "counts"))[c("HBB"), ]
bm.counts.HAND20_HV <- bm.counts.HAND20_HV > 0
bm.counts.HAND20_HV <- names(bm.counts.HAND20_HV)[bm.counts.HAND20_HV == TRUE]

bm.counts.HAND46_HV <- as.matrix(GetAssayData(HAND46_HV, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.HAND46_HV <- apply(bm.counts.HAND46_HV, 2, max) > 0
bm.counts.HAND46_HV <- names(bm.counts.HAND46_HV)[bm.counts.HAND46_HV == TRUE]

bm.counts.HAND50_HV <- as.matrix(GetAssayData(HAND50_HV, layer = "counts"))[c("HBB"), ]
bm.counts.HAND50_HV <- bm.counts.HAND50_HV > 0
bm.counts.HAND50_HV <- names(bm.counts.HAND50_HV)[bm.counts.HAND50_HV == TRUE]

bm.counts.HAND52_HV <- as.matrix(GetAssayData(HAND52_HV, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.HAND52_HV <- apply(bm.counts.HAND52_HV, 2, max) > 0
bm.counts.HAND52_HV <- names(bm.counts.HAND52_HV)[bm.counts.HAND52_HV == TRUE]

# bm.counts.HAND88_HV <- as.matrix(GetAssayData(HAND88_HV, layer = "counts"))[c("HBB"), ]
# bm.counts.HAND88_HV <- bm.counts.HAND88_HV > 0
# bm.counts.HAND88_HV <- names(bm.counts.HAND88_HV)[bm.counts.HAND88_HV == TRUE]
bm.counts.HAND88_HV <- 0

bm.counts.HAND98_HV <- as.matrix(GetAssayData(HAND98_HV, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.HAND98_HV <- apply(bm.counts.HAND98_HV, 2, max) > 0
bm.counts.HAND98_HV <- names(bm.counts.HAND98_HV)[bm.counts.HAND98_HV == TRUE]

bm.counts.HAND100_HV <- as.matrix(GetAssayData(HAND100_HV, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.HAND100_HV <- apply(bm.counts.HAND100_HV, 2, max) > 0
bm.counts.HAND100_HV <- names(bm.counts.HAND100_HV)[bm.counts.HAND100_HV == TRUE]

bm.counts.HAND102_HV <- as.matrix(GetAssayData(HAND102_HV, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.HAND102_HV <- apply(bm.counts.HAND102_HV, 2, max) > 0
bm.counts.HAND102_HV <- names(bm.counts.HAND102_HV)[bm.counts.HAND102_HV == TRUE]



bm.counts.YA66_PC <- as.matrix(GetAssayData(YA66_PC, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.YA66_PC <- apply(bm.counts.YA66_PC, 2, max) > 0
bm.counts.YA66_PC <- names(bm.counts.YA66_PC)[bm.counts.YA66_PC == TRUE]

bm.counts.YA68_PC <- as.matrix(GetAssayData(YA68_PC, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.YA68_PC <- apply(bm.counts.YA68_PC, 2, max) > 0
bm.counts.YA68_PC <- names(bm.counts.YA68_PC)[bm.counts.YA68_PC == TRUE]

bm.counts.YA70_PC <- as.matrix(GetAssayData(YA70_PC, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.YA70_PC <- apply(bm.counts.YA70_PC, 2, max) > 0
bm.counts.YA70_PC <- names(bm.counts.YA70_PC)[bm.counts.YA70_PC == TRUE]

bm.counts.YA72_PC <- as.matrix(GetAssayData(YA72_PC, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.YA72_PC <- apply(bm.counts.YA72_PC, 2, max) > 0
bm.counts.YA72_PC <- names(bm.counts.YA72_PC)[bm.counts.YA72_PC == TRUE]

bm.counts.YA74_PC <- as.matrix(GetAssayData(YA74_PC, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.YA74_PC <- apply(bm.counts.YA74_PC, 2, max) > 0
bm.counts.YA74_PC <- names(bm.counts.YA74_PC)[bm.counts.YA74_PC == TRUE]

bm.counts.YA76_PC <- as.matrix(GetAssayData(YA76_PC, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.YA76_PC <- apply(bm.counts.YA76_PC, 2, max) > 0
bm.counts.YA76_PC <- names(bm.counts.YA76_PC)[bm.counts.YA76_PC == TRUE]

bm.counts.YA78_PC <- as.matrix(GetAssayData(YA78_PC, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.YA78_PC <- apply(bm.counts.YA78_PC, 2, max) > 0
bm.counts.YA78_PC <- names(bm.counts.YA78_PC)[bm.counts.YA78_PC == TRUE]

# bm.counts.YA80_PC <- as.matrix(GetAssayData(YA80_PC, layer = "counts"))[c("HBB"), ]
# bm.counts.YA80_PC <- bm.counts.YA80_PC > 0
# bm.counts.YA80_PC <- names(bm.counts.YA80_PC)[bm.counts.YA80_PC == TRUE]
bm.counts.YA80_PC <- 0



bm.counts.YA82_PC <- as.matrix(GetAssayData(YA82_PC, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.YA82_PC <- apply(bm.counts.YA82_PC, 2, max) > 0
bm.counts.YA82_PC <- names(bm.counts.YA82_PC)[bm.counts.YA82_PC == TRUE]

bm.counts.YA84_PC <- as.matrix(GetAssayData(YA84_PC, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.YA84_PC <- apply(bm.counts.YA84_PC, 2, max) > 0
bm.counts.YA84_PC <- names(bm.counts.YA84_PC)[bm.counts.YA84_PC == TRUE]

bm.counts.YA88_PC <- as.matrix(GetAssayData(YA88_PC, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.YA88_PC <- apply(bm.counts.YA88_PC, 2, max) > 0
bm.counts.YA88_PC <- names(bm.counts.YA88_PC)[bm.counts.YA88_PC == TRUE]

# bm.counts.YA90_PC <- as.matrix(GetAssayData(YA90_PC, layer = "counts"))[c("HBB"), ]
# bm.counts.YA90_PC <- bm.counts.YA90_PC > 0
# bm.counts.YA90_PC <- names(bm.counts.YA90_PC)[bm.counts.YA90_PC == TRUE]
bm.counts.YA90_PC <- 0

# bm.counts.YA92_PC <- as.matrix(GetAssayData(YA92_PC, layer = "counts"))[c("HBB"), ]
# bm.counts.YA92_PC <- bm.counts.YA92_PC> 0
# bm.counts.YA92_PC <- names(bm.counts.YA92_PC)[bm.counts.YA92_PC == TRUE]
bm.counts.YA92_PC <- 0

# bm.counts.YA94_PC <- as.matrix(GetAssayData(YA94_PC, layer = "counts"))[c("HBB"), ]
# bm.counts.YA94_PC <- apply(bm.counts.YA94_PC, 2, max) > 0
# bm.counts.YA94_PC <- names(bm.counts.YA94_PC)[bm.counts.YA94_PC == TRUE]
bm.counts.YA94_PC <- 0

bm.counts.YA96_PC <- as.matrix(GetAssayData(YA96_PC, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.YA96_PC <- apply(bm.counts.YA96_PC, 2, max) > 0
bm.counts.YA96_PC <- names(bm.counts.YA96_PC)[bm.counts.YA96_PC == TRUE]

bm.counts.YA100_PC <- as.matrix(GetAssayData(YA100_PC, layer = "counts"))[c("HBB"), ]
bm.counts.YA100_PC <- bm.counts.YA100_PC > 0
bm.counts.YA100_PC <- names(bm.counts.YA100_PC)[bm.counts.YA100_PC == TRUE]

bm.counts.YA102_PC <- as.matrix(GetAssayData(YA102_PC, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.YA102_PC <- apply(bm.counts.YA102_PC, 2, max) > 0
bm.counts.YA102_PC <- names(bm.counts.YA102_PC)[bm.counts.YA102_PC == TRUE]

bm.counts.YA104_PC <- as.matrix(GetAssayData(YA104_PC, layer = "counts"))[c("HBB", "HBA1", "HBA2"), ]
bm.counts.YA104_PC <- apply(bm.counts.YA104_PC, 2, max) > 0
bm.counts.YA104_PC <- names(bm.counts.YA104_PC)[bm.counts.YA104_PC == TRUE]

bm.counts.YA106_PC <- as.matrix(GetAssayData(YA106_PC, layer = "counts"))[c("HBB"), ]
bm.counts.YA106_PC <- bm.counts.YA106_PC> 0
bm.counts.YA106_PC <- names(bm.counts.YA106_PC)[bm.counts.YA106_PC == TRUE]

bm.counts.YA110_PC <- as.matrix(GetAssayData(YA110_PC, layer = "counts"))[c("HBB"), ]
bm.counts.YA110_PC <- bm.counts.YA110_PC> 0
bm.counts.YA110_PC <- names(bm.counts.YA110_PC)[bm.counts.YA110_PC == TRUE]




temp<-c(length(bm.counts.HAND04_HV),length(bm.counts.HAND08_HV),length(bm.counts.HAND20_HV),length(bm.counts.HAND46_HV),length(bm.counts.HAND50_HV),length(bm.counts.HAND52_HV),length(bm.counts.HAND88_HV),length(bm.counts.HAND98_HV),length(bm.counts.HAND100_HV),length(bm.counts.HAND102_HV),length(bm.counts.YA66_PC),length(bm.counts.YA68_PC),length(bm.counts.YA70_PC),length(bm.counts.YA72_PC),length(bm.counts.YA74_PC),length(bm.counts.YA76_PC),length(bm.counts.YA78_PC),length(bm.counts.YA80_PC),length(bm.counts.YA82_PC),length(bm.counts.YA84_PC),length(bm.counts.YA88_PC),length(bm.counts.YA90_PC),length(bm.counts.YA92_PC),length(bm.counts.YA94_PC),length(bm.counts.YA96_PC),length(bm.counts.YA100_PC),length(bm.counts.YA102_PC),length(bm.counts.YA104_PC),length(bm.counts.YA106_PC),length(bm.counts.YA110_PC))
names(temp) <-c("HAND04_HV","HAND08_HV","HAND20_HV","HAND46_HV","HAND50_HV","HAND52_HV","HAND88_HV","HAND98_HV","HAND100_HV","HAND102_HV","YA66_PC","YA68_PC","YA70_PC","YA72_PC","YA74_PC","YA76_PC","YA78_PC","YA80_PC","YA82_PC","YA84_PC","YA88_PC","YA90_PC","YA92_PC","YA94_PC","YA96_PC","YA100_PC","YA102_PC","YA104_PC","YA106_PC","YA110_PC")
barplot(temp,col=c(rep(3,10),rep(2,20)),las=2,ylab="Number of Erythrocytes")
abline(h=0)

svg("2_Bar_Plot_Number_of_Erythrocytes_Per_Sample.svg")
barplot(temp,col=c(rep(3,10),rep(2,20)),las=2,ylab="Number of Erythrocytes")
abline(h=0)
dev.off()

HAND04_HV <- HAND04_HV[, setdiff(colnames(HAND04_HV), bm.counts.HAND04_HV)]
HAND08_HV <- HAND08_HV[, setdiff(colnames(HAND08_HV), bm.counts.HAND08_HV)]
HAND20_HV <- HAND20_HV[, setdiff(colnames(HAND20_HV), bm.counts.HAND20_HV)]
HAND46_HV <- HAND46_HV[, setdiff(colnames(HAND46_HV), bm.counts.HAND46_HV)]
HAND50_HV <- HAND50_HV[, setdiff(colnames(HAND50_HV), bm.counts.HAND50_HV)]
HAND52_HV <- HAND52_HV[, setdiff(colnames(HAND52_HV), bm.counts.HAND52_HV)]
HAND88_HV <- HAND88_HV[, setdiff(colnames(HAND88_HV), bm.counts.HAND88_HV)]
HAND98_HV <- HAND98_HV[, setdiff(colnames(HAND98_HV), bm.counts.HAND98_HV)]
HAND100_HV <- HAND100_HV[, setdiff(colnames(HAND100_HV), bm.counts.HAND100_HV)]
HAND102_HV <- HAND102_HV[, setdiff(colnames(HAND102_HV), bm.counts.HAND102_HV)]

YA66_PC <- YA66_PC[, setdiff(colnames(YA66_PC), bm.counts.YA66_PC)]
YA68_PC <- YA68_PC[, setdiff(colnames(YA68_PC), bm.counts.YA68_PC)]
YA70_PC <- YA70_PC[, setdiff(colnames(YA70_PC), bm.counts.YA70_PC)]
YA72_PC <- YA72_PC[, setdiff(colnames(YA72_PC), bm.counts.YA72_PC)]
YA74_PC <- YA74_PC[, setdiff(colnames(YA74_PC), bm.counts.YA74_PC)]
YA76_PC <- YA76_PC[, setdiff(colnames(YA76_PC), bm.counts.YA76_PC)]
YA78_PC <- YA78_PC[, setdiff(colnames(YA78_PC), bm.counts.YA78_PC)]
YA80_PC <- YA80_PC[, setdiff(colnames(YA80_PC), bm.counts.YA80_PC)]
YA82_PC <- YA82_PC[, setdiff(colnames(YA82_PC), bm.counts.YA82_PC)]
YA84_PC <- YA84_PC[, setdiff(colnames(YA84_PC), bm.counts.YA84_PC)]
YA88_PC <- YA88_PC[, setdiff(colnames(YA88_PC), bm.counts.YA88_PC)]
YA90_PC <- YA90_PC[, setdiff(colnames(YA90_PC), bm.counts.YA90_PC)]
YA92_PC <- YA92_PC[, setdiff(colnames(YA92_PC), bm.counts.YA92_PC)]
YA94_PC <- YA94_PC[, setdiff(colnames(YA94_PC), bm.counts.YA94_PC)]
YA96_PC <- YA96_PC[, setdiff(colnames(YA96_PC), bm.counts.YA96_PC)]
YA100_PC <- YA100_PC[, setdiff(colnames(YA100_PC), bm.counts.YA100_PC)]
YA102_PC <- YA102_PC[, setdiff(colnames(YA102_PC), bm.counts.YA102_PC)]
YA104_PC <- YA104_PC[, setdiff(colnames(YA104_PC), bm.counts.YA104_PC)]
YA106_PC <- YA106_PC[, setdiff(colnames(YA106_PC), bm.counts.YA106_PC)]
YA110_PC <- YA110_PC[, setdiff(colnames(YA110_PC), bm.counts.YA110_PC)]


temp <- c(dim(HAND04_HV)[2],dim(HAND08_HV)[2],dim(HAND20_HV)[2],dim(HAND46_HV)[2],dim(HAND50_HV)[2],dim(HAND52_HV)[2],dim(HAND88_HV)[2],dim(HAND98_HV)[2],dim(HAND100_HV)[2],dim(HAND102_HV)[2],dim(YA66_PC)[2],dim(YA68_PC)[2],dim(YA70_PC)[2],dim(YA72_PC)[2],dim(YA74_PC)[2],dim(YA76_PC)[2],dim(YA78_PC)[2],dim(YA80_PC)[2],dim(YA82_PC)[2],dim(YA84_PC)[2],dim(YA88_PC)[2],dim(YA90_PC)[2],dim(YA92_PC)[2],dim(YA94_PC)[2],dim(YA96_PC)[2],dim(YA100_PC)[2],dim(YA102_PC)[2],dim(YA104_PC)[2],dim(YA106_PC)[2],dim(YA110_PC)[2])


names(temp) <- c("HAND04_HV","HAND08_HV","HAND20_HV","HAND46_HV","HAND50_HV","HAND52_HV","HAND88_HV","HAND98_HV","HAND100_HV","HAND102_HV","YA66_PC","YA68_PC","YA70_PC","YA72_PC","YA74_PC","YA76_PC","YA78_PC","YA80_PC","YA82_PC","YA84_PC","YA88_PC","YA90_PC","YA92_PC","YA94_PC","YA96_PC","YA100_PC","YA102_PC","YA104_PC","YA106_PC","YA110_PC")
barplot(temp,col=c(rep(3,10),rep(2,20)),las=2,ylab="Number of Cells")
abline(h=0)

svg("3_Bar_Plot_Number_of_Non_Erythrocyte_Cells_Per_Sample.svg")
barplot(temp,col=c(rep(3,10),rep(2,20)),las=2,ylab="Number of Non-Erythrocyte Cells")
abline(h=0)
dev.off()

#------------------------------------------------------------------------------

# Remove Erythrocyte Markers

#------------------------------------------------------------------------------
hb_genes <- c("HBB", "HBA1", "HBA2")
sample_names <- c("HAND04_HV", "HAND08_HV", "HAND20_HV", "HAND46_HV", "HAND50_HV",
  "HAND52_HV", "HAND88_HV", "HAND98_HV", "HAND100_HV", "HAND102_HV",
  "YA66_PC", "YA68_PC", "YA70_PC", "YA72_PC", "YA74_PC", "YA76_PC",
  "YA78_PC", "YA80_PC", "YA82_PC", "YA84_PC", "YA88_PC", "YA90_PC",
  "YA92_PC", "YA94_PC", "YA96_PC", "YA100_PC", "YA102_PC", "YA104_PC",
  "YA106_PC", "YA110_PC")
for (sample in sample_names) {
  obj <- get(sample)
  print(sample)
  genes_to_keep <- setdiff(rownames(obj), intersect(rownames(obj), hb_genes))
  obj <- obj[genes_to_keep, ]
  assign(sample, obj)
}



#------------------------------------------------------------------------------
# combine seurat objects
# https://satijalab.org/seurat/articles/merge_vignette.html
#------------------------------------------------------------------------------

combined <- merge(HAND04_HV,y=c(HAND08_HV,HAND20_HV,HAND46_HV,HAND50_HV,HAND52_HV,HAND88_HV,HAND98_HV,HAND100_HV,HAND102_HV,YA66_PC,YA68_PC,YA70_PC,YA72_PC,YA74_PC,YA76_PC,YA78_PC,YA80_PC,YA82_PC,YA84_PC,YA88_PC,YA90_PC,YA92_PC,YA94_PC,YA96_PC,YA100_PC,YA102_PC,YA104_PC,YA106_PC,YA110_PC),add.cell.ids=c("HAND04_HV", "HAND08_HV", "HAND20_HV", "HAND46_HV", "HAND50_HV","HAND52_HV", "HAND88_HV", "HAND98_HV", "HAND100_HV", "HAND102_HV","YA66_PC", "YA68_PC", "YA70_PC", "YA72_PC", "YA74_PC", "YA76_PC","YA78_PC","YA80_PC","YA82_PC", "YA84_PC", "YA88_PC", "YA90_PC","YA92_PC","YA94_PC", "YA96_PC", "YA100_PC", "YA102_PC", "YA104_PC","YA106_PC","YA110_PC"),project="gex")



library(dplyr)

temp <- combined@meta.data$orig.ident

temp <- if_else(grepl("^HAND", temp), "HV",
                if_else(grepl("^YA", temp), "PC", temp))

combined@meta.data$class <- temp


my_levels <- c("HAND04_HV","HAND08_HV","HAND20_HV","HAND46_HV","HAND50_HV","HAND52_HV","HAND88_HV","HAND98_HV","HAND100_HV","HAND102_HV","YA66_PC","YA68_PC","YA70_PC","YA72_PC","YA74_PC","YA76_PC","YA78_PC","YA80_PC","YA82_PC","YA84_PC","YA88_PC","YA90_PC","YA92_PC","YA94_PC","YA96_PC","YA100_PC","YA102_PC","YA104_PC","YA106_PC","YA110_PC")
combined@meta.data$orig.ident <- factor(x=combined@meta.data$orig.ident, levels=my_levels)

my_levels <- c("HV","PC")
combined@meta.data$class <- factor(x=combined@meta.data$class, levels=my_levels)



#
#------------------------------------------------------------------------------
# inspect
#------------------------------------------------------------------------------

# percent mt
### shows if there is any with a high % of dying cells 
VlnPlot(combined, features = "percent.mt",pt.size=0,group.by="orig.ident",split.by="class",cols=c("green","red"))

svg("4_Violin_Plot_Percent_MT.svg")
VlnPlot(combined, features = "percent.mt",pt.size=0,group.by="orig.ident",split.by="class",cols=c("green","red"))
dev.off()


# density inspection - percent MT

plot(density(as.numeric(combined@meta.data$percent.mt)),main="percent.mt")
abline(v=(mean(as.numeric(combined@meta.data$percent.mt))+(2*sd(as.numeric(combined@meta.data$percent.mt)))),lty=2)
mean1 <- (mean(as.numeric(combined@meta.data$percent.mt))+(2*sd(as.numeric(combined@meta.data$percent.mt))))
mean1

svg("5_Density_Plot_Percent_MT.svg")
plot(density(as.numeric(combined@meta.data$percent.mt)),main="percent.mt")
abline(v=(mean(as.numeric(combined@meta.data$percent.mt))+(2*sd(as.numeric(combined@meta.data$percent.mt)))),lty=2)
mean1 <- (mean(as.numeric(combined@meta.data$percent.mt))+(2*sd(as.numeric(combined@meta.data$percent.mt))))
dev.off()

# xy plot - counts vs num features

FeatureScatter(combined, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by="class",cols=c("green","red"))

svg("6_XY_Plot_Counts_vs_Features.svg")
FeatureScatter(combined, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by="class",cols=c("green","red"))
dev.off()

# density inspection - counts

plot(density(as.numeric(combined@meta.data$nCount_RNA)),main="nCount_RNA")
abline(v=(mean(as.numeric(combined@meta.data$nCount_RNA))+(2*sd(as.numeric(combined@meta.data$nCount_RNA)))),lty=2)
abline(v=400,lty=2)
mean2 <- (mean(as.numeric(combined@meta.data$nCount_RNA))+(2*sd(as.numeric(combined@meta.data$nCount_RNA))))

mean2

svg("7_Density_Plot_nCount_RNA.svg")
plot(density(as.numeric(combined@meta.data$nCount_RNA)),main="nCount_RNA")
abline(v=(mean(as.numeric(combined@meta.data$nCount_RNA))+(2*sd(as.numeric(combined@meta.data$nCount_RNA)))),lty=2)
abline(v=400,lty=2)
mean2 <- (mean(as.numeric(combined@meta.data$nCount_RNA))+(2*sd(as.numeric(combined@meta.data$nCount_RNA))))
dev.off()

# density inspection - features

plot(density(as.numeric(combined@meta.data$nFeature_RNA)),main="nFeature_RNA")
abline(v=(mean(as.numeric(combined@meta.data$nFeature_RNA))+(2*sd(as.numeric(combined@meta.data$nFeature_RNA)))),lty=2)
abline(v=200,lty=2)
mean3 <- (mean(as.numeric(combined@meta.data$nFeature_RNA))+(2*sd(as.numeric(combined@meta.data$nFeature_RNA))))
mean3

svg("8_Density_Plot_nFeature_RNA.svg")
plot(density(as.numeric(combined@meta.data$nFeature_RNA)),main="nFeature_RNA")
abline(v=(mean(as.numeric(combined@meta.data$nFeature_RNA))+(2*sd(as.numeric(combined@meta.data$nFeature_RNA)))),lty=2)
abline(v=200,lty=2)
mean3 <- (mean(as.numeric(combined@meta.data$nFeature_RNA))+(2*sd(as.numeric(combined@meta.data$nFeature_RNA))))
dev.off()

# xy plot - counts vs num features

p <- FeatureScatter(combined, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by="class",cols=c("green","red"))
p <- p + geom_vline(xintercept=mean2,color="black",linetype=2)
p <- p + geom_hline(yintercept=mean3,color="black",linetype=2)
p <- p + geom_vline(xintercept=400,color="black",linetype=2)
p <- p + geom_hline(yintercept=200,color="black",linetype=2)
p

svg("9_XY_Plot_Counts_vs_Features_with_Thresholds.svg")
print(p)
dev.off()
#------------------------------------------------------------------------------

# Apply Filtering

#------------------------------------------------------------------------------

combined <- subset(combined, subset = nCount_RNA > 400 & nFeature_RNA > 200 & nCount_RNA < mean2 & nFeature_RNA < mean3 & percent.mt < mean1)

temp <- rownames(combined)
temp <- grep("^MT-",temp)
combined <- combined[-c(temp),]

#------------------------------------------------------------------------------
# Spot Insepct Post Filter
#------------------------------------------------------------------------------

# xy plot - counts vs num features

p <- FeatureScatter(combined, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by="class",cols=c("green","red"))
p <- p + geom_vline(xintercept=mean2,color="black",linetype=2)
p <- p + geom_hline(yintercept=mean3,color="black",linetype=2)
p <- p + geom_vline(xintercept=400,color="black",linetype=2)
p <- p + geom_hline(yintercept=200,color="black",linetype=2)
p

svg("10_XY_Plot_Counts_vs_Features_after_Threshold_apply.svg")
print(p)
dev.off()

#---------------------------------------------------------
#### determine what samples are below z-score cutoff
#----------------------------------------------------------


temp3 <- table(combined@meta.data$orig.ident)
temp4 <- as.data.frame(cbind(names(temp3),as.numeric(temp3)))

temp <- as.numeric(temp4[,2])
names(temp) <-temp4[,1]
m <- mean(temp)
s <- sd(temp)
temp <- temp-m
temp <- temp/s
temp1 <- min(c(-3,temp))
temp2 <- max(c(3,temp))
barplot(rev(sort(temp)),xlab="Cluster",ylab="Z-score (Number of Cells)",las = 2, cex.names = 0.7,space=0, ylim = c(temp1,temp2))
abline(h=0)
abline(h=-1,lty=2,lwd=2)
box()


svg("11_BoxPlot_Zscore_Ncells_Per_Sample.svg")
barplot(rev(sort(temp)),xlab="Cluster",ylab="Z-score (Number of Cells)",las = 2, cex.names = 0.7,space=0, ylim = c(temp1,temp2))
abline(h=0)
abline(h=-1,lty=2,lwd=2)
box()
dev.off()

#drop YA76 HAND102 HAND100
Idents(combined) <- "orig.ident"
names <-c("YA76_PC","YA78_PC","YA96_PC" ,"HAND102_HV","HAND100_HV")
combined1 <- subset(combined, idents=names ,invert=TRUE)

#Factor surviving samples
names<-c("HAND04_HV","HAND08_HV","HAND20_HV","HAND46_HV","HAND50_HV","HAND52_HV","HAND88_HV","HAND98_HV","YA66_PC","YA68_PC","YA70_PC","YA72_PC","YA74_PC","YA80_PC","YA82_PC","YA84_PC","YA88_PC","YA90_PC","YA92_PC","YA94_PC","YA100_PC","YA102_PC","YA104_PC","YA106_PC","YA110_PC")

combined1$orig.ident <- factor(combined1$orig.ident,levels=names)



#------------------------------------------------------------------------------
# Remove Doublet Cells by Sample
#------------------------------------------------------------------------------
all.list <- SplitObject(combined1, split.by = "orig.ident")

running.keep <- NULL
for(i in 1:length(all.list)) {
  print(i)
  temp.grab <- all.list[[i]]
  genes.to.use <- rownames(temp.grab)
  DefaultAssay(temp.grab) <- "RNA"
  temp.grab.sce <- as.SingleCellExperiment(temp.grab)
  temp.grab.sce <- temp.grab.sce[genes.to.use,]
  set.seed(123)
  dbl.dens <- computeDoubletDensity(temp.grab.sce, d=100)
  temp.grab$DoubletScore <- log10(dbl.dens+1)
  temp1 <- temp.grab$DoubletScore
  names(temp1) <- colnames(temp.grab.sce)
  temp2 <- as.numeric(temp1)>(mean(as.numeric(temp1))+(2*sd(as.numeric(temp1))))
  names(temp2) <- names(temp1)
  temp3 <- temp2[temp2=="FALSE"]
  running.keep <- c(running.keep,names(temp3))
}


combined1 <- combined1[,running.keep]
temp <- table(combined1@meta.data$orig.ident)
barplot(temp,col=c(rep("green",8),rep("red",19)),las=2,ylab="Number of Non-Doublet Cells")
abline(h=0)

svg("12_Bar_Plot_Number_of_Non_Doublet_Cells_Per_Sample.svg")
barplot(temp,col=c(rep("green",8),rep("red",19)),las=2,ylab="Number of Non-Doublet Cells")
abline(h=0)
dev.off()




#------------------------------------------------------------------------------
# Perform Normalization and Scaling
#------------------------------------------------------------------------------

normalized.scaled <- NormalizeData(combined1)
normalized.scaled <- FindVariableFeatures(normalized.scaled)

target_samples <- c(
  "HAND04_HV","HAND08_HV","HAND20_HV","HAND46_HV","HAND50_HV","HAND52_HV",
  "HAND88_HV","HAND98_HV",
  "YA66_PC","YA68_PC","YA70_PC","YA72_PC","YA74_PC","YA80_PC","YA82_PC","YA84_PC","YA88_PC","YA90_PC","YA92_PC","YA94_PC","YA100_PC","YA102_PC","YA104_PC","YA106_PC","YA110_PC"
)

sample_pool_map <- c(
  "HAND04_HV" = "20240229_LH00412_0016_B22K3W7LT",
  "HAND08_HV" = "20240229_LH00412_0016_B22K3W7LT",
  "HAND20_HV" = "20240229_LH00412_0016_B22K3W7LT",
  "HAND46_HV" = "20240129_LH00412_0010_B22H3NJLT",
  "HAND50_HV" = "20240129_LH00412_0010_B22H3NJLT",
  "HAND52_HV" = "20240129_LH00412_0010_B22H3NJLT",
  "HAND88_HV" = "Sequencing524",
  "HAND98_HV" = "20241127_LH00412_0172_A22MVTHLT",
  "YA66_PC" = "20240620_LH00412_0066_A22JYMVLT",
  "YA68_PC" = "20240129_LH00412_0010_B22H3NJLT",
  "YA70_PC" = "20240129_LH00412_0010_B22H3NJLT",
  "YA72_PC" = "20240129_LH00412_0010_B22H3NJLT",
  "YA74_PC" = "20240129_LH00412_0010_B22H3NJLT",
  "YA80_PC" = "20240129_LH00412_0010_B22H3NJLT",
  "YA82_PC" = "20240620_LH00412_0066_A22JYMVLT",
  "YA84_PC" = "20240620_LH00412_0066_A22JYMVLT",
  "YA88_PC" = "20240620_LH00412_0066_A22JYMVLT",
  "YA90_PC" = "20240620_LH00412_0066_A22JYMVLT",
  "YA92_PC" = "20240620_LH00412_0066_A22JYMVLT",
  "YA94_PC" = "20240620_LH00412_0066_A22JYMVLT",
  "YA100_PC" = "20241127_LH00412_0172_A22MVTHLT",
  "YA102_PC" = "20241127_LH00412_0172_A22MVTHLT",
  "YA104_PC" = "20241127_LH00412_0172_A22MVTHLT",
  "YA106_PC" = "20241127_LH00412_0172_A22MVTHLT",
  "YA110_PC" = "20241127_LH00412_0172_A22MVTHLT"
)


orig_idents <- as.character(normalized.scaled@meta.data$orig.ident)
normalized.scaled@meta.data$pool <- "NA"

matched_samples <- intersect(orig_idents, target_samples)
for (sample in matched_samples) {
  normalized.scaled@meta.data$pool[orig_idents == sample] <- sample_pool_map[sample]
}

normalized.scaled@meta.data$pool <- factor(normalized.scaled@meta.data$pool)

normalized.scaled <- ScaleData(normalized.scaled,vars.to.regress = c("percent.mt","pool"))




#------------------------------------------------------------------------------

# Perform Dimension Reduction

#------------------------------------------------------------------------------

normalized.scaled <- RunPCA(normalized.scaled,npcs=100)

p <- ElbowPlot(normalized.scaled,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p

svg("13_Elbow_Plot_Post_Normalization_and_Scaling.svg")
print(p)
dev.off()


#------------------------------------------------------------------------------
# Inspect Data Pre-Integration
#------------------------------------------------------------------------------

normalized.scaled <- RunUMAP(normalized.scaled, dims = 1:50, reduction = "pca", reduction.name = "umap.unintegrated")
DimPlot(normalized.scaled, reduction = "umap.unintegrated", split.by = "orig.ident", group.by = "orig.ident",ncol=3)

svg("14_UMAP_Plot_Pre_Integration.svg")
DimPlot(normalized.scaled, reduction = "umap.unintegrated", split.by = "orig.ident", group.by = "orig.ident",ncol=3)
dev.off()

#------------------------------------------------------------------------------
# Perform Harmony Integration
#------------------------------------------------------------------------------
temp <- normalized.scaled@meta.data$orig.ident
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="HAND04_HV","HC-01",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="HAND08_HV","HC-02",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="HAND20_HV","HC-05",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="HAND20_HV","HC-05",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="HAND46_HV","HC-06",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="HAND50_HV","HC-07",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="HAND52_HV","HC-08",temp) 
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="HAND88_HV","HC-09",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="HAND98_HV","HC-01",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA66_PC","PASC-10",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA68_PC","PASC-11",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA70_PC","PASC-12",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA72_PC","PASC-13",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA74_PC","PASC-14",temp)
#temp <- ifelse("YA78_PC","PASC-16",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA80_PC","PASC-17",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA82_PC","PASC-13",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA84_PC","PASC-18",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA88_PC","PASC-19",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA90_PC","PASC-20",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA92_PC","PASC-17",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA94_PC","PASC-21",temp)
#temp <- ifelse("YA96_PC","PASC-22",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA100_PC","PASC-23",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA102_PC","PASC-24",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA104_PC","PASC-25",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA106_PC","PASC-26",temp)
temp <- ifelse(normalized.scaled@meta.data$orig.ident=="YA110_PC","PASC-27",temp)
normalized.scaled@meta.data$Sample <- as.factor(temp)



normalized.scaled <- IntegrateLayers(object = normalized.scaled, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "integrated.harmony", verbose = FALSE,group.by.vars = "Sample")
normalized.scaled <- RunUMAP(normalized.scaled, dims = 1:50, reduction = "integrated.harmony", reduction.name = "umap.harmony")
DimPlot(normalized.scaled, reduction = "umap.harmony", split.by = "orig.ident", group.by = "orig.ident",ncol=3)

svg("15_UMAP_Plot_Post_Harmony_Integration.svg")
DimPlot(normalized.scaled, reduction = "umap.harmony", split.by = "orig.ident", group.by = "orig.ident",ncol=3)
dev.off()

DimPlot(normalized.scaled, reduction = "umap.harmony", split.by = "class", group.by = "orig.ident",ncol=2)
svg("16_UMAP_Plot_Post_Harmony_Integration_Class.svg")
DimPlot(normalized.scaled, reduction = "umap.harmony", split.by = "class", group.by = "orig.ident")
dev.off()

#------------------------------------------------------------------------------
# Perform Annotation
#------------------------------------------------------------------------------

clustering <- normalized.scaled
clustering[["RNA"]] <- JoinLayers(clustering[["RNA"]])
clustering <- RunAzimuth(clustering, reference = "pbmcref")

DimPlot(clustering, reduction = "umap.harmony", group.by = c("predicted.celltype.l1"),label=T,label.size = 3,repel=T) + NoLegend()


svg("18_UMAP_Plot_Post_Annotation_Level1_Pre_Clustering.svg")
DimPlot(clustering, reduction = "umap.harmony", group.by = c("predicted.celltype.l1"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

svg("19_UMAP_Plot_Post_Annotation_Level2_Pre_Clustering.svg")
DimPlot(clustering, reduction = "umap.harmony", group.by = c("predicted.celltype.l2"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

svg("20_UMAP_Plot_Post_Annotation_Level3_Pre_Clustering.svg")
DimPlot(clustering, reduction = "umap.harmony", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

DimPlot(clustering, reduction = "umap.harmony", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()
#------------------------------------------------------------------------------
# Perform Clustering
#------------------------------------------------------------------------------

clustering <- FindNeighbors(clustering, reduction = "integrated.harmony", dims = 1:50)
clustering <- FindClusters(clustering, resolution=c(0.1), cluster.name = "harmony_cluster_0.1")
clustering <- FindClusters(clustering, resolution=c(0.2), cluster.name = "harmony_cluster_0.2")
clustering <- FindClusters(clustering, resolution=c(0.3), cluster.name = "harmony_cluster_0.3")
clustering <- FindClusters(clustering, resolution=c(0.4), cluster.name = "harmony_cluster_0.4")
clustering <- FindClusters(clustering, resolution=c(0.5), cluster.name = "harmony_cluster_0.5")
clustering <- FindClusters(clustering, resolution=c(0.6), cluster.name = "harmony_cluster_0.6")
clustering <- FindClusters(clustering, resolution=c(0.7), cluster.name = "harmony_cluster_0.7")
clustering <- FindClusters(clustering, resolution=c(0.8), cluster.name = "harmony_cluster_0.8")
clustering <- FindClusters(clustering, resolution=c(0.9), cluster.name = "harmony_cluster_0.9")
clustering <- FindClusters(clustering, resolution=c(1.0), cluster.name = "harmony_cluster_1.0")
clustering <- FindClusters(clustering, resolution=c(1.1), cluster.name = "harmony_cluster_1.1")
clustering <- FindClusters(clustering, resolution=c(1.2), cluster.name = "harmony_cluster_1.2")
clustering <- FindClusters(clustering, resolution=c(1.3), cluster.name = "harmony_cluster_1.3")
clustering <- FindClusters(clustering, resolution=c(1.4), cluster.name = "harmony_cluster_1.4")
clustering <- FindClusters(clustering, resolution=c(1.5), cluster.name = "harmony_cluster_1.5")
clustering <- FindClusters(clustering, resolution=c(1.6), cluster.name = "harmony_cluster_1.6")
clustering <- FindClusters(clustering, resolution=c(1.7), cluster.name = "harmony_cluster_1.7")
clustering <- FindClusters(clustering, resolution=c(1.8), cluster.name = "harmony_cluster_1.8")
clustering <- FindClusters(clustering, resolution=c(1.9), cluster.name = "harmony_cluster_1.9")
clustering <- FindClusters(clustering, resolution=c(2.0), cluster.name = "harmony_cluster_2.0")
clustering <- FindClusters(clustering, resolution=c(2.1), cluster.name = "harmony_cluster_2.1")
clustering <- FindClusters(clustering, resolution=c(2.2), cluster.name = "harmony_cluster_2.2")
clustering <- FindClusters(clustering, resolution=c(2.3), cluster.name = "harmony_cluster_2.3")
clustering <- FindClusters(clustering, resolution=c(2.4), cluster.name = "harmony_cluster_2.4")
clustering <- FindClusters(clustering, resolution=c(2.5), cluster.name = "harmony_cluster_2.5")
clustering <- FindClusters(clustering, resolution=c(2.6), cluster.name = "harmony_cluster_2.6")
clustering <- FindClusters(clustering, resolution=c(2.7), cluster.name = "harmony_cluster_2.7")
clustering <- FindClusters(clustering, resolution=c(2.8), cluster.name = "harmony_cluster_2.8")
clustering <- FindClusters(clustering, resolution=c(2.9), cluster.name = "harmony_cluster_2.9")
clustering <- FindClusters(clustering, resolution=c(3.0), cluster.name = "harmony_cluster_3.0")

#------------------------------------------------------------------------------
# Inspect First Round Clusters
#------------------------------------------------------------------------------

pdf("21_UMAP_Plots_Post_Clustering.pdf")

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_0.1)))))
clustering@meta.data$harmony_cluster_0.1 <- factor(x=clustering@meta.data$harmony_cluster_0.1, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_0.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_0.2)))))
clustering@meta.data$harmony_cluster_0.2 <- factor(x=clustering@meta.data$harmony_cluster_0.2, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_0.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_0.3)))))
clustering@meta.data$harmony_cluster_0.3 <- factor(x=clustering@meta.data$harmony_cluster_0.3, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_0.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_0.4)))))
clustering@meta.data$harmony_cluster_0.4 <- factor(x=clustering@meta.data$harmony_cluster_0.4, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_0.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_0.5)))))
clustering@meta.data$harmony_cluster_0.5 <- factor(x=clustering@meta.data$harmony_cluster_0.5, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_0.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_0.6)))))
clustering@meta.data$harmony_cluster_0.6 <- factor(x=clustering@meta.data$harmony_cluster_0.6, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_0.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_0.7)))))
clustering@meta.data$harmony_cluster_0.7 <- factor(x=clustering@meta.data$harmony_cluster_0.7, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_0.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_0.8)))))
clustering@meta.data$harmony_cluster_0.8 <- factor(x=clustering@meta.data$harmony_cluster_0.8, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_0.8",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_0.9)))))
clustering@meta.data$harmony_cluster_0.9 <- factor(x=clustering@meta.data$harmony_cluster_0.9, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_0.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_1.0)))))
clustering@meta.data$harmony_cluster_1.0 <- factor(x=clustering@meta.data$harmony_cluster_1.0, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_1.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_1.1)))))
clustering@meta.data$harmony_cluster_1.1 <- factor(x=clustering@meta.data$harmony_cluster_1.1, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_1.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_1.2)))))
clustering@meta.data$harmony_cluster_1.2 <- factor(x=clustering@meta.data$harmony_cluster_1.2, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_1.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_1.3)))))
clustering@meta.data$harmony_cluster_1.3 <- factor(x=clustering@meta.data$harmony_cluster_1.3, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_1.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_1.4)))))
clustering@meta.data$harmony_cluster_1.4 <- factor(x=clustering@meta.data$harmony_cluster_1.4, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_1.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_1.5)))))
clustering@meta.data$harmony_cluster_1.5 <- factor(x=clustering@meta.data$harmony_cluster_1.5, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_1.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_1.6)))))
clustering@meta.data$harmony_cluster_1.6 <- factor(x=clustering@meta.data$harmony_cluster_1.6, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_1.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_1.7)))))
clustering@meta.data$harmony_cluster_1.7 <- factor(x=clustering@meta.data$harmony_cluster_1.7, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_1.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_1.8)))))
clustering@meta.data$harmony_cluster_1.8 <- factor(x=clustering@meta.data$harmony_cluster_1.8, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_1.8",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_1.9)))))
clustering@meta.data$harmony_cluster_1.9 <- factor(x=clustering@meta.data$harmony_cluster_1.9, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_1.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_2.0)))))
clustering@meta.data$harmony_cluster_2.0 <- factor(x=clustering@meta.data$harmony_cluster_2.0, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_2.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_2.1)))))
clustering@meta.data$harmony_cluster_2.1 <- factor(x=clustering@meta.data$harmony_cluster_2.1, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_2.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_2.2)))))
clustering@meta.data$harmony_cluster_2.2 <- factor(x=clustering@meta.data$harmony_cluster_2.2, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_2.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_2.3)))))
clustering@meta.data$harmony_cluster_2.3 <- factor(x=clustering@meta.data$harmony_cluster_2.3, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_2.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_2.4)))))
clustering@meta.data$harmony_cluster_2.4 <- factor(x=clustering@meta.data$harmony_cluster_2.4, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_2.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_2.5)))))
clustering@meta.data$harmony_cluster_2.5 <- factor(x=clustering@meta.data$harmony_cluster_2.5, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_2.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_2.6)))))
clustering@meta.data$harmony_cluster_2.6 <- factor(x=clustering@meta.data$harmony_cluster_2.6, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_2.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_2.7)))))
clustering@meta.data$harmony_cluster_2.7 <- factor(x=clustering@meta.data$harmony_cluster_2.7, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_2.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_2.8)))))
clustering@meta.data$harmony_cluster_2.8 <- factor(x=clustering@meta.data$harmony_cluster_2.8, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_2.8",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_2.9)))))
clustering@meta.data$harmony_cluster_2.9 <- factor(x=clustering@meta.data$harmony_cluster_2.9, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_2.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(clustering@meta.data$harmony_cluster_3.0)))))
clustering@meta.data$harmony_cluster_3.0 <- factor(x=clustering@meta.data$harmony_cluster_3.0, levels=my_levels)
DimPlot(clustering, reduction = "umap.harmony", label=TRUE,group.by="harmony_cluster_3.0",label.size = 6,pt.size=0.5)

dev.off()



#------------------------------------------------------------------------------

# Select Resolution

#------------------------------------------------------------------------------

Idents(clustering) <- as.character(clustering@meta.data$harmony_cluster_0.9)

DimPlot(clustering, reduction = "umap.harmony", group.by = "harmony_cluster_0.9",label=T,label.size = 3)

svg("22_UMAP_Plot_Post_Clustering_Pre_Recoding.svg")
DimPlot(clustering, reduction = "umap.harmony", group.by = "harmony_cluster_0.9",label=T,label.size = 3)
dev.off()



#------------------------------------------------------------------------------

# Recode (As Necessary)

#------------------------------------------------------------------------------

# if you need to split clusters

# i <- 14
# temp2 <- clustering[,(clustering@meta.data$harmony_cluster_1.0==i)]
# temp3 <- DimPlot(temp2, label=FALSE,group.by="harmony_cluster_1.0")
# temp4 <- temp3$data[,1]
# temp5 <- temp3$data[,2]
# temp6 <- mean(temp4,trim=0.20)
# temp7 <- mean(temp5,trim=0.20)
# temp44 <- abs((temp4-temp6)/sd(temp4))
# temp55 <- abs((temp5-temp7)/sd(temp5))
# X <- as.matrix(cbind(temp44,temp55))
# dimnames(X)[[1]] <- colnames(temp2)
# dimnames(X)[[2]] <- c("UMAP_1","UMAP_2")
# p1 <- ggplot(data = as.data.frame(X), aes(x = UMAP_1, y = UMAP_2)) + geom_point() + geom_vline(xintercept=c(2.5),linetype='dashed') + geom_hline(yintercept=c(2.5),linetype='dashed') + ggtitle(paste(c("Cluster ",i,": Zscore-based Outlier Threshold Selection"),sep="",collapse=""))
# p1
# temp10 <- X
# temp10[,1] <- temp10[,1]>2.5
# temp10[,2] <- temp10[,2]>2.5
# temp11 <- dimnames(temp10)[[1]][apply(temp10,1,sum)>0]
# temp2@meta.data$outliers <- rownames(temp2@meta.data)%in%temp11
# p2 <- DimPlot(temp2, label=FALSE,group.by="outliers") + ggtitle(paste(c("Cluster ",i,": Outlier Cells To Remove"),sep="",collapse=""))
# plot_lst <- vector("list", length = 2)
# plot_lst[[1]] <- p1
# plot_lst[[2]] <- p2
# cowplot::plot_grid(plotlist = plot_lst, nrow = 1)
# svg(paste(c("32_outlier_cell_curation_for_cluster_",i,".svg"),sep="",collapse=""),width = 14)
# cowplot::plot_grid(plotlist = plot_lst, nrow = 1)
# dev.off()
# to.rename.0 <- c(temp11)


# temp1 <- as.character(clustering@meta.data$harmony_cluster_1.1)
# #temp1 <- ifelse(temp1=="22","7",temp1)
# #temp1 <- ifelse(temp1=="24","17",temp1)
# 
# clustering@meta.data$final_clusters <- factor(temp1)
# temp0 <- rev(sort(table(clustering@meta.data$final_clusters)))
# temp1 <- as.character(clustering@meta.data$final_clusters)
# for (i in 1:length(temp0)) {
#   temp1 <- ifelse(temp1==names(temp0[i]),paste(c("X",i-1),sep="",collapse=""),temp1)
#   
# }
# 
# temp1 <- str_replace_all(temp1,"X","")
# clustering@meta.data$final_clusters <- factor(temp1,levels=as.character(c(0:(length(temp0)-1))))
clustering@meta.data$final_clusters<-clustering@meta.data$harmony_cluster_0.9
Idents(clustering) <- as.character(clustering@meta.data$final_clusters)
DimPlot(clustering, reduction = "umap.harmony", group.by = "final_clusters",label=T,label.size = 3)

svg("23_UMAP_Plot_Post_Clustering_Post_Recoding.svg")
DimPlot(clustering, reduction = "umap.harmony", group.by = "final_clusters",label=T,label.size = 3)
dev.off()



level.order <- as.character(names(rev(sort(table(clustering@meta.data$final_clusters)))))

level.order <- sort(as.numeric(level.order))
temp <- table(as.character(clustering@meta.data$final_clusters))
temp <- as.data.frame(cbind(names(temp),as.numeric(as.character(temp))))
dimnames(temp)[[2]] <- c("Cluster","nCells")
temp$Cluster <- factor(temp$Cluster,levels=level.order)
temp$nCells <- as.numeric(as.character(temp$nCells))

p <- ggplot(temp, aes(x = factor(Cluster, level=level.order), y = nCells, fill = Cluster)) +  geom_bar(stat = "identity") + xlab("Cluster") + theme(axis.text.x = element_text(angle = 45, hjust=1)) + NoLegend()
p

svg("24_Bar_Plot_Post_Clustering_Post_Recoding.svg")
print(p)
dev.off()




#------------------------------------------------------------------------------

# Remove Doublet Clusters

#------------------------------------------------------------------------------

DefaultAssay(clustering) <- "RNA"
go.sce <- as.SingleCellExperiment(clustering)
set.seed(123)
dbl.out <- findDoubletClusters(x=go.sce, clusters=as.character(colData(go.sce)$final_clusters),assay.type="counts")
chosen.doublet <- rownames(dbl.out)[isOutlier(as.numeric(dbl.out$num.de), type="lower", log=TRUE)]
chosen.doublet

curated <- clustering

if(length(chosen.doublet)>0) {
  temp1 <- chosen.doublet
  for (i in 1:length(temp1)) {
    temp2 <- curated@meta.data$final_clusters!=temp1[i]
    curated <- curated[,temp2]
  }
  clustering@meta.data$doubletcluster <- ifelse(clustering@meta.data$final_clusters%in%chosen.doublet,"True","False")
  p <- DimPlot(clustering,group.by="doubletcluster",reduction = "umap.harmony",label.size = 6,pt.size=0.5)
  
  svg("25_UMAP_Plot_Post_Doublet_Cluster_Detection.svg")
  print(p)
  dev.off()
  
  level.order <- as.character(names(rev(sort(table(clustering@meta.data$final_clusters)))))
  temp <- table(as.character(clustering@meta.data$final_clusters))
  temp <- as.data.frame(cbind(names(temp),as.numeric(as.character(temp))))
  dimnames(temp)[[2]] <- c("Cluster","nCells")
  temp$Cluster <- factor(temp$Cluster,levels=level.order)
  temp$nCells <- as.numeric(as.character(temp$nCells))
  temp$DoubletEnriched <- "FALSE"
  temp$DoubletEnriched[temp$Cluster%in%chosen.doublet] <- "TRUE"
  p <- ggplot(temp, aes(x = factor(Cluster, level=level.order), y = nCells, fill = DoubletEnriched)) +  geom_bar(stat = "identity") + xlab("Cluster") + theme(axis.text.x = element_text(angle = 45, hjust=1))
  
  svg("26_Bar_Plot_Post_Doublet_Cluster_Detection.svg")
  print(p)
  dev.off()
  p <- DimPlot(curated,group.by="final_clusters",reduction = "umap.harmony",label.size = 6,pt.size=0.5)
  svg("27_UMAP_Plot_Post_Doublet_Cluster_Removal.svg")
  print(p)
  dev.off()
}

p

#------------------------------------------------------------------------------

# Remove Doublet Cells

#------------------------------------------------------------------------------

DefaultAssay(curated) <- "RNA"
go.sce <- as.SingleCellExperiment(curated)
set.seed(123)
dbl.dens <- computeDoubletDensity(go.sce, d=50)

go.sce$DoubletScore <- log10(dbl.dens+1)
temp1 <- go.sce$DoubletScore
names(temp1) <- colnames(go.sce)
temp1 <- temp1[colnames(curated)]

curated@meta.data$doublet.score <- as.numeric(temp1)
curated@meta.data$doublet.score.coded <- curated@meta.data$doublet.score>(mean(as.numeric(curated@meta.data$doublet.score))+(2*sd(as.numeric(curated@meta.data$doublet.score))))



plot(density(as.numeric(curated@meta.data$doublet.score)),main="DoubletScore")

abline(v=(mean(as.numeric(curated@meta.data$doublet.score))+(2*sd(as.numeric(curated@meta.data$doublet.score)))),lty=2)

legend("topright", legend = c("2SD"),lty=2)



svg("28_Density_Plot_Post_Doublet_Cell_Scoring.svg")
plot(density(as.numeric(curated@meta.data$doublet.score)),main="DoubletScore")
abline(v=(mean(as.numeric(curated@meta.data$doublet.score))+(2*sd(as.numeric(curated@meta.data$doublet.score)))),lty=2)
legend("topright", legend = c("2SD"),lty=2)
dev.off()



DimPlot(curated, group.by="doublet.score.coded",reduction = "umap.harmony", label=FALSE,cols=c(hue_pal()(2)),label.size = 6,pt.size=0.5)

svg("29_UMAP_Plot_Post_Doublet_Cell_Detection.svg")
DimPlot(curated, group.by="doublet.score.coded",reduction = "umap.harmony", label=FALSE,cols=c(hue_pal()(2)),label.size = 6,pt.size=0.5)
dev.off()

curated <- curated[,curated@meta.data$doublet.score.coded==FALSE]

#------------------------------------------------------------------------------
# perform cluster by cluster pruning
#------------------------------------------------------------------------------

to.remove <- NULL
temp0 <- sort(unique(curated@meta.data$final_clusters))
for (i in 1:length(temp0)) {
  print(i)
  temp2 <- curated[,(curated@meta.data$final_clusters==as.character(temp0[i]))]
  temp3 <- DimPlot(temp2, label=FALSE,group.by="final_clusters",reduction = "umap.harmony")
  temp4 <- temp3$data[,1]
  temp5 <- temp3$data[,2]
  temp6 <- mean(temp4,trim=0.20)
  temp7 <- mean(temp5,trim=0.20)
  temp44 <- abs((temp4-temp6)/sd(temp4))
  temp55 <- abs((temp5-temp7)/sd(temp5))
  X <- as.matrix(cbind(temp44,temp55))
  dimnames(X)[[1]] <- colnames(temp2)
  dimnames(X)[[2]] <- c("umapharmony_1","umapharmony_2")
  p1 <- ggplot(data = as.data.frame(X), aes(x = umapharmony_1, y = umapharmony_2)) + geom_point() + ggtitle(paste(c("Cluster ",as.character(temp0[i]),": Zscore-based Outlier Threshold Selection"),sep="",collapse=""))
  use.x <- 3
  use.y <- 3
  # if(as.character(temp0[i])=="27") {
  #   use.x <- 1
  #   use.y <- 1
  # }
  # if(as.character(temp0[i])=="28") {
  #   use.x <- 0.25
  #   use.y <- 0.25
  # }
  # if(as.character(temp0[i])=="29") {
  #   use.x <- 1
  #   use.y <- 1
  # }
  p1 <- p1 + geom_vline(xintercept=use.x,linetype='dashed')
  p1 <- p1 + geom_hline(yintercept=use.y,linetype='dashed')
  temp10 <- X
  temp10[,1] <- temp10[,1]>use.x
  temp10[,2] <- temp10[,2]>use.y
  temp11 <- dimnames(temp10)[[1]][apply(temp10,1,sum)>0]
  temp2@meta.data$outliers <- rownames(temp2@meta.data)%in%temp11
  p2 <- DimPlot(temp2, label=FALSE,group.by="outliers",reduction = "umap.harmony") + ggtitle(paste(c("Cluster ",as.character(temp0[i]),": Outlier Cells To Remove"),sep="",collapse=""))
  plot_lst <- vector("list", length = 2)
  plot_lst[[1]] <- p1
  plot_lst[[2]] <- p2
  p <- cowplot::plot_grid(plotlist = plot_lst, nrow = 1)
  print(p)
  svg(paste(c("30_Pruning_Plot_for_Cluster_",as.character(temp0[i]),".svg"),sep="",collapse=""),width = 14)
  print(p)
  dev.off()
  to.remove <- c(to.remove,temp11)
  
}


final.pruned <- curated
final.pruned@meta.data$pruned <- colnames(final.pruned)%in%to.remove
p <- DimPlot(final.pruned, label=FALSE,group.by="pruned",reduction = "umap.harmony",pt.size=0.5) + ggtitle("Outlier Cells To Remove")
p
svg("31_UMAP_Plot_Pruning_Results.svg")
print(p)
dev.off()



final.pruned <- final.pruned[,final.pruned@meta.data$pruned=="FALSE"]
p <- DimPlot(final.pruned, label=TRUE, reduction = "umap.harmony", group.by="final_clusters",pt.size=0.5) + ggtitle("Surviving Cells")
p
svg("32_UMAP_Plot_Post_Pruning.svg")
print(p)
dev.off()


#------------------------------------------------------------------------------

# Perform Characterization

#------------------------------------------------------------------------------
level.order <- as.character(temp0)
temp <- table(as.character(final.pruned@meta.data$final_clusters))
temp <- as.data.frame(cbind(names(temp),as.numeric(as.character(temp))))
dimnames(temp)[[2]] <- c("Cluster","nCells")
temp$Cluster <- factor(temp$Cluster,levels=level.order)
temp$nCells <- as.numeric(as.character(temp$nCells))

p <- ggplot(temp, aes(x = factor(Cluster, level=level.order), y = nCells, fill = Cluster)) +  geom_bar(stat = "identity") + xlab("Cluster") + theme(axis.text.x = element_text(angle = 45, hjust=1)) + NoLegend()

p

svg("33_Bar_Plot_Number_of_Surviving_Cells_Per_Cluster.svg")
print(p)
dev.off()

temp1 <- as.character(final.pruned@meta.data$orig.ident)
temp2 <- as.character(final.pruned@meta.data$class)
temp3 <- as.character(final.pruned@meta.data$final_clusters)
temp <- as.data.frame(cbind(temp1,temp2,temp3))
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-")
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temp <- temp[,c(3,4,5,2)]
dimnames(temp)[[2]] <- c("Sample","Class","Cluster","nCells")
temp <- as.data.frame(temp)
temp$Cluster <- factor(as.character(temp$Cluster),levels=level.order)
temp$nCells <- as.numeric(as.character(temp$nCells))
p <- ggplot(temp, aes(x = factor(Cluster, level=level.order), y = nCells, fill = Class)) + geom_bar(stat = "identity",position="stack") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1))
p <- p + scale_fill_manual("legend", values = c("HV" = "green","PC" = "red"))

p

svg("34_Bar_Plot_Number_of_Surviving_Cells_Per_Cluster_by_Sample_Class.svg")
print(p)
dev.off()

p <- ggplot(temp, aes(x = factor(Cluster, level=level.order), y = nCells, fill = Class)) + geom_bar(stat = "identity",position="fill") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1))
p <- p + scale_fill_manual("legend", values = c("HV" = "green","PC" = "red"))

p

svg("35_Bar_Plot_Percent_of_Surviving_Cells_Per_Cluster_by_Sample_Class.svg")
print(p)
dev.off()

#---------------------------------------
###### rerun Azimuth ################
#------------------------------------------
final.pruned  <- RunAzimuth(final.pruned, reference = "pbmcref")


svg("42_UMAP_Plot_Post_Pruning_Annotation_Level1_Pre_Clustering.svg")
DimPlot(final.pruned, reduction = "umap.harmony", group.by = c("predicted.celltype.l1"),label=F,label.size = 3,repel=T) 
dev.off()

DimPlot(final.pruned, reduction = "umap.harmony", group.by = c("predicted.celltype.l1"),label=T,label.size = 3,repel=T) 


cell_counts <- table(final.pruned@meta.data$orig.ident)


barplot(cell_counts, 
        main = "Number of Cells Per Sample",
        xlab = "Sample",
        ylab = "Number of Cells",
        col = c(rep("green",8),rep("red",19)),
        las = 2)  # Rotate x-axis labels for better readability





svg("43_UMAP_Plot_Post_Pruning_Annotation_Level2_Pre_Clustering.svg")
DimPlot(final.pruned, reduction = "umap.harmony", group.by = c("predicted.celltype.l2"),label=T,label.size = 3,repel=T) 
dev.off()

DimPlot(final.pruned, reduction = "umap.harmony", group.by = c("predicted.celltype.l2"),label=T,label.size = 3,repel=T) 


svg("44_UMAP_Plot_Post_Pruning_Annotation_Level3_Pre_Clustering.svg")
DimPlot(final.pruned, reduction = "umap.harmony", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) 
dev.off()

DimPlot(final.pruned, reduction = "umap.harmony", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) +NoLegend()




#------------------------------------------------------------------------------

# Perform Characterization

#------------------------------------------------------------------------------
final.pruned.sig<-final.pruned
#final.pruned.sig<-subset.sig
temp0 <- sort(unique(final.pruned.sig@meta.data$final_clusters))


temp.cluster <- as.character(Idents(final.pruned.sig))
temp.sample <- final.pruned.sig@meta.data$orig.ident
temp.class.3 <- final.pruned.sig@meta.data$predicted.celltype.l3

final.preds.out <- cbind(colnames(final.pruned.sig),temp.sample,temp.cluster,temp.class.3)

final.preds.out <- as.data.frame(final.preds.out)



max.pred <- NULL
for (i in 1:length(temp0)) {
  print(i)
  svg(paste(c("64_Bar_Plot_Azimuth_Level3_Annotation_Summary_for_Cluster_",temp0[i],".svg"),collapse="",sep=""))
  par(mfrow=c(1,1),mar=c(10, 4, 5, 2))
  barplot(table(final.preds.out[final.preds.out$temp.cluster==temp0[i],dimnames(final.preds.out)[[2]]=="temp.class.3"])/sum(table(final.preds.out[final.preds.out$temp.cluster==temp0[i],dimnames(final.preds.out)[[2]]=="temp.class.3"])),ylab="Membership Proportion",las = 2,space=0,cex.names = 0.7,main="Azimuth Level 3 Annotation") / abline(h=0)
  dev.off()
  temptemp <- table(final.preds.out[final.preds.out$temp.cluster==temp0[i],dimnames(final.preds.out)[[2]]=="temp.class.3"])/sum(table(final.preds.out[final.preds.out$temp.cluster==temp0[i],dimnames(final.preds.out)[[2]]=="temp.class.3"]))
  temptemp <- names(rev(sort(temptemp))[1])
  max.pred <- c(max.pred,temptemp)
}
max.pred <- cbind(temp0,max.pred)

temp7 <- names(table(as.character(final.preds.out$temp.class.3)))
sumarize.cluster.types <- NULL
for (i in 1:length(temp0)) {
  print(i)
  temp1 <- final.preds.out[final.preds.out$temp.cluster==temp0[i],]
  temp2 <- table(temp1$temp.class.3)/sum(table(temp1$temp.class.3))
  if(length(temp2)<length(temp7)) {
    temp3 <- setdiff(as.character(temp7),as.character(names(temp2)))
    temp4 <- rep(0,length(temp3))
    names(temp4) <- temp3
    temp4 <- c(temp2,temp4)
    temp4 <- temp4[temp7]
  } else {
    temp4 <- temp2[temp7]
  }
  sumarize.cluster.types <- rbind(sumarize.cluster.types,as.numeric(temp4))
}

dimnames(sumarize.cluster.types)[[1]] <- temp0
dimnames(sumarize.cluster.types)[[2]] <- temp7
ppp <- t(as.matrix(sumarize.cluster.types))
ppp <- ifelse(ppp<0.01,0,ppp)

print(pheatmap::pheatmap(ppp,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="white"))

svg("65_Pheatmap_Plot_Azimuth_Level3_Annotation_Cross_Cluster_Summary_Post_Custom_Ann.svg",width=20,height=20)
print(pheatmap::pheatmap(ppp,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="white"))
dev.off()



DimPlot(final.pruned.sig, reduction = "umap.harmony", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) 

svg("66_UMAP_Plot_Annotation_Level3_Pre_Clustering_Post_Custom_Ann.svg")
DimPlot(final.pruned.sig, reduction = "umap.harmony", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) 
dev.off()

table(final.pruned.sig@meta.data$predicted.celltype.l3)

DimPlot(final.pruned.sig, reduction = "umap.harmony", group.by = c("predicted.celltype.l3"),split.by = c("class"),label=T,label.size = 3,repel=T) 
table(final.pruned.sig@meta.data$predicted.celltype.l3,final.pruned.sig@meta.data$class)

library(tidyr)

celltype_percentages_wide <- table(final.pruned.sig@meta.data$predicted.celltype.l1, final.pruned.sig@meta.data$orig.ident) %>%
  as.data.frame.matrix()
celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100

print(celltype_percentages_wide)


level.order <- as.character(levels(final.pruned.sig@meta.data$predicted.celltype.l1))
temp <- final.pruned.sig@meta.data
#### class1 and predicted celltype 3 
temp <- as.data.frame(temp[,c(1,9)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))

ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Sample') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))

svg("74_Stacked_Bargraph_Sample_Predicted_Celltype1.svg")
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Sample') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
dev.off()

ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Sample') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)

svg("75_Stacked_Bargraph_Sample_Predicted_Celltype1_Proportion.svg")
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Sample') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=0.5,size=5) +scale_y_continuous(labels = scales::percent))
dev.off()





#--------------------------------------------
##### Class Characterization ##################
#-------------------------------------------------------------------

svg("70_UMAP_Plot_Predicted_Annotation_Level1_Post_Custom_Ann_Class_Splot.svg")
DimPlot(final.pruned.sig, label=TRUE,group.by="predicted.celltype.l1", reduction = "umap.harmony",split.by="class")
dev.off()


DimPlot(final.pruned.sig, label=TRUE,group.by="predicted.celltype.l1", reduction = "umap.harmony",split.by="class")


level.order <- as.character(levels(final.pruned.sig@meta.data$predicted.celltype.l1))
temp <- final.pruned.sig@meta.data
#### class1 and predicted celltype 3 
temp <- as.data.frame(temp[,c(5,9)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))

ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Class1') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))

svg("72_Stacked_Bargraph_Class1_Predicted_Celltype.svg")
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Class1') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
dev.off()

ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Class1') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)

svg("73_Stacked_Bargraph_Class1_Predicted_Celltype_Proportion.svg")
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Class1') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=0.5,size=5) +scale_y_continuous(labels = scales::percent))
dev.off()





#----------------------------------------------

###### Clustering Characterization 
#------------------------------------------

###################################
#PCA Plot Cor = F Magnitude Based
##################################


level.order <- as.character(levels(final.pruned.sig@meta.data$predicted.celltype.l1))
temp <- final.pruned.sig@meta.data
#### sample and predicted
temp <- as.data.frame(temp[,c(1,9)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
temp$Proportion <- (temp$nCells / ave(temp$nCells, temp$Sample, FUN = sum)) * 100

mat_temp <- temp[,c(2,3,5)]
mat_temp$CellType<-gsub(" ", "_", mat_temp$CellType)
cell_types <- unique(mat_temp$CellType)
samples <- unique(mat_temp$Sample)
mat <- matrix(0, nrow = length(samples), ncol = length(cell_types), dimnames = list(samples, cell_types))



for(i in 1:nrow(mat_temp)) {
  sample <- mat_temp[i, "Sample"]
  cell_type <- mat_temp[i, "CellType"]
  proportion <- mat_temp[i, "Proportion"]
  mat[sample, cell_type] <- proportion
}




shapes.2.use <- c(rep(15,8),rep(19,17))
col.2.use <-c(rep("green",8),rep("red",17))
#PCA on covariance matrix (centered only)
pca.results_mag <- prcomp(mat, center = TRUE, scale. = FALSE)
pca.loadings <- pca.results_mag$x
totalvar <- (pca.results_mag$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c("HAND04_HV","HAND08_HV","HAND20_HV","HAND46_HV","HAND50_HV","HAND52_HV","HAND88_HV","HAND98_HV","YA100_PC","YA102_PC","YA104_PC","YA106_PC","YA110_PC","YA66_PC","YA68_PC","YA70_PC","YA72_PC","YA74_PC","YA80_PC","YA82_PC","YA84_PC","YA88_PC","YA90_PC","YA92_PC","YA94_PC"),cex=0.75,col="black",pos = 1, offset = 0.5)









###################################
#PCA Plot Cor = T Pattern Based
##################################

#PCA PC1 PC2 COR T

#PCA on correlation matrix (standardized data)
pca.results_mag <- prcomp(mat, center = TRUE, scale. = TRUE)
pca.loadings <- pca.results_mag$x
totalvar <- (pca.results_mag$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c("HAND04_HV","HAND08_HV","HAND20_HV","HAND46_HV","HAND50_HV","HAND52_HV","HAND88_HV","HAND98_HV","YA100_PC","YA102_PC","YA104_PC","YA106_PC","YA110_PC","YA66_PC","YA68_PC","YA70_PC","YA72_PC","YA74_PC","YA80_PC","YA82_PC","YA84_PC","YA88_PC","YA90_PC","YA92_PC","YA94_PC"),cex=0.75,col="black",pos = 1, offset = 0.5)


##-----------------------
#Pheatmap Percentage Cluster
##-----------------------

print(pheatmap::pheatmap(t(mat),scale="none",fontsize_row=8,display_numbers=TRUE,number_color="black"))

##-----------------------
#Pheatmap Correlation Cluster
##-----------------------
correlation_mat<-cor(t(mat))
print(pheatmap::pheatmap(correlation_mat,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="black"))


##-----------------------
#Pheatmap ZScore Cluster
##-----------------------

pattern <- "_HV"
rowkeep <- grep(pattern,rownames(mat))
mat_hv <- mat[rowkeep,]
hv_means<-colMeans(mat_hv)
hv_sd <- colSds(mat_hv)




num_rows <- nrow(mat)
num_cols <- ncol(mat)

standardized_mat <- matrix(NA, nrow = nrow(mat), ncol = ncol(mat))

for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    entry <- mat[i, j]
    standardized_mat[i, j] <- (entry - hv_means[j]) / hv_sd[j]
  }
}

rownames(standardized_mat) <- rownames(mat)
colnames(standardized_mat) <- colnames(mat)

zscore_mat<-standardized_mat[, !apply(is.na(standardized_mat), 2, any)]
zscore_final <- zscore_mat
num_rows <- nrow(zscore_final)
num_cols <- ncol(zscore_final)
zscore_final <- ifelse(zscore_mat >= 2, 1,
                       ifelse(zscore_mat <= -2, -1, 0))

#zscore_final<-zscore_final[, which(colSums(zscore_final) != 0)]
print(pheatmap::pheatmap(t(zscore_final),scale="none",fontsize_row=8,display_numbers=TRUE,number_color="white"))



####################### Split clusters ####################
Idents(final.pruned.sig)
Idents(final.pruned.sig) <- "predicted.celltype.l1"
cellnames <- unique(final.pruned.sig@meta.data$predicted.celltype.l1)



for (f in cellnames) {
  subset_data <- subset(final.pruned.sig, idents = f)
  f_sub <- gsub(" ", "_", f)
  assign(paste0(f_sub,"_seurat"),subset_data)
}


saveRDS(final.pruned.sig,"Full_data_seuratclustering.rds")

#------------------------------------------------------------------------------
#B cells
#------------------------------------------------------------------------------
B_seurat <- RunPCA(B_seurat,npcs=100)

p <- ElbowPlot(B_seurat,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
B_seurat <- RunUMAP(B_seurat, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun")
DimPlot(B_seurat, reduction = "umap.rerun", split.by = "orig.ident", group.by = "orig.ident",ncol=3)


B_seuratclustering <-B_seurat
B_seuratclustering[["RNA"]] <- JoinLayers(B_seuratclustering[["RNA"]])
B_seuratclustering <- RunAzimuth(B_seuratclustering, reference = "pbmcref")
DimPlot(B_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l1"),label=T,label.size = 3,repel=T) + NoLegend()
DimPlot(B_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()

Idents(B_seuratclustering) <- "predicted.celltype.l3"
names <- c("Plasma","cDC2_2")
B_seuratclustering <- subset(B_seuratclustering, idents=names ,invert=TRUE)
DimPlot(B_seuratclustering, reduction = "umap.rerun", group.by = "predicted.celltype.l3",label=T,label.size = 3)

B_seuratclustering <- RunPCA(B_seuratclustering,npcs=100)

p <- ElbowPlot(B_seuratclustering,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
B_seuratclustering <- RunUMAP(B_seuratclustering, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun1")
DimPlot(B_seuratclustering, reduction = "umap.rerun1",  group.by = "orig.ident")

#------------------------------------------------------------------------------
# Perform B_seuratclustering
#------------------------------------------------------------------------------

B_seuratclustering <- FindNeighbors(B_seuratclustering, reduction = "pca", dims = 1:50)
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(0.1), cluster.name = "harmony_cluster_0.1")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(0.2), cluster.name = "harmony_cluster_0.2")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(0.3), cluster.name = "harmony_cluster_0.3")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(0.4), cluster.name = "harmony_cluster_0.4")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(0.5), cluster.name = "harmony_cluster_0.5")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(0.6), cluster.name = "harmony_cluster_0.6")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(0.7), cluster.name = "harmony_cluster_0.7")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(0.8), cluster.name = "harmony_cluster_0.8")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(0.9), cluster.name = "harmony_cluster_0.9")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(1.0), cluster.name = "harmony_cluster_1.0")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(1.1), cluster.name = "harmony_cluster_1.1")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(1.2), cluster.name = "harmony_cluster_1.2")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(1.3), cluster.name = "harmony_cluster_1.3")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(1.4), cluster.name = "harmony_cluster_1.4")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(1.5), cluster.name = "harmony_cluster_1.5")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(1.6), cluster.name = "harmony_cluster_1.6")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(1.7), cluster.name = "harmony_cluster_1.7")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(1.8), cluster.name = "harmony_cluster_1.8")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(1.9), cluster.name = "harmony_cluster_1.9")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(2.0), cluster.name = "harmony_cluster_2.0")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(2.1), cluster.name = "harmony_cluster_2.1")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(2.2), cluster.name = "harmony_cluster_2.2")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(2.3), cluster.name = "harmony_cluster_2.3")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(2.4), cluster.name = "harmony_cluster_2.4")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(2.5), cluster.name = "harmony_cluster_2.5")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(2.6), cluster.name = "harmony_cluster_2.6")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(2.7), cluster.name = "harmony_cluster_2.7")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(2.8), cluster.name = "harmony_cluster_2.8")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(2.9), cluster.name = "harmony_cluster_2.9")
B_seuratclustering <- FindClusters(B_seuratclustering, resolution=c(3.0), cluster.name = "harmony_cluster_3.0")

#------------------------------------------------------------------------------
# Inspect First Round Clusters
#------------------------------------------------------------------------------

pdf("66_UMAP_Plots_Post_B_seuratclustering.pdf")

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_0.1)))))
B_seuratclustering@meta.data$harmony_cluster_0.1 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_0.1, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.1",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_0.2)))))
B_seuratclustering@meta.data$harmony_cluster_0.2 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_0.2, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_0.3)))))
B_seuratclustering@meta.data$harmony_cluster_0.3 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_0.3, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_0.4)))))
B_seuratclustering@meta.data$harmony_cluster_0.4 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_0.4, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_0.5)))))
B_seuratclustering@meta.data$harmony_cluster_0.5 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_0.5, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_0.6)))))
B_seuratclustering@meta.data$harmony_cluster_0.6 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_0.6, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_0.7)))))
B_seuratclustering@meta.data$harmony_cluster_0.7 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_0.7, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_0.8)))))
B_seuratclustering@meta.data$harmony_cluster_0.8 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_0.8, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.8",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_0.9)))))
B_seuratclustering@meta.data$harmony_cluster_0.9 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_0.9, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_1.0)))))
B_seuratclustering@meta.data$harmony_cluster_1.0 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_1.0, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_1.1)))))
B_seuratclustering@meta.data$harmony_cluster_1.1 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_1.1, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_1.2)))))
B_seuratclustering@meta.data$harmony_cluster_1.2 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_1.2, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_1.3)))))
B_seuratclustering@meta.data$harmony_cluster_1.3 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_1.3, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_1.4)))))
B_seuratclustering@meta.data$harmony_cluster_1.4 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_1.4, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_1.5)))))
B_seuratclustering@meta.data$harmony_cluster_1.5 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_1.5, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_1.6)))))
B_seuratclustering@meta.data$harmony_cluster_1.6 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_1.6, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_1.7)))))
B_seuratclustering@meta.data$harmony_cluster_1.7 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_1.7, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_1.8)))))
B_seuratclustering@meta.data$harmony_cluster_1.8 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_1.8, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.8",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_1.9)))))
B_seuratclustering@meta.data$harmony_cluster_1.9 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_1.9, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_2.0)))))
B_seuratclustering@meta.data$harmony_cluster_2.0 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_2.0, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_2.1)))))
B_seuratclustering@meta.data$harmony_cluster_2.1 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_2.1, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_2.2)))))
B_seuratclustering@meta.data$harmony_cluster_2.2 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_2.2, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_2.3)))))
B_seuratclustering@meta.data$harmony_cluster_2.3 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_2.3, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_2.4)))))
B_seuratclustering@meta.data$harmony_cluster_2.4 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_2.4, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_2.5)))))
B_seuratclustering@meta.data$harmony_cluster_2.5 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_2.5, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_2.6)))))
B_seuratclustering@meta.data$harmony_cluster_2.6 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_2.6, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_2.7)))))
B_seuratclustering@meta.data$harmony_cluster_2.7 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_2.7, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_2.8)))))
B_seuratclustering@meta.data$harmony_cluster_2.8 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_2.8, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.8",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_2.9)))))
B_seuratclustering@meta.data$harmony_cluster_2.9 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_2.9, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(B_seuratclustering@meta.data$harmony_cluster_3.0)))))
B_seuratclustering@meta.data$harmony_cluster_3.0 <- factor(x=B_seuratclustering@meta.data$harmony_cluster_3.0, levels=my_levels)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_3.0",label.size = 6,pt.size=0.5,raster=FALSE)

dev.off()

B_seuratclustering  <- RunAzimuth(B_seuratclustering, reference = "pbmcref")
DimPlot(B_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)


#------------------------------------------------------------------------------

# Select Resolution

#------------------------------------------------------------------------------

Idents(B_seuratclustering) <- as.character(B_seuratclustering@meta.data$harmony_cluster_0.8)

DimPlot(B_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_0.8",label=T,label.size = 3,raster=FALSE)

svg("66_UMAP_Plot_Post_B_seuratclustering_Pre_Recoding.svg")
DimPlot(B_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_0.8",label=T,label.size = 3)
dev.off()


B_seuratclustering@meta.data$final_clusters <- B_seuratclustering@meta.data$harmony_cluster_0.8

# if you need to split clusters
# umap_coords <- Embeddings(B_seuratclustering, "umap.rerun1")
# 
# # Add UMAP coordinates to metadata for convenience
# B_seuratclustering@meta.data$UMAP_1 <- umap_coords[, 1]
# B_seuratclustering@meta.data$UMAP_2 <- umap_coords[, 2]
# 
# # Specify thresholds for splitting
# #threshold_x <- 4  # UMAP_1 threshold
# threshold_y <- 5.5 # UMAP_2 threshold
# 
# 
# # Get cells belonging to cluster 1]
# 
# Idents(B_seuratclustering) <- B_seuratclustering@meta.data$final_clusters
# cluster_1_cells <- WhichCells(B_seuratclustering, ident = "0")
# 
# 
# B_seuratclustering@meta.data$final_clusters <- factor(temp1,levels=c(0:13))
# B_seuratclustering@meta.data$final_clusters <- as.character(B_seuratclustering@meta.data$final_clusters)
# for (f in cluster_1_cells) {
#   # Get the row index for the cell in meta.data
#   cell_index <- which(rownames(B_seuratclustering@meta.data) == f)
#   
#   # Get the UMAP_2 coordinate for the current cell 'f'
#   umap_value <- umap_coords[f, 2]  # Get the 2nd dimension of UMAP
#   
#   
#   
#   # Update final_clusters based on the UMAP_2 value
#   B_seuratclustering@meta.data$final_clusters[cell_index] <- ifelse(
#     umap_value >= threshold_y, 
#     "0",  # Assign cluster 1 if above threshold
#     "13"   # Assign cluster 7 if below threshold
#   )
# }
# 
# # Create groups based on UMAP coordinates
# # B_seuratclustering@meta.data$final_clusters <- ifelse(
# #   umap_coords[, 1] >= threshold_x & umap_coords[, 2] >= threshold_y, 
# #   "Group 1", 
# #   "Group 2"
# # )
# 

B_seuratclustering@meta.data$final_clusters <- B_seuratclustering@meta.data$harmony_cluster_0.8
# Visualize the split groups on the UMAP plot
DimPlot(B_seuratclustering, group.by = "final_clusters",reduction = "umap.rerun1",label=TRUE)

# 
# 
# temp1 <- as.character(B_seuratclustering@meta.data$final_clusters)
# temp1 <- ifelse(temp1=="2","1",temp1)
# temp1 <- ifelse(temp1=="3","1",temp1)
# temp1 <- ifelse(temp1=="4","1",temp1)
# temp1 <- ifelse(temp1=="5","1",temp1)
# temp1 <- ifelse(temp1=="7","1",temp1)
# 
# 
# 
# B_seuratclustering@meta.data$final_clusters <- factor(temp1)
# temp0 <- rev(sort(table(B_seuratclustering@meta.data$final_clusters)))
# temp1 <- as.character(B_seuratclustering@meta.data$final_clusters)
# for (i in 1:length(temp0)) {
#   temp1 <- ifelse(temp1==names(temp0[i]),paste(c("X",i-1),sep="",collapse=""),temp1)
#   
# }
# 
# temp1 <- str_replace_all(temp1,"X","")
# B_seuratclustering@meta.data$final_clusters <- factor(temp1,levels=as.character(c(0:(length(temp0)-1))))
# 
# Idents(B_seuratclustering) <- as.character(B_seuratclustering@meta.data$final_clusters)
# DimPlot(B_seuratclustering, reduction = "umap.rerun1", group.by = "final_clusters",label=T,label.size = 3)
# 
# 



#------------------------------------------------------------------------------

# Perform Characterization

#------------------------------------------------------------------------------



###### rerun Azimuth ################

temp0 <- sort(unique(B_seuratclustering@meta.data$final_clusters))
B_seuratclustering  <- RunAzimuth(B_seuratclustering, reference = "pbmcref")
DimPlot(B_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(B_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)



temp.cluster <- as.character(Idents(B_seuratclustering))
temp.sample <- B_seuratclustering@meta.data$orig.ident
temp.class.1 <- B_seuratclustering@meta.data$predicted.celltype.l1
temp.class.2 <- B_seuratclustering@meta.data$predicted.celltype.l2
temp.class.3 <- B_seuratclustering@meta.data$predicted.celltype.l3

final.preds.out <- cbind(colnames(B_seuratclustering),temp.sample,temp.cluster,temp.class.1,temp.class.2,temp.class.3)
final.preds.out <- as.data.frame(final.preds.out)



max.pred <- NULL
for (i in 1:length(temp0)) {
  print(i)
  svg(paste(c("74_Bseurat_Bar_Plot_Azimuth_Level3_Annotation_Summary_for_Cluster_",temp0[i],".svg"),collapse="",sep=""))
  par(mfrow=c(1,1),mar=c(10, 4, 5, 2))
  barplot(table(final.preds.out[final.preds.out$temp.cluster==temp0[i],dimnames(final.preds.out)[[2]]=="temp.class.3"])/sum(table(final.preds.out[final.preds.out$temp.cluster==temp0[i],dimnames(final.preds.out)[[2]]=="temp.class.3"])),ylab="Membership Proportion",las = 2,space=0,cex.names = 0.7,main="Azimuth Level 3 Annotation") / abline(h=0)
  dev.off()
  temptemp <- table(final.preds.out[final.preds.out$temp.cluster==temp0[i],dimnames(final.preds.out)[[2]]=="temp.class.3"])/sum(table(final.preds.out[final.preds.out$temp.cluster==temp0[i],dimnames(final.preds.out)[[2]]=="temp.class.3"]))
  temptemp <- names(rev(sort(temptemp))[1])
  max.pred <- c(max.pred,temptemp)
}

max.pred <- cbind(temp0,max.pred)


temp7 <- names(table(as.character(final.preds.out$temp.class.3)))
sumarize.cluster.types <- NULL
for (i in 1:length(temp0)) {
  print(i)
  temp1 <- final.preds.out[final.preds.out$temp.cluster==temp0[i],]
  temp2 <- table(temp1$temp.class.3)/sum(table(temp1$temp.class.3))
  if(length(temp2)<length(temp7)) {
    temp3 <- setdiff(as.character(temp7),as.character(names(temp2)))
    temp4 <- rep(0,length(temp3))
    names(temp4) <- temp3
    temp4 <- c(temp2,temp4)
    temp4 <- temp4[temp7]
  } else {
    temp4 <- temp2[temp7]
  }
  sumarize.cluster.types <- rbind(sumarize.cluster.types,as.numeric(temp4))
}

dimnames(sumarize.cluster.types)[[1]] <- temp0
dimnames(sumarize.cluster.types)[[2]] <- temp7
ppp <- t(as.matrix(sumarize.cluster.types))
ppp <- ifelse(ppp<0.01,0,ppp)
svg("74_Bseurat_Pheatmap_Plot_Azimuth_Level3_Annotation_Cross_Cluster_Summary.svg",width=20,height=20)
print(pheatmap::pheatmap(ppp,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="white"))
dev.off()

pheatmap::pheatmap(ppp,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="white")

svg("75_Bseurat_UMAP_Plot_Post_Pruning_Annotation_Level1_Pre_B_seuratclustering.svg")
DimPlot(B_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l1"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

DimPlot(B_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l1"),label=T,label.size = 3,repel=T,raster=FALSE) 


svg("76_UMAP_Plot_Post_Pruning_Annotation_Level2_B_seuratclustering.svg")
DimPlot(B_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l2"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

DimPlot(B_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l2"),label=T,label.size = 3,repel=T,raster=FALSE) 


svg("77_UMAP_Plot_Post_Pruning_Annotation_Level3_B_seuratclustering.svg")
DimPlot(B_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

DimPlot(B_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T,raster=FALSE) 

#---------------------------
#final annotation level 1 

#------------------------------

my_levels <- c(0:1)

B_seuratclustering@meta.data$final_clusters <- factor(x=B_seuratclustering@meta.data$final_clusters, levels=my_levels)


#---------------------------
#final annontation level 3  

#------------------------------

temp1 <- as.character(B_seuratclustering@meta.data$predicted.celltype.l3)
temp2 <- as.character(B_seuratclustering@meta.data$final_clusters)
names(temp2) <- dimnames(B_seuratclustering@meta.data)[[1]]
temp3 <- NULL
for(i in levels(B_seuratclustering@meta.data$final_clusters)) {
  print(i)
  temp5 <- as.character(i)
  temp6 <- temp1[temp2==temp5]
  temp7 <- names(rev(sort(table(temp6))))[1]
  temp8 <- names(temp2)[temp2==temp5]
  temp9 <- rep(temp7,length(temp8))
  names(temp9) <- temp8
  temp3 <- c(temp3,temp9)
}
temp3 <- temp3[names(temp2)]
B_seuratclustering@meta.data$final.ann.3<- as.factor(temp3)

DimPlot(B_seuratclustering, label=TRUE,group.by="final.ann.3", reduction = "umap.rerun1")


##### Stacked Plots 
# level.order <- as.character(table(B_seuratclustering@meta.data$final_clusters))
# temp <- B_seuratclustering@meta.data
# #### sample and cell type 
# temp <- as.data.frame(temp[,c(46,13)])
# temptemp <- apply(temp,1,paste,collapse="-",sep="-")
# temptemptemp <- table(temptemp)
# temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
# temptemp <- str_split(as.character(temp[,1]),"-")
# temptemp <- as.data.frame(temptemp)
# temptemp <- t(temptemp)
# temp <- cbind(temp,temptemp)
# temptemp <- temp[,c(3:4)]
# temptemp <- apply(temptemp,1,paste,collapse="_",sep="_")
# temp <- cbind(temp,temptemp)
# rownames(temp) <- temp[,1]
# temp[,1] <- temp[,5]
# temp <- temp[,-c(5)]
# temp <- temp[,c(1,3,4,2)]
# dimnames(temp)[[2]] <- c("CellType_Cluster","Cluster","CellType","nCells")
# temp <- as.data.frame(temp)
# temp$nCells <- as.numeric(as.character(temp$nCells))
# temp$CellType_Cluster <- factor(as.character(temp$CellType_Cluster))
# temp$CellType <- factor(as.character(temp$CellType))
# temp$Cluster <- factor(as.numeric(as.character(temp$Cluster)))
# temp$CellType_nCells <-  paste(temp$CellType, temp$nCells, sep = "_")
# 
# 
# 
# bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
#   geom_bar(width = 1, stat = "identity",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))#+geom_text(size = 1.5, position = position_stack(vjust = 0.2))
# bp


B_seuratclustering@meta.data$cluster_celltype <- B_seuratclustering@meta.data$final_clusters

temp1 <- as.character(B_seuratclustering@meta.data$cluster_celltype)
temp1 <- ifelse(temp1=="0","0 :: B memory kappa",temp1)
temp1 <- ifelse(temp1=="1","1 :: B intermediate kappa",temp1)
B_seuratclustering@meta.data$cluster_celltype <- temp1

DimPlot(B_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1")



library(tidyr)

celltype_percentages_wide <- table(B_seuratclustering@meta.data$cluster_celltype, B_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()

bcells_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100

print(t(bcells_celltype_percentages_wide))
print(bcells_celltype_percentages_wide)



#level.order <- as.character(levels(B_seuratclustering@meta.data$predicted.celltype.l3))
temp <- B_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(1,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
#temp$Sample <- factor(as.character(temp$Sample),levels=c("YA30","YA38","YA4","YA8","YA10","YA12","YA16","YA18"))
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Sample') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Sample') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)




##### class##################

DimPlot(B_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1",split.by="class",raster=FALSE)



temp <- B_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(5,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)

temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Class') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Class') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)



###### B_seuratclustering Pheatmap################

#----------------------------------------------

###### B_seuratclustering Characterization 
#------------------------------------------

###################################
#PCA Plot Cor = F Magnitude Based
##################################


level.order <- as.character(levels(B_seuratclustering@meta.data$cluster_celltype))
temp <- B_seuratclustering@meta.data
#### sample and predicted
temp <- as.data.frame(temp[,c(1,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
temp$Proportion <- (temp$nCells / ave(temp$nCells, temp$Sample, FUN = sum)) * 100


mat_temp <- temp[,c(2,3,5)]
mat_temp$CellType<-gsub(" ", "_", mat_temp$CellType)
cell_types <- unique(mat_temp$CellType)
samples <- unique(mat_temp$Sample)
mat <- matrix(0, nrow = length(samples), ncol = length(cell_types), dimnames = list(samples, cell_types))



for(i in 1:nrow(mat_temp)) {
  sample <- mat_temp[i, "Sample"]
  cell_type <- mat_temp[i, "CellType"]
  proportion <- mat_temp[i, "Proportion"]
  mat[sample, cell_type] <- proportion
}



shapes.2.use <- c(rep(15,6),rep(19,15))
col.2.use <-c(rep("red",6),rep("green",15))



#pca.results_mag <- princomp(t(mat),cor=F)
pca.results_mag <- prcomp(t(mat), center = TRUE, scale. = FALSE)
#pca.loadings <- loadings(pca.results_mag)
pca.loadings <- pca.results_mag$rotation
totalvar <- (pca.results_mag$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c("HAND04_HV","HAND20_HV","HAND46_HV","HAND50_HV","HAND52_HV","HAND88_HV","HAND98_HV","YA100_PC","YA102_PC","YA104_PC","YA106_PC","YA110_PC","YA66_PC","YA68_PC","YA70_PC","YA74_PC","YA82_PC","YA88_PC","YA92_PC","YA94_PC"),cex=0.75,col="black",pos = 1, offset = 1)



###################################
#PCA Plot Cor = T Pattern Based
##################################

#PCA PC1 PC2 COR T


#pca.results <- princomp(t(mat),cor=T)
mat<-t(mat)[ , which(apply(t(mat), 2, var) != 0)]

pca.results <- prcomp(mat, center = TRUE, scale. = TRUE)

#pca.loadings <- loadings(pca.results)
pca.loadings <- pca.results$rotation
totalvar <- (pca.results$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c("HAND04_HV","HAND20_HV","HAND46_HV","HAND50_HV","HAND52_HV","HAND88_HV","HAND98_HV","YA100_PC","YA102_PC","YA104_PC","YA106_PC","YA110_PC","YA66_PC","YA68_PC","YA70_PC","YA74_PC","YA82_PC","YA88_PC","YA92_PC","YA94_PC"),cex=0.75,col="black",pos = 1, offset = 0.5)


##-----------------------
#Pheatmap Percentage Cluster
##-----------------------
#colnames(mat) <- gsub("_"," ",colnames(mat))
#colnames(mat) <- gsub(" ","_",colnames(mat))
print(pheatmap::pheatmap(mat,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="Black"))

##-----------------------
#Pheatmap Correlation Cluster
##-----------------------
correlation_mat<-cor(mat)
print(pheatmap::pheatmap(correlation_mat,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="black"))


##-----------------------
#Pheatmap ZScore Cluster
##-----------------------
mat <- t(mat)
pattern <- "_HV"
rowkeep <- grep(pattern, rownames(mat))
mat_hv <- mat[rowkeep, , drop = FALSE]  # Keep matrix structure even if one row

# Handle single HV case for column means and standard deviations
hv_means <- if (nrow(mat_hv) > 1) colMeans(mat_hv) else as.numeric(mat_hv)
hv_sd <- if (nrow(mat_hv) > 1) colSds(mat_hv) else rep(0, ncol(mat_hv))

# Safeguard against division by zero (if HV_SD is zero, replace with a small value)
hv_sd[hv_sd == 0] <- 1e-10

num_rows <- nrow(mat)
num_cols <- ncol(mat)

# Initialize standardized matrix
standardized_mat <- matrix(NA, nrow = num_rows, ncol = num_cols)

# Standardize each entry based on HV means and standard deviations
for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    entry <- mat[i, j]
    s <- match(colnames(mat)[j], colnames(mat_hv))
    # Standardize entry
    standardized_entry <- (entry - hv_means[s]) / hv_sd[s]
    standardized_mat[i, j] <- standardized_entry
  }
}

rownames(standardized_mat) <- rownames(mat)
colnames(standardized_mat) <- colnames(mat)

zscore_mat<-standardized_mat[, !apply(is.na(standardized_mat), 2, any)]
zscore_final <- zscore_mat
num_rows <- nrow(zscore_final)
num_cols <- ncol(zscore_final)
for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    if (zscore_final[i,j]>=2) {
      zscore_final[i,j]<-1
    }
    else if (zscore_final[i,j]<=-2) {
      zscore_final[i,j]<-(-1)
    }
    else {
      zscore_final[i,j]<-0
    }
  }
}
zscore_mat <-round(zscore_mat, digits=2)
zscore_mat <- format(zscore_mat, scientific = FALSE, digits = 2)
number_colors <- ifelse(zscore_mat >= 2 | zscore_mat <= -2, "white", "black")


pheatmapobj <-pheatmap(t(zscore_final),scale="none",fontsize_row=8,display_numbers=t(zscore_mat),number_color=t(number_colors))
reordered_number_colors <- number_colors[pheatmapobj$tree_col$order, pheatmapobj$tree_row$order]
pheatmap::pheatmap(
  t(zscore_final), 
  scale = "none", 
  fontsize_row = 8, 
  display_numbers = t(zscore_mat), 
  number_color = "black", 
  cluster_rows = TRUE, 
  cluster_cols = TRUE
)
saveRDS(B_seuratclustering,"B_seuratclustering.rds")
#------------------------------------------------------------------------------


#CD4_T cells


#------------------------------------------------------------------------------
CD4_T_seurat <- RunPCA(CD4_T_seurat,npcs=100)

p <- ElbowPlot(CD4_T_seurat,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
CD4_T_seurat <- RunUMAP(CD4_T_seurat, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun")
DimPlot(CD4_T_seurat, reduction = "umap.rerun", split.by = "orig.ident", group.by = "orig.ident",ncol=3)


CD4_T_seuratclustering <-CD4_T_seurat
CD4_T_seuratclustering[["RNA"]] <- JoinLayers(CD4_T_seuratclustering[["RNA"]])
CD4_T_seuratclustering <- RunAzimuth(CD4_T_seuratclustering, reference = "pbmcref")


DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()

table(CD4_T_seuratclustering@meta.data$predicted.celltype.l3)



Idents(CD4_T_seuratclustering) <- "predicted.celltype.l3"
names <- c("CD8 Naive","CD8 Naive_2","CD8 Proliferating","CD8 TCM_1","CD8 TCM_2","CD8 TCM_3","CD8 TEM_1","CD8 TEM_2","CD8 TEM_3","cDC2_2","dnT_1","dnT_2","MAIT","NK Proliferating")
CD4_T_seuratclustering <- subset(CD4_T_seuratclustering, idents=names ,invert=TRUE)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", group.by = "predicted.celltype.l3",label=T,label.size = 3)

CD4_T_seuratclustering <- RunPCA(CD4_T_seuratclustering,npcs=100)

p <- ElbowPlot(CD4_T_seuratclustering,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
CD4_T_seuratclustering <- RunUMAP(CD4_T_seuratclustering, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun1")




#------------------------------------------------------------------------------
# Perform CD4_T_seuratclustering
#------------------------------------------------------------------------------

CD4_T_seuratclustering <- FindNeighbors(CD4_T_seuratclustering, reduction = "pca", dims = 1:50)
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(0.1), cluster.name = "harmony_cluster_0.1")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(0.2), cluster.name = "harmony_cluster_0.2")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(0.3), cluster.name = "harmony_cluster_0.3")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(0.4), cluster.name = "harmony_cluster_0.4")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(0.5), cluster.name = "harmony_cluster_0.5")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(0.6), cluster.name = "harmony_cluster_0.6")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(0.7), cluster.name = "harmony_cluster_0.7")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(0.8), cluster.name = "harmony_cluster_0.8")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(0.9), cluster.name = "harmony_cluster_0.9")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(1.0), cluster.name = "harmony_cluster_1.0")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(1.1), cluster.name = "harmony_cluster_1.1")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(1.2), cluster.name = "harmony_cluster_1.2")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(1.3), cluster.name = "harmony_cluster_1.3")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(1.4), cluster.name = "harmony_cluster_1.4")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(1.5), cluster.name = "harmony_cluster_1.5")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(1.6), cluster.name = "harmony_cluster_1.6")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(1.7), cluster.name = "harmony_cluster_1.7")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(1.8), cluster.name = "harmony_cluster_1.8")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(1.9), cluster.name = "harmony_cluster_1.9")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(2.0), cluster.name = "harmony_cluster_2.0")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(2.1), cluster.name = "harmony_cluster_2.1")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(2.2), cluster.name = "harmony_cluster_2.2")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(2.3), cluster.name = "harmony_cluster_2.3")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(2.4), cluster.name = "harmony_cluster_2.4")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(2.5), cluster.name = "harmony_cluster_2.5")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(2.6), cluster.name = "harmony_cluster_2.6")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(2.7), cluster.name = "harmony_cluster_2.7")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(2.8), cluster.name = "harmony_cluster_2.8")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(2.9), cluster.name = "harmony_cluster_2.9")
CD4_T_seuratclustering <- FindClusters(CD4_T_seuratclustering, resolution=c(3.0), cluster.name = "harmony_cluster_3.0")

#------------------------------------------------------------------------------
# Inspect First Round Clusters
#------------------------------------------------------------------------------

pdf("66_UMAP_Plots_Post_CD4_T_seuratclustering.pdf")

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_0.1)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_0.1 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_0.1, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.1",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_0.2)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_0.2 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_0.2, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_0.3)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_0.3 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_0.3, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_0.4)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_0.4 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_0.4, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_0.5)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_0.5 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_0.5, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_0.6)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_0.6 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_0.6, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_0.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_0.7)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_0.7 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_0.7, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_0.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_0.8)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_0.8 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_0.8, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_0.8",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_0.9)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_0.9 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_0.9, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_0.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_1.0)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_1.0 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_1.0, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_1.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_1.1)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_1.1 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_1.1, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_1.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_1.2)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_1.2 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_1.2, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_1.3)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_1.3 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_1.3, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_1.4)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_1.4 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_1.4, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_1.5)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_1.5 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_1.5, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_1.6)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_1.6 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_1.6, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_1.7)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_1.7 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_1.7, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_1.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_1.8)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_1.8 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_1.8, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_1.8",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_1.9)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_1.9 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_1.9, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_1.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_2.0)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_2.0 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_2.0, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_2.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_2.1)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_2.1 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_2.1, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_2.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_2.2)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_2.2 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_2.2, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_2.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_2.3)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_2.3 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_2.3, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_2.4)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_2.4 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_2.4, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_2.5)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_2.5 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_2.5, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_2.6)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_2.6 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_2.6, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_2.7)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_2.7 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_2.7, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_2.8)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_2.8 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_2.8, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.8",label.size = 3,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_2.9)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_2.9 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_2.9, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_3.0)))))
CD4_T_seuratclustering@meta.data$harmony_cluster_3.0 <- factor(x=CD4_T_seuratclustering@meta.data$harmony_cluster_3.0, levels=my_levels)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_3.0",label.size = 6,pt.size=0.5,raster=FALSE)

dev.off()

CD4_T_seuratclustering  <- RunAzimuth(CD4_T_seuratclustering, reference = "pbmcref")
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)


Idents(CD4_T_seuratclustering) <- "predicted.celltype.l3"
names <- c("CD8 Naive_2","CD8 TCM_2","CD8 TCM_3","CD8 TEM_3","dnT_1","dnT_2","MAIT","NK Proliferating")
CD4_T_seuratclustering <- subset(CD4_T_seuratclustering, idents=names ,invert=TRUE)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)


#------------------------------------------------------------------------------

# Select Resolution

#------------------------------------------------------------------------------

Idents(CD4_T_seuratclustering) <- as.character(CD4_T_seuratclustering@meta.data$harmony_cluster_1.0)

DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_1.0",label=T,label.size = 3,raster=FALSE)

svg("66_UMAP_Plot_Post_CD4_T_seuratclustering_Pre_Recoding.svg")
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_1.0",label=T,label.size = 3)
dev.off()


CD4_T_seuratclustering@meta.data$final_clusters <- CD4_T_seuratclustering@meta.data$harmony_cluster_1.0



temp1 <- as.character(CD4_T_seuratclustering@meta.data$final_clusters)
temp1 <- ifelse(temp1=="12","0",temp1)
temp1 <- ifelse(temp1=="9","0",temp1)
temp1 <- ifelse(temp1=="5","0",temp1)
temp1 <- ifelse(temp1=="13","0",temp1)
temp1 <- ifelse(temp1=="16","0",temp1)
temp1 <- ifelse(temp1=="14","3",temp1)
temp1 <- ifelse(temp1=="15","4",temp1)
temp1 <- ifelse(temp1=="11","3",temp1)
temp1 <- ifelse(temp1=="6","3",temp1)


CD4_T_seuratclustering@meta.data$final_clusters <- factor(temp1)
temp0 <- rev(sort(table(CD4_T_seuratclustering@meta.data$final_clusters)))
temp1 <- as.character(CD4_T_seuratclustering@meta.data$final_clusters)
for (i in 1:length(temp0)) {
  temp1 <- ifelse(temp1==names(temp0[i]),paste(c("X",i-1),sep="",collapse=""),temp1)
  
}

temp1 <- str_replace_all(temp1,"X","")
CD4_T_seuratclustering@meta.data$final_clusters <- factor(temp1,levels=as.character(c(0:(length(temp0)-1))))

Idents(CD4_T_seuratclustering) <- as.character(CD4_T_seuratclustering@meta.data$final_clusters)
DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", group.by = "final_clusters",label=T,label.size = 3)


#------------------------------------------------------------------------------

# Perform Characterization

#------------------------------------------------------------------------------

###### rerun Azimuth ################


DimPlot(CD4_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)


#---------------------------
#final annotation level 1 

#------------------------------

my_levels <- c(0:9)

CD4_T_seuratclustering@meta.data$final_clusters <- factor(x=CD4_T_seuratclustering@meta.data$final_clusters, levels=my_levels)


#---------------------------
#final annontation level 3  

#------------------------------

temp1 <- as.character(CD4_T_seuratclustering@meta.data$predicted.celltype.l3)
temp2 <- as.character(CD4_T_seuratclustering@meta.data$final_clusters)
names(temp2) <- dimnames(CD4_T_seuratclustering@meta.data)[[1]]
temp3 <- NULL
for(i in levels(CD4_T_seuratclustering@meta.data$final_clusters)) {
  print(i)
  temp5 <- as.character(i)
  temp6 <- temp1[temp2==temp5]
  temp7 <- names(rev(sort(table(temp6))))[1]
  temp8 <- names(temp2)[temp2==temp5]
  temp9 <- rep(temp7,length(temp8))
  names(temp9) <- temp8
  temp3 <- c(temp3,temp9)
}
temp3 <- temp3[names(temp2)]
CD4_T_seuratclustering@meta.data$final.ann.3<- as.factor(temp3)

DimPlot(CD4_T_seuratclustering, label=TRUE,group.by="final.ann.3", reduction = "umap.rerun1")


##### Stacked Plots 
# level.order <- as.character(table(CD4_T_seuratclustering@meta.data$final_clusters))
# temp <- CD4_T_seuratclustering@meta.data
# #### sample and cell type 
# temp <- as.data.frame(temp[,c(46,13)])
# temptemp <- apply(temp,1,paste,collapse="-",sep="-")
# temptemptemp <- table(temptemp)
# temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
# temptemp <- str_split(as.character(temp[,1]),"-")
# temptemp <- as.data.frame(temptemp)
# temptemp <- t(temptemp)
# temp <- cbind(temp,temptemp)
# temptemp <- temp[,c(3:4)]
# temptemp <- apply(temptemp,1,paste,collapse="_",sep="_")
# temp <- cbind(temp,temptemp)
# rownames(temp) <- temp[,1]
# temp[,1] <- temp[,5]
# temp <- temp[,-c(5)]
# temp <- temp[,c(1,3,4,2)]
# dimnames(temp)[[2]] <- c("CellType_Cluster","Cluster","CellType","nCells")
# temp <- as.data.frame(temp)
# temp$nCells <- as.numeric(as.character(temp$nCells))
# temp$CellType_Cluster <- factor(as.character(temp$CellType_Cluster))
# temp$CellType <- factor(as.character(temp$CellType))
# temp$Cluster <- factor(as.numeric(as.character(temp$Cluster)))
# temp$CellType_nCells <-  paste(temp$CellType, temp$nCells, sep = "_")
# 
# 
# 
# bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
#   geom_bar(width = 1, stat = "identity",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))#+geom_text(size = 1.5, position = position_stack(vjust = 0.2))
# bp
# bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
#   geom_bar(width = 1,stat = "identity",position="fill",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
# bp




CD4_T_seuratclustering@meta.data$cluster_celltype <- paste( CD4_T_seuratclustering@meta.data$final_clusters, CD4_T_seuratclustering@meta.data$final.ann.3, sep = " :: ")



DimPlot(CD4_T_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1")





library(tidyr)
celltype_percentages_wide <- table(CD4_T_seuratclustering@meta.data$cluster_celltype, CD4_T_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()

CD4_T_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100

print(CD4_T_celltype_percentages_wide)




celltype_wide <-table(CD4_T_seuratclustering@meta.data$cluster_celltype, CD4_T_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()

print(celltype_wide)

temp <- CD4_T_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(1,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
temp$Sample <- factor(temp$Sample,c("HAND04_HV","HAND08_HV","HAND20_HV","HAND46_HV","HAND50_HV","HAND52_HV","HAND88_HV","HAND98_HV","YA66_PC","YA68_PC","YA70_PC","YA72_PC","YA74_PC","YA80_PC","YA82_PC","YA84_PC","YA88_PC","YA90_PC","YA92_PC","YA94_PC","YA100_PC","YA102_PC","YA104_PC","YA106_PC","YA110_PC"))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Sample') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Sample') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)




##### class##################

DimPlot(CD4_T_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1",split.by="class",raster=FALSE)


temp <- CD4_T_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(5,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)

temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Class') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Class') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=5)) +scale_y_continuous(labels = scales::percent)
p<-ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Class') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=0.5,size=5)) +scale_y_continuous(labels = scales::percent)
###### CD4_T_seuratclustering Pheatmap################

#----------------------------------------------

###### CD4_T_seuratclustering Characterization 
#------------------------------------------

###################################
#PCA Plot Cor = F Magnitude Based
##################################


level.order <- as.character(levels(CD4_T_seuratclustering@meta.data$cluster_celltype))
temp <- CD4_T_seuratclustering@meta.data
#### sample and predicted
temp <- as.data.frame(temp[,c(1,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
temp$Proportion <- (temp$nCells / ave(temp$nCells, temp$Sample, FUN = sum)) * 100


mat_temp <- temp[,c(2,3,5)]
mat_temp$CellType<-gsub(" ", "_", mat_temp$CellType)
cell_types <- unique(mat_temp$CellType)
samples <- unique(mat_temp$Sample)
mat <- matrix(0, nrow = length(samples), ncol = length(cell_types), dimnames = list(samples, cell_types))



for(i in 1:nrow(mat_temp)) {
  sample <- mat_temp[i, "Sample"]
  cell_type <- mat_temp[i, "CellType"]
  proportion <- mat_temp[i, "Proportion"]
  mat[sample, cell_type] <- proportion
}





shapes.2.use <- c(rep(15,8),rep(19,19))
col.2.use <-c(rep("green",8),rep("red",19))



#pca.results_mag <- princomp(t(mat),cor=F)
pca.results_mag <- prcomp(t(mat), center = TRUE, scale. = FALSE)
#pca.loadings <- loadings(pca.results_mag)
pca.loadings <- pca.results_mag$rotation
totalvar <- (pca.results_mag$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)



###################################
#PCA Plot Cor = T Pattern Based
##################################

#PCA PC1 PC2 COR T


#pca.results <- princomp(t(mat),cor=T)
pca.results <- prcomp(t(mat), center = TRUE, scale. = TRUE)

#pca.loadings <- loadings(pca.results)
pca.loadings <- pca.results$rotation
totalvar <- (pca.results$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)



##-----------------------
#Pheatmap Percentage Cluster
##-----------------------
#colnames(mat) <- gsub("_"," ",colnames(mat))
print(pheatmap::pheatmap(t(mat),scale="none",fontsize_row=8,display_numbers=TRUE,number_color="Black"))
##-----------------------
#Pheatmap Correlation Cluster
##-----------------------
correlation_mat<-cor(t(mat))
print(pheatmap::pheatmap(correlation_mat,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="black"))


##-----------------------
#Pheatmap ZScore Cluster
##-----------------------
pattern <- "_HV"
rowkeep <- grep(pattern,rownames(mat))
mat_hv <- mat[rowkeep,]
hv_means<-colMeans(mat_hv)
hv_sd <- colSds(mat_hv)

num_rows <- nrow(mat)
num_cols <- ncol(mat)

standardized_mat <- matrix(NA, nrow = nrow(mat), ncol = ncol(mat))

for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    entry <- mat[i, j]
    s <- match(colnames(mat)[j], colnames(mat_hv))
    print(s)
    standardized_entry <- (entry - hv_means[s]) / hv_sd[s]
    print(standardized_entry)
    standardized_mat[i, j] <- standardized_entry
    
  }
}

rownames(standardized_mat) <- rownames(mat)
colnames(standardized_mat) <- colnames(mat)

zscore_mat<-standardized_mat[, !apply(is.na(standardized_mat), 2, any)]
zscore_final <- zscore_mat
num_rows <- nrow(zscore_final)
num_cols <- ncol(zscore_final)
for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    if (zscore_final[i,j]>=2) {
      zscore_final[i,j]<-1
    }
    else if (zscore_final[i,j]<=-2) {
      zscore_final[i,j]<-(-1)
    }
    else {
      zscore_final[i,j]<-0
    }
  }
}


#zscore_final<-zscore_final[-rowkeep,]
#zscore_mat<-zscore_mat[-rowkeep,]

zscore_mat <-round(zscore_mat, digits=2)
number_colors <- ifelse(zscore_mat >= 2 | zscore_mat <= -2, "white", "black")

pheatmapobj <-pheatmap(t(zscore_final),scale="none",fontsize_row=8,display_numbers=t(zscore_mat),number_color=t(number_colors))
reordered_number_colors <- number_colors[pheatmapobj$tree_col$order, pheatmapobj$tree_row$order]



pheatmap::pheatmap(
  t(zscore_final), 
  scale = "none", 
  fontsize_row = 8, 
  display_numbers = t(zscore_mat), 
  number_color = t(reordered_number_colors), 
  cluster_rows = TRUE, 
  cluster_cols = TRUE
)

saveRDS(CD4_T_seuratclustering,file="CD4_T_seuratclustering.rds")

#------------------------------------------------------------------------------

#CD8_T cells



#------------------------------------------------------------------------------
#------------------------------------------------------------------------------


#CD8_T cells


#------------------------------------------------------------------------------
CD8_T_seurat <- RunPCA(CD8_T_seurat,npcs=100)

p <- ElbowPlot(CD8_T_seurat,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
CD8_T_seurat <- RunUMAP(CD8_T_seurat, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun")
DimPlot(CD8_T_seurat, reduction = "umap.rerun", split.by = "orig.ident", group.by = "orig.ident",ncol=3)


CD8_T_seuratclustering <-CD8_T_seurat
CD8_T_seuratclustering[["RNA"]] <- JoinLayers(CD8_T_seuratclustering[["RNA"]])
CD8_T_seuratclustering <- RunAzimuth(CD8_T_seuratclustering, reference = "pbmcref")
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l1"),label=T,label.size = 3,repel=T) + NoLegend()


svg("64_UMAP_Plot_Post_Annotation_Level1_Pre_Clustering.svg")
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l1"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

svg("65_UMAP_Plot_Post_Annotation_Level2_Pre_Clustering.svg")
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l2"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

svg("66_UMAP_Plot_Post_Annotation_Level3_Pre_Clustering.svg")
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()


table(CD8_T_seuratclustering@meta.data$predicted.celltype.l3)

Idents(CD8_T_seuratclustering) <- "predicted.celltype.l3"
names <- c("CD4 CTL","CD4 TCM_2","CD4 TCM_3","CD4 TEM_1","dnT_1","dnT_2","gdT_1","gdT_3","MAIT","NK Proliferating","NK_1","NK_3","NK_4","NK_CD56bright")
CD8_T_seuratclustering <- subset(CD8_T_seuratclustering, idents=names ,invert=TRUE)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun", group.by = "predicted.celltype.l3",label=T,label.size = 3)

CD8_T_seuratclustering <- RunPCA(CD8_T_seuratclustering,npcs=100)

p <- ElbowPlot(CD8_T_seuratclustering,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
CD8_T_seuratclustering <- RunUMAP(CD8_T_seuratclustering, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun1")




#------------------------------------------------------------------------------
# Perform CD8_T_seuratclustering
#------------------------------------------------------------------------------

CD8_T_seuratclustering <- FindNeighbors(CD8_T_seuratclustering, reduction = "pca", dims = 1:50)
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(0.1), cluster.name = "harmony_cluster_0.1")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(0.2), cluster.name = "harmony_cluster_0.2")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(0.3), cluster.name = "harmony_cluster_0.3")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(0.4), cluster.name = "harmony_cluster_0.4")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(0.5), cluster.name = "harmony_cluster_0.5")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(0.6), cluster.name = "harmony_cluster_0.6")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(0.7), cluster.name = "harmony_cluster_0.7")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(0.8), cluster.name = "harmony_cluster_0.8")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(0.9), cluster.name = "harmony_cluster_0.9")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(1.0), cluster.name = "harmony_cluster_1.0")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(1.1), cluster.name = "harmony_cluster_1.1")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(1.2), cluster.name = "harmony_cluster_1.2")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(1.3), cluster.name = "harmony_cluster_1.3")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(1.4), cluster.name = "harmony_cluster_1.4")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(1.5), cluster.name = "harmony_cluster_1.5")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(1.6), cluster.name = "harmony_cluster_1.6")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(1.7), cluster.name = "harmony_cluster_1.7")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(1.8), cluster.name = "harmony_cluster_1.8")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(1.9), cluster.name = "harmony_cluster_1.9")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(2.0), cluster.name = "harmony_cluster_2.0")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(2.1), cluster.name = "harmony_cluster_2.1")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(2.2), cluster.name = "harmony_cluster_2.2")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(2.3), cluster.name = "harmony_cluster_2.3")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(2.4), cluster.name = "harmony_cluster_2.4")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(2.5), cluster.name = "harmony_cluster_2.5")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(2.6), cluster.name = "harmony_cluster_2.6")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(2.7), cluster.name = "harmony_cluster_2.7")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(2.8), cluster.name = "harmony_cluster_2.8")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(2.9), cluster.name = "harmony_cluster_2.9")
CD8_T_seuratclustering <- FindClusters(CD8_T_seuratclustering, resolution=c(3.0), cluster.name = "harmony_cluster_3.0")

#------------------------------------------------------------------------------
# Inspect First Round Clusters
#------------------------------------------------------------------------------

pdf("66_UMAP_Plots_Post_CD8_T_seuratclustering.pdf")

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_0.1)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_0.1 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_0.1, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.1",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_0.2)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_0.2 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_0.2, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_0.3)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_0.3 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_0.3, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_0.4)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_0.4 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_0.4, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_0.5)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_0.5 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_0.5, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_0.6)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_0.6 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_0.6, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_0.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_0.7)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_0.7 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_0.7, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_0.8)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_0.8 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_0.8, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.8",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_0.9)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_0.9 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_0.9, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_1.0)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_1.0 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_1.0, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_1.1)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_1.1 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_1.1, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_1.2)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_1.2 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_1.2, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_1.3)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_1.3 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_1.3, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_1.4)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_1.4 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_1.4, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_1.5)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_1.5 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_1.5, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_1.6)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_1.6 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_1.6, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_1.7)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_1.7 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_1.7, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_1.8)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_1.8 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_1.8, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.8",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_1.9)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_1.9 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_1.9, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_2.0)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_2.0 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_2.0, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_2.1)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_2.1 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_2.1, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_2.2)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_2.2 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_2.2, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_2.3)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_2.3 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_2.3, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_2.4)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_2.4 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_2.4, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_2.5)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_2.5 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_2.5, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_2.6)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_2.6 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_2.6, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_2.7)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_2.7 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_2.7, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_2.8)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_2.8 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_2.8, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.8",label.size = 3,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_2.9)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_2.9 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_2.9, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_3.0)))))
CD8_T_seuratclustering@meta.data$harmony_cluster_3.0 <- factor(x=CD8_T_seuratclustering@meta.data$harmony_cluster_3.0, levels=my_levels)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_3.0",label.size = 6,pt.size=0.5,raster=FALSE)

dev.off()

CD8_T_seuratclustering  <- RunAzimuth(CD8_T_seuratclustering, reference = "pbmcref")
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)


Idents(CD8_T_seuratclustering) <- "predicted.celltype.l3"
names <- c("CD4 TCM_2","CD4 TEM_1","MAIT","NK_3")

CD8_T_seuratclustering <- subset(CD8_T_seuratclustering, idents=names ,invert=TRUE)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)


#------------------------------------------------------------------------------

# Select Resolution

#------------------------------------------------------------------------------

Idents(CD8_T_seuratclustering) <- as.character(CD8_T_seuratclustering@meta.data$harmony_cluster_2.2)

DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_2.2",label=T,label.size = 3,raster=FALSE)

svg("66_UMAP_Plot_Post_CD8_T_seuratclustering_Pre_Recoding.svg")
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_2.2",label=T,label.size = 3)
dev.off()


CD8_T_seuratclustering@meta.data$final_clusters <- CD8_T_seuratclustering@meta.data$harmony_cluster_2.2

temp1 <- as.character(CD8_T_seuratclustering@meta.data$final_clusters)
temp1 <- ifelse(temp1=="2","1",temp1)
temp1 <- ifelse(temp1=="9","1",temp1)
temp1 <- ifelse(temp1=="13","1",temp1)
temp1 <- ifelse(temp1=="8","1",temp1)
temp1 <- ifelse(temp1=="3","1",temp1)
temp1 <- ifelse(temp1=="5","1",temp1)
temp1 <- ifelse(temp1=="6","1",temp1)
temp1 <- ifelse(temp1=="24","1",temp1)
temp1 <- ifelse(temp1=="11","7",temp1)
temp1 <- ifelse(temp1=="18","7",temp1)
temp1 <- ifelse(temp1=="20","7",temp1)
temp1 <- ifelse(temp1=="10","7",temp1)
temp1 <- ifelse(temp1=="19","7",temp1)
temp1 <- ifelse(temp1=="12","0",temp1)
temp1 <- ifelse(temp1=="15","0",temp1)
temp1 <- ifelse(temp1=="4","0",temp1)
temp1 <- ifelse(temp1=="17","0",temp1)


CD8_T_seuratclustering@meta.data$final_clusters <- factor(temp1)
temp0 <- rev(sort(table(CD8_T_seuratclustering@meta.data$final_clusters)))
temp1 <- as.character(CD8_T_seuratclustering@meta.data$final_clusters)
for (i in 1:length(temp0)) {
  temp1 <- ifelse(temp1==names(temp0[i]),paste(c("X",i-1),sep="",collapse=""),temp1)
  
}

temp1 <- str_replace_all(temp1,"X","")
CD8_T_seuratclustering@meta.data$final_clusters <- factor(temp1,levels=as.character(c(0:(length(temp0)-1))))

Idents(CD8_T_seuratclustering) <- as.character(CD8_T_seuratclustering@meta.data$final_clusters)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", group.by = "final_clusters",label=T,label.size = 3)



#------------------------------------------------------------------------------

# Perform Characterization

#------------------------------------------------------------------------------



###### rerun Azimuth ################

#temp0 <- sort(unique(CD8_T_seuratclustering@meta.data$final_clusters))
CD8_T_seuratclustering  <- RunAzimuth(CD8_T_seuratclustering, reference = "pbmcref")
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)





temp.cluster <- as.character(Idents(CD8_T_seuratclustering))
temp.sample <- CD8_T_seuratclustering@meta.data$orig.ident
temp.class.1 <- CD8_T_seuratclustering@meta.data$predicted.celltype.l1
temp.class.2 <- CD8_T_seuratclustering@meta.data$predicted.celltype.l2
temp.class.3 <- CD8_T_seuratclustering@meta.data$predicted.celltype.l3

final.preds.out <- cbind(colnames(CD8_T_seuratclustering),temp.sample,temp.cluster,temp.class.1,temp.class.2,temp.class.3)
final.preds.out <- as.data.frame(final.preds.out)



max.pred <- NULL
for (i in 1:length(temp0)) {
  print(i)
  svg(paste(c("74_Bseurat_Bar_Plot_Azimuth_Level3_Annotation_Summary_for_Cluster_",temp0[i],".svg"),collapse="",sep=""))
  par(mfrow=c(1,1),mar=c(10, 4, 5, 2))
  barplot(table(final.preds.out[final.preds.out$temp.cluster==temp0[i],dimnames(final.preds.out)[[2]]=="temp.class.3"])/sum(table(final.preds.out[final.preds.out$temp.cluster==temp0[i],dimnames(final.preds.out)[[2]]=="temp.class.3"])),ylab="Membership Proportion",las = 2,space=0,cex.names = 0.7,main="Azimuth Level 3 Annotation") / abline(h=0)
  dev.off()
  temptemp <- table(final.preds.out[final.preds.out$temp.cluster==temp0[i],dimnames(final.preds.out)[[2]]=="temp.class.3"])/sum(table(final.preds.out[final.preds.out$temp.cluster==temp0[i],dimnames(final.preds.out)[[2]]=="temp.class.3"]))
  temptemp <- names(rev(sort(temptemp))[1])
  max.pred <- c(max.pred,temptemp)
}

max.pred <- cbind(temp0,max.pred)


temp7 <- names(table(as.character(final.preds.out$temp.class.3)))
sumarize.cluster.types <- NULL
for (i in 1:length(temp0)) {
  print(i)
  temp1 <- final.preds.out[final.preds.out$temp.cluster==temp0[i],]
  temp2 <- table(temp1$temp.class.3)/sum(table(temp1$temp.class.3))
  if(length(temp2)<length(temp7)) {
    temp3 <- setdiff(as.character(temp7),as.character(names(temp2)))
    temp4 <- rep(0,length(temp3))
    names(temp4) <- temp3
    temp4 <- c(temp2,temp4)
    temp4 <- temp4[temp7]
  } else {
    temp4 <- temp2[temp7]
  }
  sumarize.cluster.types <- rbind(sumarize.cluster.types,as.numeric(temp4))
}

dimnames(sumarize.cluster.types)[[1]] <- temp0
dimnames(sumarize.cluster.types)[[2]] <- temp7
ppp <- t(as.matrix(sumarize.cluster.types))
ppp <- ifelse(ppp<0.01,0,ppp)
svg("74_Bseurat_Pheatmap_Plot_Azimuth_Level3_Annotation_Cross_Cluster_Summary.svg",width=20,height=20)
print(pheatmap::pheatmap(ppp,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="white"))
dev.off()

pheatmap::pheatmap(ppp,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="white")

svg("75_Bseurat_UMAP_Plot_Post_Pruning_Annotation_Level1_Pre_CD8_T_seuratclustering.svg")
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l1"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l1"),label=T,label.size = 3,repel=T,raster=FALSE) 


svg("76_UMAP_Plot_Post_Pruning_Annotation_Level2_CD8_T_seuratclustering.svg")
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l2"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l2"),label=T,label.size = 3,repel=T,raster=FALSE) 


svg("77_UMAP_Plot_Post_Pruning_Annotation_Level3_CD8_T_seuratclustering.svg")
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun1", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T,raster=FALSE) 


Idents(CD8_T_seuratclustering) <- "predicted.celltype.l3"
names <- c("CD4 TCM_2","CD4 TEM_1","MAIT")
CD8_T_seuratclustering <- subset(CD8_T_seuratclustering, idents=names ,invert=TRUE)
DimPlot(CD8_T_seuratclustering, reduction = "umap.rerun", group.by = "predicted.celltype.l3",label=T,label.size = 3)



#---------------------------
#final annotation level 1 

#------------------------------

my_levels <- c(0:8)

CD8_T_seuratclustering@meta.data$final_clusters <- factor(x=CD8_T_seuratclustering@meta.data$final_clusters, levels=my_levels)


#---------------------------
#final annontation level 3  

#------------------------------

temp1 <- as.character(CD8_T_seuratclustering@meta.data$predicted.celltype.l3)
temp2 <- as.character(CD8_T_seuratclustering@meta.data$final_clusters)
names(temp2) <- dimnames(CD8_T_seuratclustering@meta.data)[[1]]
temp3 <- NULL
for(i in levels(CD8_T_seuratclustering@meta.data$final_clusters)) {
  print(i)
  temp5 <- as.character(i)
  temp6 <- temp1[temp2==temp5]
  temp7 <- names(rev(sort(table(temp6))))[1]
  temp8 <- names(temp2)[temp2==temp5]
  temp9 <- rep(temp7,length(temp8))
  names(temp9) <- temp8
  temp3 <- c(temp3,temp9)
}
temp3 <- temp3[names(temp2)]
CD8_T_seuratclustering@meta.data$final.ann.3<- as.factor(temp3)

DimPlot(CD8_T_seuratclustering, label=TRUE,group.by="final.ann.3", reduction = "umap.rerun1")


##### Stacked Plots 
level.order <- as.character(table(CD8_T_seuratclustering@meta.data$final_clusters))
temp <- CD8_T_seuratclustering@meta.data
#### sample and cell type 
temp <- as.data.frame(temp[,c(50,13)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-")
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="_",sep="_")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("CellType_Cluster","Cluster","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$CellType_Cluster <- factor(as.character(temp$CellType_Cluster))
temp$CellType <- factor(as.character(temp$CellType))
temp$Cluster <- factor(as.numeric(as.character(temp$Cluster)))
temp$CellType_nCells <-  paste(temp$CellType, temp$nCells, sep = "_")



bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
  geom_bar(width = 1, stat = "identity",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))#+geom_text(size = 1.5, position = position_stack(vjust = 0.2))
bp
bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
  geom_bar(width = 1,stat = "identity",position="fill",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
bp

CD8_T_seuratclustering@meta.data$cluster_celltype <- CD8_T_seuratclustering@meta.data$final_clusters

CD8_T_seuratclustering@meta.data$cluster_and_celltype <- paste( CD8_T_seuratclustering@meta.data$final_clusters, CD8_T_seuratclustering@meta.data$final.ann.3, sep = " :: "
)




# temp1 <- as.character(CD8_T_seuratclustering@meta.data$cluster_celltype)
# temp1 <- ifelse(temp1=="0","0 :: CD8 TCM_3",temp1)
# temp1 <- ifelse(temp1=="1","1 :: CD8 TCM_1",temp1)
# temp1 <- ifelse(temp1=="2","2 :: CD8 TCM_3",temp1)
# temp1 <- ifelse(temp1=="3","3 :: CD8 TCM_3",temp1)
# temp1 <- ifelse(temp1=="4","4 :: CD8 TCM_3",temp1)
# temp1 <- ifelse(temp1=="5","5 :: CD8 TCM_3",temp1)
# temp1 <- ifelse(temp1=="6","6 :: CD8 TEM_1",temp1)
# temp1 <- ifelse(temp1=="7","7 :: Treg Memory",temp1)
# temp1 <- ifelse(temp1=="8","8 :: CD8 TCM_1",temp1)
# temp1 <- ifelse(temp1=="9","9 :: CD8 TCM_3",temp1)
# temp1 <- ifelse(temp1=="10","10 :: CD8 TCM_3",temp1)
# temp1 <- ifelse(temp1=="11","11 :: CD8 TCM_3",temp1)
# temp1 <- ifelse(temp1=="12","12 :: CD8 TCM_1",temp1)
# temp1 <- ifelse(temp1=="13","13 :: CD8 TCM_1",temp1)
# temp1 <- ifelse(temp1=="14","14 :: CD8 TCM_2",temp1)
# temp1 <- ifelse(temp1=="15","15 :: CD8 TCM_3",temp1)
# temp1 <- ifelse(temp1=="16","16 :: CD8 TCM_2",temp1)
# temp1 <- ifelse(temp1=="17","17 :: CD8 TCM_3",temp1)
# temp1 <- ifelse(temp1=="18","18 :: CD8 TCM_3",temp1)
# temp1 <- ifelse(temp1=="19","19 :: CD8 CTL",temp1)
# temp1 <- ifelse(temp1=="20","20 :: CD8 TCM_3",temp1)
# temp1 <- ifelse(temp1=="21","21 :: CD8 TCM_2",temp1)
# temp1 <- ifelse(temp1=="22","22 :: CD8 TEM_1",temp1)
# temp1 <- ifelse(temp1=="23","23 :: CD8 TCM_1",temp1)
# 
# 
# 
# 
# CD8_T_seuratclustering@meta.data$cluster_celltype <- temp1

DimPlot(CD8_T_seuratclustering, label=TRUE,group.by="cluster_and_celltype", reduction = "umap.rerun1")

CD8_T_seuratclustering@meta.data$cluster_celltype <- CD8_T_seuratclustering@meta.data$cluster_and_celltype

library(tidyr)

celltype_percentages_wide <- table(CD8_T_seuratclustering@meta.data$cluster_celltype, CD8_T_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()

CD8_T_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100

print(CD8_T_celltype_percentages_wide)


level.order <- as.character(levels(CD8_T_seuratclustering@meta.data$cluster_and_celltype))
temp <- CD8_T_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(1,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
#temp$Sample <- factor(as.character(temp$Sample),levels=c("YA30","YA38","YA4","YA8","YA10","YA12","YA16","YA18"))
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Sample') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Sample') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)




##### class##################

DimPlot(CD8_T_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1",split.by="class",raster=FALSE)



level.order <- as.character(levels(CD8_T_seuratclustering@meta.data$predicted.celltype.l3))
temp <- CD8_T_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(5,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Class') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Class') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)

###### CD8_T_seuratclustering Pheatmap################

#----------------------------------------------

###### CD8_T_seuratclustering Characterization 
#------------------------------------------

###################################
#PCA Plot Cor = F Magnitude Based
##################################


level.order <- as.character(levels(CD8_T_seuratclustering@meta.data$cluster_celltype))
temp <- CD8_T_seuratclustering@meta.data
#### sample and predicted
temp <- as.data.frame(temp[,c(1,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
temp$Proportion <- (temp$nCells / ave(temp$nCells, temp$Sample, FUN = sum)) * 100


mat_temp <- temp[,c(2,3,5)]
mat_temp$CellType<-gsub(" ", "_", mat_temp$CellType)
cell_types <- unique(mat_temp$CellType)
samples <- unique(mat_temp$Sample)
mat <- matrix(0, nrow = length(samples), ncol = length(cell_types), dimnames = list(samples, cell_types))



for(i in 1:nrow(mat_temp)) {
  sample <- mat_temp[i, "Sample"]
  cell_type <- mat_temp[i, "CellType"]
  proportion <- mat_temp[i, "Proportion"]
  mat[sample, cell_type] <- proportion
}




#rownames(mat)<-row_names

shapes.2.use <- c(rep(15,8),rep(19,19))
col.2.use <-c(rep("red",8),rep("green",19))



#pca.results_mag <- princomp(t(mat),cor=F)
pca.results_mag <- prcomp(t(mat), center = TRUE, scale. = FALSE)
#pca.loadings <- loadings(pca.results_mag)
pca.loadings <- pca.results_mag$rotation
totalvar <- (pca.results_mag$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)



###################################
#PCA Plot Cor = T Pattern Based
##################################

#PCA PC1 PC2 COR T


#pca.results <- princomp(t(mat),cor=T)
pca.results <- prcomp(t(mat), center = TRUE, scale. = TRUE)

#pca.loadings <- loadings(pca.results)
pca.loadings <- pca.results$rotation
totalvar <- (pca.results$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)




##-----------------------
#Pheatmap Percentage Cluster
##-----------------------
#colnames(mat) <- gsub("_"," ",colnames(mat))
print(pheatmap::pheatmap(t(mat),scale="none",fontsize_row=8,display_numbers=TRUE,number_color="black"))

##-----------------------
#Pheatmap Correlation Cluster
##-----------------------
correlation_mat<-cor(t(mat))
print(pheatmap::pheatmap(correlation_mat,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="black"))


##-----------------------
#Pheatmap ZScore Cluster
##-----------------------
pattern <- "_HV"
rowkeep <- grep(pattern,rownames(mat))
mat_hv <- mat[rowkeep,]
hv_means<-colMeans(mat_hv)
hv_sd <- colSds(mat_hv)




num_rows <- nrow(mat)
num_cols <- ncol(mat)

standardized_mat <- matrix(NA, nrow = nrow(mat), ncol = ncol(mat))

for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    entry <- mat[i, j]
    s <- match(colnames(mat)[j], colnames(mat_hv))
    print(s)
    standardized_entry <- (entry - hv_means[s]) / hv_sd[s]
    print(standardized_entry)
    standardized_mat[i, j] <- standardized_entry
    
  }
}

rownames(standardized_mat) <- rownames(mat)
colnames(standardized_mat) <- colnames(mat)

zscore_mat<-standardized_mat[, !apply(is.na(standardized_mat), 2, any)]
zscore_final <- zscore_mat
num_rows <- nrow(zscore_final)
num_cols <- ncol(zscore_final)
for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    if (zscore_final[i,j]>=2) {
      zscore_final[i,j]<-1
    }
    else if (zscore_final[i,j]<=-2) {
      zscore_final[i,j]<-(-1)
    }
    else {
      zscore_final[i,j]<-0
    }
  }
}

zscore_mat <-round(zscore_mat, digits=2)
number_colors <- ifelse(zscore_mat >= 2 | zscore_mat <= -2, "white", "black")

pheatmapobj <-pheatmap(t(zscore_final),scale="none",fontsize_row=8,display_numbers=t(zscore_mat),number_color=t(number_colors))
reordered_number_colors <- number_colors[pheatmapobj$tree_col$order, pheatmapobj$tree_row$order]
pheatmap::pheatmap(
  t(zscore_final), 
  scale = "none", 
  fontsize_row = 8, 
  display_numbers = t(zscore_mat), 
  number_color = t(reordered_number_colors), 
  cluster_rows = TRUE, 
  cluster_cols = TRUE
)


saveRDS(CD8_T_seuratclustering,file="CD8_T_seuratclustering.rds")

#------------------------------------------------------------------------------

#DC cells



#------------------------------------------------------------------------------
#------------------------------------------------------------------------------


#DC cells


#------------------------------------------------------------------------------
DC_seurat <- RunPCA(DC_seurat,npcs=100)

p <- ElbowPlot(DC_seurat,ndims=100) + geom_vline(xintercept=75,color="black",linetype=2)
p
DC_seurat <- RunUMAP(DC_seurat, dims = 1:75, reduction = "pca", reduction.name = "umap.rerun")
DimPlot(DC_seurat, reduction = "umap.rerun", split.by = "orig.ident", group.by = "orig.ident",ncol=3)


DC_seuratclustering <-DC_seurat
DC_seuratclustering[["RNA"]] <- JoinLayers(DC_seuratclustering[["RNA"]])
DC_seuratclustering <- RunAzimuth(DC_seuratclustering, reference = "pbmcref")


svg("66_UMAP_Plot_Post_Annotation_Level3_Pre_Clustering.svg")
DimPlot(DC_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

DimPlot(DC_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()




# Idents(DC_seuratclustering) <- "predicted.celltype.l3"
# names <- c("CD4 TCM_2","gdT_3","gdT_4","ILC","NK_3","NK_CD56bright")
# DC_seuratclustering <- subset(DC_seuratclustering, idents=names ,invert=TRUE)
# DimPlot(DC_seuratclustering, reduction = "umap.rerun", group.by = "predicted.celltype.l3",label=T,label.size = 3)

DC_seuratclustering <- RunPCA(DC_seuratclustering,npcs=100)

p <- ElbowPlot(DC_seuratclustering,ndims=100) + geom_vline(xintercept=75,color="black",linetype=2)
p
DC_seuratclustering <- RunUMAP(DC_seuratclustering, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun1")




#------------------------------------------------------------------------------
# Perform DC_seuratclustering
#------------------------------------------------------------------------------

DC_seuratclustering <- FindNeighbors(DC_seuratclustering, reduction = "pca", dims = 1:50)
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(0.1), cluster.name = "harmony_cluster_0.1")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(0.2), cluster.name = "harmony_cluster_0.2")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(0.3), cluster.name = "harmony_cluster_0.3")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(0.4), cluster.name = "harmony_cluster_0.4")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(0.5), cluster.name = "harmony_cluster_0.5")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(0.6), cluster.name = "harmony_cluster_0.6")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(0.7), cluster.name = "harmony_cluster_0.7")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(0.8), cluster.name = "harmony_cluster_0.8")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(0.9), cluster.name = "harmony_cluster_0.9")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(1.0), cluster.name = "harmony_cluster_1.0")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(1.1), cluster.name = "harmony_cluster_1.1")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(1.2), cluster.name = "harmony_cluster_1.2")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(1.3), cluster.name = "harmony_cluster_1.3")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(1.4), cluster.name = "harmony_cluster_1.4")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(1.5), cluster.name = "harmony_cluster_1.5")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(1.6), cluster.name = "harmony_cluster_1.6")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(1.7), cluster.name = "harmony_cluster_1.7")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(1.8), cluster.name = "harmony_cluster_1.8")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(1.9), cluster.name = "harmony_cluster_1.9")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(2.0), cluster.name = "harmony_cluster_2.0")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(2.1), cluster.name = "harmony_cluster_2.1")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(2.2), cluster.name = "harmony_cluster_2.2")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(2.3), cluster.name = "harmony_cluster_2.3")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(2.4), cluster.name = "harmony_cluster_2.4")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(2.5), cluster.name = "harmony_cluster_2.5")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(2.6), cluster.name = "harmony_cluster_2.6")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(2.7), cluster.name = "harmony_cluster_2.7")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(2.8), cluster.name = "harmony_cluster_2.8")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(2.9), cluster.name = "harmony_cluster_2.9")
DC_seuratclustering <- FindClusters(DC_seuratclustering, resolution=c(3.0), cluster.name = "harmony_cluster_3.0")

#------------------------------------------------------------------------------
# Inspect First Round Clusters
#------------------------------------------------------------------------------

pdf("66_UMAP_Plots_Post_DC_seuratclustering.pdf")

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_0.1)))))
DC_seuratclustering@meta.data$harmony_cluster_0.1 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_0.1, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.1",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_0.2)))))
DC_seuratclustering@meta.data$harmony_cluster_0.2 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_0.2, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_0.3)))))
DC_seuratclustering@meta.data$harmony_cluster_0.3 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_0.3, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_0.4)))))
DC_seuratclustering@meta.data$harmony_cluster_0.4 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_0.4, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_0.5)))))
DC_seuratclustering@meta.data$harmony_cluster_0.5 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_0.5, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_0.6)))))
DC_seuratclustering@meta.data$harmony_cluster_0.6 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_0.6, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_0.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_0.7)))))
DC_seuratclustering@meta.data$harmony_cluster_0.7 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_0.7, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_0.8)))))
DC_seuratclustering@meta.data$harmony_cluster_0.8 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_0.8, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.8",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_0.9)))))
DC_seuratclustering@meta.data$harmony_cluster_0.9 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_0.9, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_1.0)))))
DC_seuratclustering@meta.data$harmony_cluster_1.0 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_1.0, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_1.1)))))
DC_seuratclustering@meta.data$harmony_cluster_1.1 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_1.1, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_1.2)))))
DC_seuratclustering@meta.data$harmony_cluster_1.2 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_1.2, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_1.3)))))
DC_seuratclustering@meta.data$harmony_cluster_1.3 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_1.3, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_1.4)))))
DC_seuratclustering@meta.data$harmony_cluster_1.4 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_1.4, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_1.5)))))
DC_seuratclustering@meta.data$harmony_cluster_1.5 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_1.5, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_1.6)))))
DC_seuratclustering@meta.data$harmony_cluster_1.6 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_1.6, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_1.7)))))
DC_seuratclustering@meta.data$harmony_cluster_1.7 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_1.7, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_1.8)))))
DC_seuratclustering@meta.data$harmony_cluster_1.8 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_1.8, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.8",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_1.9)))))
DC_seuratclustering@meta.data$harmony_cluster_1.9 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_1.9, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_2.0)))))
DC_seuratclustering@meta.data$harmony_cluster_2.0 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_2.0, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_2.1)))))
DC_seuratclustering@meta.data$harmony_cluster_2.1 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_2.1, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_2.2)))))
DC_seuratclustering@meta.data$harmony_cluster_2.2 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_2.2, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_2.3)))))
DC_seuratclustering@meta.data$harmony_cluster_2.3 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_2.3, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_2.4)))))
DC_seuratclustering@meta.data$harmony_cluster_2.4 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_2.4, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_2.5)))))
DC_seuratclustering@meta.data$harmony_cluster_2.5 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_2.5, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_2.6)))))
DC_seuratclustering@meta.data$harmony_cluster_2.6 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_2.6, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_2.7)))))
DC_seuratclustering@meta.data$harmony_cluster_2.7 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_2.7, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_2.8)))))
DC_seuratclustering@meta.data$harmony_cluster_2.8 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_2.8, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.8",label.size = 3,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_2.9)))))
DC_seuratclustering@meta.data$harmony_cluster_2.9 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_2.9, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(DC_seuratclustering@meta.data$harmony_cluster_3.0)))))
DC_seuratclustering@meta.data$harmony_cluster_3.0 <- factor(x=DC_seuratclustering@meta.data$harmony_cluster_3.0, levels=my_levels)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_3.0",label.size = 6,pt.size=0.5,raster=FALSE)

dev.off()

DC_seuratclustering  <- RunAzimuth(DC_seuratclustering, reference = "pbmcref")
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)





#------------------------------------------------------------------------------

# Select Resolution

#------------------------------------------------------------------------------

Idents(DC_seuratclustering) <- as.character(DC_seuratclustering@meta.data$harmony_cluster_1.7)

DimPlot(DC_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_1.7",label=T,label.size = 3,raster=FALSE)

svg("66_UMAP_Plot_Post_DC_seuratclustering_Pre_Recoding.svg")
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_1.7",label=T,label.size = 3)
dev.off()



DimPlot(DC_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.7",label.size = 6,pt.size=0.5)

# if you need to split clusters

i <- 5
temp2 <- DC_seuratclustering[,(DC_seuratclustering@meta.data$harmony_cluster_1.7==i)]
temp3 <- DimPlot(temp2, label=FALSE,group.by="harmony_cluster_1.7",reduction = "umap.rerun1")
temp3
temp4 <- temp3$data[,1]
temp5 <- temp3$data[,2]
X <- as.matrix(cbind(temp4,temp5))
dimnames(X)[[1]] <- colnames(temp2)
dimnames(X)[[2]] <- c("UMAP_1","UMAP_2")
# get UMAP coordinates directly
umap_coords <- Embeddings(DC_seuratclustering, "umap.rerun1")

# subset cells in the region you care about (top-left cluster)
cells_to_relabel <- rownames(umap_coords)[
  umap_coords[,1] < -3.5 & umap_coords[,2] > 4
]

# copy clusters
DC_seuratclustering@meta.data$final_clusters <- 
  DC_seuratclustering@meta.data$harmony_cluster_1.7

# reassign
DC_seuratclustering@meta.data$final_clusters[
  rownames(DC_seuratclustering@meta.data) %in% cells_to_relabel
] <- 12

# factor levels AFTER reassignment
my_levels <- as.character(0:12)
DC_seuratclustering@meta.data$final_clusters <- factor(
  DC_seuratclustering@meta.data$final_clusters,
  levels = my_levels
)

# set identities
Idents(DC_seuratclustering) <- DC_seuratclustering@meta.data$final_clusters

# plot
DimPlot(DC_seuratclustering, reduction="umap.rerun1", group.by="final_clusters", label=TRUE, label.size=3)




#DC_seuratclustering@meta.data$final_clusters <- DC_seuratclustering@meta.data$harmony_cluster_1.7
temp1 <- as.character(DC_seuratclustering@meta.data$final_clusters)
temp1 <- ifelse(temp1=="1","0",temp1)
temp1 <- ifelse(temp1=="2","0",temp1)
temp1 <- ifelse(temp1=="8","0",temp1)
temp1 <- ifelse(temp1=="12","10",temp1)
temp1 <- ifelse(temp1=="4","3",temp1)

DC_seuratclustering@meta.data$final_clusters <- factor(temp1)
temp0 <- rev(sort(table(DC_seuratclustering@meta.data$final_clusters)))
temp1 <- as.character(DC_seuratclustering@meta.data$final_clusters)
for (i in 1:length(temp0)) {
  temp1 <- ifelse(temp1==names(temp0[i]),paste(c("X",i-1),sep="",collapse=""),temp1)
  
}

temp1 <- str_replace_all(temp1,"X","")
DC_seuratclustering@meta.data$final_clusters <- factor(temp1,levels=as.character(c(0:(length(temp0)-1))))

Idents(DC_seuratclustering) <- as.character(DC_seuratclustering@meta.data$final_clusters)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", group.by = "final_clusters",label=T,label.size = 3)


#------------------------------------------------------------------------------

# Perform Characterization

#------------------------------------------------------------------------------



###### rerun Azimuth ################

temp0 <- sort(unique(DC_seuratclustering@meta.data$final_clusters))
DC_seuratclustering  <- RunAzimuth(DC_seuratclustering, reference = "pbmcref")
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(DC_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)


#---------------------------
#final annotation level 1 

#------------------------------

my_levels <- c(0:7)

DC_seuratclustering@meta.data$final_clusters <- factor(x=DC_seuratclustering@meta.data$final_clusters, levels=my_levels)


#---------------------------
#final annontation level 3  

#------------------------------

temp1 <- as.character(DC_seuratclustering@meta.data$predicted.celltype.l3)
temp2 <- as.character(DC_seuratclustering@meta.data$final_clusters)
names(temp2) <- dimnames(DC_seuratclustering@meta.data)[[1]]
temp3 <- NULL
for(i in levels(DC_seuratclustering@meta.data$final_clusters)) {
  print(i)
  temp5 <- as.character(i)
  temp6 <- temp1[temp2==temp5]
  temp7 <- names(rev(sort(table(temp6))))[1]
  temp8 <- names(temp2)[temp2==temp5]
  temp9 <- rep(temp7,length(temp8))
  names(temp9) <- temp8
  temp3 <- c(temp3,temp9)
}
temp3 <- temp3[names(temp2)]
DC_seuratclustering@meta.data$final.ann.3<- as.factor(temp3)

DimPlot(DC_seuratclustering, label=TRUE,group.by="final.ann.3", reduction = "umap.rerun1")


##### Stacked Plots 
# level.order <- as.character(table(DC_seuratclustering@meta.data$final_clusters))
# temp <- DC_seuratclustering@meta.data
# #### sample and cell type 
# temp <- as.data.frame(temp[,c(46,13)])
# temptemp <- apply(temp,1,paste,collapse="-",sep="-")
# temptemptemp <- table(temptemp)
# temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
# temptemp <- str_split(as.character(temp[,1]),"-")
# temptemp <- as.data.frame(temptemp)
# temptemp <- t(temptemp)
# temp <- cbind(temp,temptemp)
# temptemp <- temp[,c(3:4)]
# temptemp <- apply(temptemp,1,paste,collapse="_",sep="_")
# temp <- cbind(temp,temptemp)
# rownames(temp) <- temp[,1]
# temp[,1] <- temp[,5]
# temp <- temp[,-c(5)]
# temp <- temp[,c(1,3,4,2)]
# dimnames(temp)[[2]] <- c("CellType_Cluster","Cluster","CellType","nCells")
# temp <- as.data.frame(temp)
# temp$nCells <- as.numeric(as.character(temp$nCells))
# temp$CellType_Cluster <- factor(as.character(temp$CellType_Cluster))
# temp$CellType <- factor(as.character(temp$CellType))
# temp$Cluster <- factor(as.numeric(as.character(temp$Cluster)))
# temp$CellType_nCells <-  paste(temp$CellType, temp$nCells, sep = "_")
# 
# 
# 
# bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
#   geom_bar(width = 1, stat = "identity",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))#+geom_text(size = 1.5, position = position_stack(vjust = 0.2))
# bp
# bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
#   geom_bar(width = 1,stat = "identity",position="fill",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
# bp

DC_seuratclustering@meta.data$cluster_celltype <- paste( DC_seuratclustering@meta.data$final_clusters, DC_seuratclustering@meta.data$final.ann.3, sep = " :: "
)


DimPlot(DC_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1")



library(tidyr)
celltype_percentages_wide <- table(DC_seuratclustering@meta.data$cluster_celltype, DC_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()
DC_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100
print(DC_celltype_percentages_wide)


level.order <- as.character(levels(DC_seuratclustering@meta.data$cluster_celltype))
temp <- DC_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(1,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
#temp$Sample <- factor(as.character(temp$Sample),levels=c("YA30","YA38","YA4","YA8","YA10","YA12","YA16","YA18"))
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Sample') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Sample') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)




##### class##################

DimPlot(DC_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1",split.by="class",raster=FALSE)



level.order <- as.character(levels(DC_seuratclustering@meta.data$predicted.celltype.l3))
temp <- DC_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(5,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
#temp$Sample <- factor(as.character(temp$Sample),levels=c("YA30","YA32","YA36","YA38","YA44","YAU2","YA14","YA22","YA24","YA42","YA46","YA52","YA54","YA56","e27","e37","e41","e43","e47","e67","e75","e85","YA4","YA8","YA10","YA12","YA16","YA18"))
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Class') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Class') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=0.5,size=5) +scale_y_continuous(labels = scales::percent))

###### DC_seuratclustering Pheatmap################

#----------------------------------------------

###### DC_seuratclustering Characterization 
#------------------------------------------

###################################
#PCA Plot Cor = F Magnitude Based
##################################


level.order <- as.character(levels(DC_seuratclustering@meta.data$cluster_celltype))
temp <- DC_seuratclustering@meta.data
#### sample and predicted
temp <- as.data.frame(temp[,c(1,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
temp$Proportion <- (temp$nCells / ave(temp$nCells, temp$Sample, FUN = sum)) * 100


mat_temp <- temp[,c(2,3,5)]
mat_temp$CellType<-gsub(" ", "_", mat_temp$CellType)
cell_types <- unique(mat_temp$CellType)
samples <- unique(mat_temp$Sample)
mat <- matrix(0, nrow = length(samples), ncol = length(cell_types), dimnames = list(samples, cell_types))



for(i in 1:nrow(mat_temp)) {
  sample <- mat_temp[i, "Sample"]
  cell_type <- mat_temp[i, "CellType"]
  proportion <- mat_temp[i, "Proportion"]
  mat[sample, cell_type] <- proportion
}

#rownames(mat)<-row_names

shapes.2.use <- c(rep(15,4),rep(19,19))
col.2.use <-c(rep("red",4),rep("green",19))



#pca.results_mag <- princomp(t(mat),cor=F)
pca.results_mag <- prcomp(t(mat), center = TRUE, scale. = FALSE)
#pca.loadings <- loadings(pca.results_mag)
pca.loadings <- pca.results_mag$rotation
totalvar <- (pca.results_mag$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)



###################################
#PCA Plot Cor = T Pattern Based
##################################

#PCA PC1 PC2 COR T


#pca.results <- princomp(t(mat),cor=T)
pca.results <- prcomp(t(mat), center = TRUE, scale. = TRUE)
#pca.loadings <- loadings(pca.results)
pca.loadings <- pca.results$rotation
totalvar <- (pca.results$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)



# Remove HV outliers
pattern <- "_HV"
rowkeep <- grep(pattern,rownames(mat))
mat_hv <- mat[rowkeep,]


pca.results_outliers <- princomp(t(mat_hv),cor=F)
temp3 <- loadings(pca.results_outliers)

temp4 <- temp3[,1]
temp5 <- temp3[,2]
temp6 <- mean(temp4,trim=0.20)
temp7 <- mean(temp5,trim=0.20)
temp44 <- abs((temp4-temp6)/sd(temp4))
temp55 <- abs((temp5-temp7)/sd(temp5))
X <- as.matrix(cbind(temp44,temp55))
colnames(X) <- c("PCA1","PCA2")
p1 <- ggplot(data = as.data.frame(X), aes(x = PCA1, y = PCA2)) +geom_point()
use.x <- 3
use.y <- 3

p1 <- p1 + geom_vline(xintercept=use.x,linetype='dashed')
p1 <- p1 + geom_hline(yintercept=use.y,linetype='dashed')
temp10 <- X
temp10[,1] <- temp10[,1]>use.x
temp10[,2] <- temp10[,2]>use.y
temp11 <- dimnames(temp10)[[1]][apply(temp10,1,sum)>0]
to.drop <- paste("Drop Samples:",temp11,sep = " ") 
print(to.drop)

#drop HV from matrix if identified as outlier
#mat_dropped <- -mat[rownames(mat)!="CSF_HV_Rep1_YA30",]


##-----------------------
#Pheatmap Percentage Cluster
##-----------------------
colnames(mat) <- gsub("_"," ",colnames(mat))
print(pheatmap::pheatmap(t(mat),scale="none",fontsize_row=8,display_numbers=TRUE,number_color="Black"))

##-----------------------
#Pheatmap Correlation Cluster
##-----------------------
correlation_mat<-cor(t(mat))
print(pheatmap::pheatmap(correlation_mat,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="black"))


##-----------------------
#Pheatmap ZScore Cluster
##-----------------------
pattern <- "_HV"
rowkeep <- grep(pattern,rownames(mat))
mat_hv <- mat[rowkeep,]
hv_means<-colMeans(mat_hv)
hv_sd <- colSds(mat_hv)




num_rows <- nrow(mat)
num_cols <- ncol(mat)

standardized_mat <- matrix(NA, nrow = nrow(mat), ncol = ncol(mat))

for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    entry <- mat[i, j]
    s <- match(colnames(mat)[j], colnames(mat_hv))
    print(s)
    standardized_entry <- (entry - hv_means[s]) / hv_sd[s]
    print(standardized_entry)
    standardized_mat[i, j] <- standardized_entry
    
  }
}

rownames(standardized_mat) <- rownames(mat)
colnames(standardized_mat) <- colnames(mat)

zscore_mat<-standardized_mat[, !apply(is.na(standardized_mat), 2, any)]
zscore_final <- zscore_mat
num_rows <- nrow(zscore_final)
num_cols <- ncol(zscore_final)
for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    if (zscore_final[i,j]>=2) {
      zscore_final[i,j]<-1
    }
    else if (zscore_final[i,j]<=-2) {
      zscore_final[i,j]<-(-1)
    }
    else {
      zscore_final[i,j]<-0
    }
  }
}

zscore_mat <-round(zscore_mat, digits=2)
number_colors <- ifelse(zscore_mat >= 2 | zscore_mat <= -2, "white", "black")

pheatmapobj <-pheatmap(t(zscore_final),scale="none",fontsize_row=8,display_numbers=t(zscore_mat),number_color=t(number_colors))
reordered_number_colors <- number_colors[pheatmapobj$tree_col$order, pheatmapobj$tree_row$order]
pheatmap::pheatmap(
  t(zscore_final), 
  scale = "none", 
  fontsize_row = 8, 
  display_numbers = t(zscore_mat), 
  number_color = t(reordered_number_colors), 
  cluster_rows = TRUE, 
  #cluster_cols = TRUE,color = c("#3278B8","#FEFFB8","#E80D14"),
  #breaks = c(-2,-0.9,0.9,2)  
)


saveRDS(DC_seuratclustering,file="DC_seuratclustering.rds")
#------------------------------------------------------------------------------

#Mono cells


#------------------------------------------------------------------------------
#------------------------------------------------------------------------------

#Mono cells



#------------------------------------------------------------------------------
#------------------------------------------------------------------------------


#Mono cells


#------------------------------------------------------------------------------
Mono_seurat <- RunPCA(Mono_seurat,npcs=100)

p <- ElbowPlot(Mono_seurat,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
Mono_seurat <- RunUMAP(Mono_seurat, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun")
DimPlot(Mono_seurat, reduction = "umap.rerun", split.by = "orig.ident", group.by = "orig.ident",ncol=3)


Mono_seuratclustering <-Mono_seurat
Mono_seuratclustering[["RNA"]] <- JoinLayers(Mono_seuratclustering[["RNA"]])
Mono_seuratclustering <- RunAzimuth(Mono_seuratclustering, reference = "pbmcref")


svg("66_UMAP_Plot_Post_Annotation_Level3_Pre_Clustering.svg")
DimPlot(Mono_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

DimPlot(Mono_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()




Idents(Mono_seuratclustering) <- "predicted.celltype.l3"
names <- c("B intermediate lambda","cDC2_1","cDC2_2")
Mono_seuratclustering <- subset(Mono_seuratclustering, idents=names ,invert=TRUE)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun", group.by = "predicted.celltype.l3",label=T,label.size = 3)

Mono_seuratclustering <- RunPCA(Mono_seuratclustering,npcs=100)

p <- ElbowPlot(Mono_seuratclustering,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
Mono_seuratclustering <- RunUMAP(Mono_seuratclustering, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun1")




#------------------------------------------------------------------------------
# Perform Mono_seuratclustering
#------------------------------------------------------------------------------

Mono_seuratclustering <- FindNeighbors(Mono_seuratclustering, reduction = "pca", dims = 1:50)
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(0.1), cluster.name = "harmony_cluster_0.1")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(0.2), cluster.name = "harmony_cluster_0.2")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(0.3), cluster.name = "harmony_cluster_0.3")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(0.4), cluster.name = "harmony_cluster_0.4")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(0.5), cluster.name = "harmony_cluster_0.5")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(0.6), cluster.name = "harmony_cluster_0.6")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(0.7), cluster.name = "harmony_cluster_0.7")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(0.8), cluster.name = "harmony_cluster_0.8")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(0.9), cluster.name = "harmony_cluster_0.9")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(1.0), cluster.name = "harmony_cluster_1.0")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(1.1), cluster.name = "harmony_cluster_1.1")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(1.2), cluster.name = "harmony_cluster_1.2")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(1.3), cluster.name = "harmony_cluster_1.3")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(1.4), cluster.name = "harmony_cluster_1.4")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(1.5), cluster.name = "harmony_cluster_1.5")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(1.6), cluster.name = "harmony_cluster_1.6")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(1.7), cluster.name = "harmony_cluster_1.7")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(1.8), cluster.name = "harmony_cluster_1.8")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(1.9), cluster.name = "harmony_cluster_1.9")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(2.0), cluster.name = "harmony_cluster_2.0")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(2.1), cluster.name = "harmony_cluster_2.1")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(2.2), cluster.name = "harmony_cluster_2.2")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(2.3), cluster.name = "harmony_cluster_2.3")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(2.4), cluster.name = "harmony_cluster_2.4")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(2.5), cluster.name = "harmony_cluster_2.5")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(2.6), cluster.name = "harmony_cluster_2.6")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(2.7), cluster.name = "harmony_cluster_2.7")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(2.8), cluster.name = "harmony_cluster_2.8")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(2.9), cluster.name = "harmony_cluster_2.9")
Mono_seuratclustering <- FindClusters(Mono_seuratclustering, resolution=c(3.0), cluster.name = "harmony_cluster_3.0")

#------------------------------------------------------------------------------
# Inspect First Round Clusters
#------------------------------------------------------------------------------

pdf("66_UMAP_Plots_Post_Mono_seuratclustering.pdf")

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_0.1)))))
Mono_seuratclustering@meta.data$harmony_cluster_0.1 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_0.1, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.1",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_0.2)))))
Mono_seuratclustering@meta.data$harmony_cluster_0.2 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_0.2, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_0.3)))))
Mono_seuratclustering@meta.data$harmony_cluster_0.3 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_0.3, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_0.4)))))
Mono_seuratclustering@meta.data$harmony_cluster_0.4 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_0.4, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_0.5)))))
Mono_seuratclustering@meta.data$harmony_cluster_0.5 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_0.5, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_0.6)))))
Mono_seuratclustering@meta.data$harmony_cluster_0.6 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_0.6, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_0.7)))))
Mono_seuratclustering@meta.data$harmony_cluster_0.7 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_0.7, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_0.8)))))
Mono_seuratclustering@meta.data$harmony_cluster_0.8 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_0.8, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.8",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_0.9)))))
Mono_seuratclustering@meta.data$harmony_cluster_0.9 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_0.9, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_1.0)))))
Mono_seuratclustering@meta.data$harmony_cluster_1.0 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_1.0, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_1.1)))))
Mono_seuratclustering@meta.data$harmony_cluster_1.1 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_1.1, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_1.2)))))
Mono_seuratclustering@meta.data$harmony_cluster_1.2 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_1.2, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_1.3)))))
Mono_seuratclustering@meta.data$harmony_cluster_1.3 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_1.3, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_1.4)))))
Mono_seuratclustering@meta.data$harmony_cluster_1.4 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_1.4, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_1.5)))))
Mono_seuratclustering@meta.data$harmony_cluster_1.5 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_1.5, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_1.6)))))
Mono_seuratclustering@meta.data$harmony_cluster_1.6 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_1.6, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_1.7)))))
Mono_seuratclustering@meta.data$harmony_cluster_1.7 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_1.7, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_1.8)))))
Mono_seuratclustering@meta.data$harmony_cluster_1.8 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_1.8, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.8",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_1.9)))))
Mono_seuratclustering@meta.data$harmony_cluster_1.9 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_1.9, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_2.0)))))
Mono_seuratclustering@meta.data$harmony_cluster_2.0 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_2.0, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_2.1)))))
Mono_seuratclustering@meta.data$harmony_cluster_2.1 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_2.1, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_2.2)))))
Mono_seuratclustering@meta.data$harmony_cluster_2.2 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_2.2, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_2.3)))))
Mono_seuratclustering@meta.data$harmony_cluster_2.3 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_2.3, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_2.4)))))
Mono_seuratclustering@meta.data$harmony_cluster_2.4 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_2.4, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_2.5)))))
Mono_seuratclustering@meta.data$harmony_cluster_2.5 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_2.5, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_2.6)))))
Mono_seuratclustering@meta.data$harmony_cluster_2.6 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_2.6, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_2.7)))))
Mono_seuratclustering@meta.data$harmony_cluster_2.7 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_2.7, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_2.8)))))
Mono_seuratclustering@meta.data$harmony_cluster_2.8 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_2.8, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.8",label.size = 3,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_2.9)))))
Mono_seuratclustering@meta.data$harmony_cluster_2.9 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_2.9, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(Mono_seuratclustering@meta.data$harmony_cluster_3.0)))))
Mono_seuratclustering@meta.data$harmony_cluster_3.0 <- factor(x=Mono_seuratclustering@meta.data$harmony_cluster_3.0, levels=my_levels)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_3.0",label.size = 6,pt.size=0.5,raster=FALSE)

dev.off()

Mono_seuratclustering  <- RunAzimuth(Mono_seuratclustering, reference = "pbmcref")
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)





#------------------------------------------------------------------------------

# Select Resolution

#------------------------------------------------------------------------------

Idents(Mono_seuratclustering) <- as.character(Mono_seuratclustering@meta.data$harmony_cluster_0.2)

DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_0.2",label=T,label.size = 3,raster=FALSE)

svg("66_UMAP_Plot_Post_Mono_seuratclustering_Pre_Recoding.svg")
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_0.2",label=T,label.size = 3)
dev.off()


Mono_seuratclustering@meta.data$final_clusters <- Mono_seuratclustering@meta.data$harmony_cluster_0.2

#if you need to split clusters
# umap_coords <- Embeddings(Mono_seuratclustering, "umap.rerun1")
# 
# # Add UMAP coordinates to metadata for convenience
# Mono_seuratclustering@meta.data$UMAP_1 <- umap_coords[, 1]
# Mono_seuratclustering@meta.data$UMAP_2 <- umap_coords[, 2]
# 
# # Specify thresholds for splitting
# threshold_x <- -2.5  # UMAP_1 threshold
# 
# Idents(Mono_seuratclustering) <- Mono_seuratclustering@meta.data$final_clusters
# cluster_1_cells <- WhichCells(Mono_seuratclustering, ident = "1")
# 
# 
# Mono_seuratclustering@meta.data$final_clusters <- factor(
#   Mono_seuratclustering@meta.data$final_clusters,
#   levels = 0:2
# )
# Mono_seuratclustering@meta.data$final_clusters <- as.character(Mono_seuratclustering@meta.data$final_clusters)
# for (f in cluster_1_cells) {
#   # Get the row index for the cell in meta.data
#   cell_index <- which(rownames(Mono_seuratclustering@meta.data) == f)
#   
#   # Get the UMAP_2 coordinate for the current cell 'f'
#   umap_value <- umap_coords[f, 1]  # Get the 2nd dimension of UMAP
#   
#   
#   
#   # Update final_clusters based on the UMAP_2 value
#   Mono_seuratclustering@meta.data$final_clusters[cell_index] <- ifelse(
#     umap_value >= threshold_x,
#     "0",  # Assign cluster
#     "1"   # Assign cluster
#   )
# }




# Visualize the split groups on the UMAP plot
DimPlot(Mono_seuratclustering, group.by = "final_clusters",reduction = "umap.rerun1",label=TRUE)


# temp1 <- as.character(Mono_seuratclustering@meta.data$final_clusters)
# temp1 <- ifelse(temp1=="6","0",temp1)
# temp1 <- ifelse(temp1=="4","0",temp1)



# Mono_seuratclustering@meta.data$final_clusters <- factor(temp1)
# temp0 <- rev(sort(table(Mono_seuratclustering@meta.data$final_clusters)))
# temp1 <- as.character(Mono_seuratclustering@meta.data$final_clusters)
# for (i in 1:length(temp0)) {
#   temp1 <- ifelse(temp1==names(temp0[i]),paste(c("X",i-1),sep="",collapse=""),temp1)
#   
# }
# 
# temp1 <- str_replace_all(temp1,"X","")
# Mono_seuratclustering@meta.data$final_clusters <- factor(temp1,levels=as.character(c(0:(length(temp0)-1))))
# 
# Idents(Mono_seuratclustering) <- as.character(Mono_seuratclustering@meta.data$final_clusters)
# DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", group.by = "final_clusters",label=T,label.size = 3)
# 
# 
# 
# 



#------------------------------------------------------------------------------

# Perform Characterization

#------------------------------------------------------------------------------



###### rerun Azimuth ################

temp0 <- sort(unique(Mono_seuratclustering@meta.data$final_clusters))

DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(Mono_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)




#---------------------------
#final annotation level 1 

#------------------------------

my_levels <- c(0:2)

Mono_seuratclustering@meta.data$final_clusters <- factor(x=Mono_seuratclustering@meta.data$final_clusters, levels=my_levels)


#---------------------------
#final annontation level 3  

#------------------------------

temp1 <- as.character(Mono_seuratclustering@meta.data$predicted.celltype.l3)
temp2 <- as.character(Mono_seuratclustering@meta.data$final_clusters)
names(temp2) <- dimnames(Mono_seuratclustering@meta.data)[[1]]
temp3 <- NULL
for(i in levels(Mono_seuratclustering@meta.data$final_clusters)) {
  print(i)
  temp5 <- as.character(i)
  temp6 <- temp1[temp2==temp5]
  temp7 <- names(rev(sort(table(temp6))))[1]
  temp8 <- names(temp2)[temp2==temp5]
  temp9 <- rep(temp7,length(temp8))
  names(temp9) <- temp8
  temp3 <- c(temp3,temp9)
}
temp3 <- temp3[names(temp2)]
Mono_seuratclustering@meta.data$final.ann.3<- as.factor(temp3)

DimPlot(Mono_seuratclustering, label=TRUE,group.by="final.ann.3", reduction = "umap.rerun1")


##### Stacked Plots 
# level.order <- as.character(table(Mono_seuratclustering@meta.data$final_clusters))
# temp <- Mono_seuratclustering@meta.data
# #### sample and cell type 
# temp <- as.data.frame(temp[,c(46,13)])
# temptemp <- apply(temp,1,paste,collapse="-",sep="-")
# temptemptemp <- table(temptemp)
# temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
# temptemp <- str_split(as.character(temp[,1]),"-")
# temptemp <- as.data.frame(temptemp)
# temptemp <- t(temptemp)
# temp <- cbind(temp,temptemp)
# temptemp <- temp[,c(3:4)]
# temptemp <- apply(temptemp,1,paste,collapse="_",sep="_")
# temp <- cbind(temp,temptemp)
# rownames(temp) <- temp[,1]
# temp[,1] <- temp[,5]
# temp <- temp[,-c(5)]
# temp <- temp[,c(1,3,4,2)]
# dimnames(temp)[[2]] <- c("CellType_Cluster","Cluster","CellType","nCells")
# temp <- as.data.frame(temp)
# temp$nCells <- as.numeric(as.character(temp$nCells))
# temp$CellType_Cluster <- factor(as.character(temp$CellType_Cluster))
# temp$CellType <- factor(as.character(temp$CellType))
# temp$Cluster <- factor(as.numeric(as.character(temp$Cluster)))
# temp$CellType_nCells <-  paste(temp$CellType, temp$nCells, sep = "_")
# 
# 
# 
# bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
#   geom_bar(width = 1, stat = "identity",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))#+geom_text(size = 1.5, position = position_stack(vjust = 0.2))
# bp
# bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
#   geom_bar(width = 1,stat = "identity",position="fill",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
# bp
# 


Mono_seuratclustering@meta.data$cluster_celltype <- paste( Mono_seuratclustering@meta.data$final_clusters, Mono_seuratclustering@meta.data$final.ann.3, sep = " :: "
 )
DimPlot(Mono_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1")



library(tidyr)

celltype_percentages_wide <- table(Mono_seuratclustering@meta.data$cluster_celltype, Mono_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()

Mono_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100

print(Mono_celltype_percentages_wide)




level.order <- as.character(levels(Mono_seuratclustering@meta.data$cluster_celltype))
temp <- Mono_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(1,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Sample') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Sample') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)




##### class##################

DimPlot(Mono_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1",split.by="class",raster=FALSE)

level.order <- as.character(levels(Mono_seuratclustering@meta.data$predicted.celltype.l3))
temp <- Mono_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(5,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Class') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Class') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)

###### Mono_seuratclustering Pheatmap################

#----------------------------------------------

###### Mono_seuratclustering Characterization 
#------------------------------------------

###################################
#PCA Plot Cor = F Magnitude Based
##################################


level.order <- as.character(levels(Mono_seuratclustering@meta.data$cluster_celltype))
temp <- Mono_seuratclustering@meta.data
#### sample and predicted
temp <- as.data.frame(temp[,c(1,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
temp$Proportion <- (temp$nCells / ave(temp$nCells, temp$Sample, FUN = sum)) * 100


mat_temp <- temp[,c(2,3,5)]
mat_temp$CellType<-gsub(" ", "_", mat_temp$CellType)
cell_types <- unique(mat_temp$CellType)
samples <- unique(mat_temp$Sample)
mat <- matrix(0, nrow = length(samples), ncol = length(cell_types), dimnames = list(samples, cell_types))



for(i in 1:nrow(mat_temp)) {
  sample <- mat_temp[i, "Sample"]
  cell_type <- mat_temp[i, "CellType"]
  proportion <- mat_temp[i, "Proportion"]
  mat[sample, cell_type] <- proportion
}



#pca.results_mag <- princomp(t(mat),cor=F)
pca.results_mag <- prcomp(t(mat), center = TRUE, scale. = FALSE)
#pca.loadings <- loadings(pca.results_mag)
pca.loadings <- pca.results_mag$rotation
totalvar <- (pca.results_mag$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)



###################################
#PCA Plot Cor = T Pattern Based
##################################

#PCA PC1 PC2 COR T


#pca.results <- princomp(t(mat),cor=T)
pca.results <- prcomp(t(mat), center = TRUE, scale. = TRUE)

#pca.loadings <- loadings(pca.results)
pca.loadings <- pca.results$rotation
totalvar <- (pca.results$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)



# Remove HV outliers
# pattern <- "PBMC_HV_Rep"
# rowkeep <- grep(pattern,rownames(mat))
# mat_hv <- mat[rowkeep,]
# 
# 
# pca.results_outliers <- princomp(t(mat_hv),cor=F)
# temp3 <- loadings(pca.results_outliers)
# 
# temp4 <- temp3[,1]
# temp5 <- temp3[,2]
# temp6 <- mean(temp4,trim=0.20)
# temp7 <- mean(temp5,trim=0.20)
# temp44 <- abs((temp4-temp6)/sd(temp4))
# temp55 <- abs((temp5-temp7)/sd(temp5))
# X <- as.matrix(cbind(temp44,temp55))
# colnames(X) <- c("PCA1","PCA2")
# p1 <- ggplot(data = as.data.frame(X), aes(x = PCA1, y = PCA2)) +geom_point()
# use.x <- 3
# use.y <- 3
# 
# p1 <- p1 + geom_vline(xintercept=use.x,linetype='dashed')
# p1 <- p1 + geom_hline(yintercept=use.y,linetype='dashed')
# temp10 <- X
# temp10[,1] <- temp10[,1]>use.x
# temp10[,2] <- temp10[,2]>use.y
# temp11 <- dimnames(temp10)[[1]][apply(temp10,1,sum)>0]
# to.drop <- paste("Drop Samples:",temp11,sep = " ") 
# print(to.drop)

#drop HV from matrix if identified as outlier
#mat_dropped <- -mat[rownames(mat)!="CSF_HV_Rep1_YA30",]


##-----------------------
#Pheatmap Percentage Cluster
##-----------------------
#colnames(mat) <- gsub("_"," ",colnames(mat))
print(pheatmap::pheatmap(t(mat),scale="none",fontsize_row=8,display_numbers=TRUE,number_color="Black"))
##-----------------------
#Pheatmap Correlation Cluster
##-----------------------
correlation_mat<-cor(t(mat))
print(pheatmap::pheatmap(correlation_mat,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="black"))


##-----------------------
#Pheatmap ZScore Cluster
##-----------------------
pattern <- "_HV"
rowkeep <- grep(pattern,rownames(mat))
mat_hv <- mat[rowkeep,]
hv_means<-colMeans(mat_hv)
hv_sd <- colSds(mat_hv)




num_rows <- nrow(mat)
num_cols <- ncol(mat)

standardized_mat <- matrix(NA, nrow = nrow(mat), ncol = ncol(mat))

for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    entry <- mat[i, j]
    s <- match(colnames(mat)[j], colnames(mat_hv))
    print(s)
    standardized_entry <- (entry - hv_means[s]) / hv_sd[s]
    print(standardized_entry)
    standardized_mat[i, j] <- standardized_entry
    
  }
}

rownames(standardized_mat) <- rownames(mat)
colnames(standardized_mat) <- colnames(mat)

zscore_mat<-standardized_mat[, !apply(is.na(standardized_mat), 2, any)]
zscore_final <- zscore_mat
num_rows <- nrow(zscore_final)
num_cols <- ncol(zscore_final)
for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    if (zscore_final[i,j]>=2) {
      zscore_final[i,j]<-1
    }
    else if (zscore_final[i,j]<=-2) {
      zscore_final[i,j]<-(-1)
    }
    else {
      zscore_final[i,j]<-0
    }
  }
}

zscore_mat <-round(zscore_mat, digits=2)
number_colors <- ifelse(zscore_mat >= 2 | zscore_mat <= -2, "white", "black")

pheatmapobj <-pheatmap(t(zscore_final),scale="none",fontsize_row=8,display_numbers=t(zscore_mat),number_color=t(number_colors))
reordered_number_colors <- number_colors[pheatmapobj$tree_col$order, pheatmapobj$tree_row$order]
pheatmap::pheatmap(
  t(zscore_final), 
  scale = "none", 
  fontsize_row = 8, 
  display_numbers = t(zscore_mat), 
  number_color = t(reordered_number_colors), 
  cluster_rows = TRUE, 
  cluster_cols = TRUE,color = c("#3278B8","#FEFFB8","#E80D14"),
  breaks = c(-2,-0.9,0.9,2)  
)


saveRDS(Mono_seuratclustering,file="Mono_seuratclustering.rds")

#------------------------------------------------------------------------------

#NK cells



#------------------------------------------------------------------------------
#------------------------------------------------------------------------------


#NK cells


#------------------------------------------------------------------------------
NK_seurat <- RunPCA(NK_seurat,npcs=100)

p <- ElbowPlot(NK_seurat,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
NK_seurat <- RunUMAP(NK_seurat, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun")
DimPlot(NK_seurat, reduction = "umap.rerun", split.by = "orig.ident", group.by = "orig.ident",ncol=3)


NK_seuratclustering <-NK_seurat
NK_seuratclustering[["RNA"]] <- JoinLayers(NK_seuratclustering[["RNA"]])
NK_seuratclustering <- RunAzimuth(NK_seuratclustering, reference = "pbmcref")


svg("66_UMAP_Plot_Post_Annotation_Level3_Pre_Clustering.svg")
DimPlot(NK_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

DimPlot(NK_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()




# Idents(NK_seuratclustering) <- "predicted.celltype.l3"
# names <- c("CD4 TCM_2","gdT_3","gdT_4","ILC","NK_3","NK_CD56bright")
# NK_seuratclustering <- subset(NK_seuratclustering, idents=names ,invert=TRUE)
# DimPlot(NK_seuratclustering, reduction = "umap.rerun", group.by = "predicted.celltype.l3",label=T,label.size = 3)

NK_seuratclustering <- RunPCA(NK_seuratclustering,npcs=100)

p <- ElbowPlot(NK_seuratclustering,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
NK_seuratclustering <- RunUMAP(NK_seuratclustering, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun1")




#------------------------------------------------------------------------------
# Perform NK_seuratclustering
#------------------------------------------------------------------------------

NK_seuratclustering <- FindNeighbors(NK_seuratclustering, reduction = "pca", dims = 1:50)
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(0.1), cluster.name = "harmony_cluster_0.1")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(0.2), cluster.name = "harmony_cluster_0.2")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(0.3), cluster.name = "harmony_cluster_0.3")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(0.4), cluster.name = "harmony_cluster_0.4")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(0.5), cluster.name = "harmony_cluster_0.5")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(0.6), cluster.name = "harmony_cluster_0.6")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(0.7), cluster.name = "harmony_cluster_0.7")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(0.8), cluster.name = "harmony_cluster_0.8")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(0.9), cluster.name = "harmony_cluster_0.9")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(1.0), cluster.name = "harmony_cluster_1.0")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(1.1), cluster.name = "harmony_cluster_1.1")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(1.2), cluster.name = "harmony_cluster_1.2")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(1.3), cluster.name = "harmony_cluster_1.3")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(1.4), cluster.name = "harmony_cluster_1.4")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(1.5), cluster.name = "harmony_cluster_1.5")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(1.6), cluster.name = "harmony_cluster_1.6")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(1.7), cluster.name = "harmony_cluster_1.7")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(1.8), cluster.name = "harmony_cluster_1.8")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(1.9), cluster.name = "harmony_cluster_1.9")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(2.0), cluster.name = "harmony_cluster_2.0")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(2.1), cluster.name = "harmony_cluster_2.1")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(2.2), cluster.name = "harmony_cluster_2.2")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(2.3), cluster.name = "harmony_cluster_2.3")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(2.4), cluster.name = "harmony_cluster_2.4")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(2.5), cluster.name = "harmony_cluster_2.5")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(2.6), cluster.name = "harmony_cluster_2.6")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(2.7), cluster.name = "harmony_cluster_2.7")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(2.8), cluster.name = "harmony_cluster_2.8")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(2.9), cluster.name = "harmony_cluster_2.9")
NK_seuratclustering <- FindClusters(NK_seuratclustering, resolution=c(3.0), cluster.name = "harmony_cluster_3.0")

#------------------------------------------------------------------------------
# Inspect First Round Clusters
#------------------------------------------------------------------------------

pdf("66_UMAP_Plots_Post_NK_seuratclustering.pdf")

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_0.1)))))
NK_seuratclustering@meta.data$harmony_cluster_0.1 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_0.1, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.1",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_0.2)))))
NK_seuratclustering@meta.data$harmony_cluster_0.2 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_0.2, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_0.3)))))
NK_seuratclustering@meta.data$harmony_cluster_0.3 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_0.3, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_0.4)))))
NK_seuratclustering@meta.data$harmony_cluster_0.4 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_0.4, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_0.5)))))
NK_seuratclustering@meta.data$harmony_cluster_0.5 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_0.5, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_0.6)))))
NK_seuratclustering@meta.data$harmony_cluster_0.6 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_0.6, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_0.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_0.7)))))
NK_seuratclustering@meta.data$harmony_cluster_0.7 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_0.7, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_0.8)))))
NK_seuratclustering@meta.data$harmony_cluster_0.8 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_0.8, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.8",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_0.9)))))
NK_seuratclustering@meta.data$harmony_cluster_0.9 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_0.9, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_1.0)))))
NK_seuratclustering@meta.data$harmony_cluster_1.0 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_1.0, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_1.1)))))
NK_seuratclustering@meta.data$harmony_cluster_1.1 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_1.1, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_1.2)))))
NK_seuratclustering@meta.data$harmony_cluster_1.2 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_1.2, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_1.3)))))
NK_seuratclustering@meta.data$harmony_cluster_1.3 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_1.3, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_1.4)))))
NK_seuratclustering@meta.data$harmony_cluster_1.4 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_1.4, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_1.5)))))
NK_seuratclustering@meta.data$harmony_cluster_1.5 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_1.5, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_1.6)))))
NK_seuratclustering@meta.data$harmony_cluster_1.6 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_1.6, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_1.7)))))
NK_seuratclustering@meta.data$harmony_cluster_1.7 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_1.7, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_1.8)))))
NK_seuratclustering@meta.data$harmony_cluster_1.8 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_1.8, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.8",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_1.9)))))
NK_seuratclustering@meta.data$harmony_cluster_1.9 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_1.9, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_2.0)))))
NK_seuratclustering@meta.data$harmony_cluster_2.0 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_2.0, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_2.1)))))
NK_seuratclustering@meta.data$harmony_cluster_2.1 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_2.1, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_2.2)))))
NK_seuratclustering@meta.data$harmony_cluster_2.2 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_2.2, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_2.3)))))
NK_seuratclustering@meta.data$harmony_cluster_2.3 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_2.3, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_2.4)))))
NK_seuratclustering@meta.data$harmony_cluster_2.4 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_2.4, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_2.5)))))
NK_seuratclustering@meta.data$harmony_cluster_2.5 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_2.5, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_2.6)))))
NK_seuratclustering@meta.data$harmony_cluster_2.6 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_2.6, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_2.7)))))
NK_seuratclustering@meta.data$harmony_cluster_2.7 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_2.7, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_2.8)))))
NK_seuratclustering@meta.data$harmony_cluster_2.8 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_2.8, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.8",label.size = 3,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_2.9)))))
NK_seuratclustering@meta.data$harmony_cluster_2.9 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_2.9, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(NK_seuratclustering@meta.data$harmony_cluster_3.0)))))
NK_seuratclustering@meta.data$harmony_cluster_3.0 <- factor(x=NK_seuratclustering@meta.data$harmony_cluster_3.0, levels=my_levels)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_3.0",label.size = 6,pt.size=0.5,raster=FALSE)

dev.off()


DimPlot(NK_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)





#------------------------------------------------------------------------------

# Select Resolution

#------------------------------------------------------------------------------

Idents(NK_seuratclustering) <- as.character(NK_seuratclustering@meta.data$harmony_cluster_0.7)

DimPlot(NK_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_0.7",label=T,label.size = 3,raster=FALSE)

svg("66_UMAP_Plot_Post_NK_seuratclustering_Pre_Recoding.svg")
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_0.7",label=T,label.size = 3)
dev.off()


NK_seuratclustering@meta.data$final_clusters <- NK_seuratclustering@meta.data$harmony_cluster_0.7

#if you need to split clusters
# umap_coords <- Embeddings(NK_seuratclustering, "umap.rerun1")
# 
# # Add UMAP coordinates to metadata for convenience
# NK_seuratclustering@meta.data$UMAP_1 <- umap_coords[, 1]
# NK_seuratclustering@meta.data$UMAP_2 <- umap_coords[, 2]
# 
# # Specify thresholds for splitting
# #threshold_x <- 0  # UMAP_1 threshold
# threshold_y <- 0 # UMAP_2 threshold
# # Get cells belonging to cluster ]
# 
# Idents(NK_seuratclustering) <- NK_seuratclustering@meta.data$final_clusters
# cluster_1_cells <- WhichCells(NK_seuratclustering, ident = "0")
# 
# 
# NK_seuratclustering@meta.data$final_clusters <- factor(
#   NK_seuratclustering@meta.data$final_clusters,
#   levels = 0:1)
# 
# NK_seuratclustering@meta.data$final_clusters <- as.character(NK_seuratclustering@meta.data$final_clusters)
# for (f in cluster_1_cells) {
#   # Get the row index for the cell in meta.data
#   cell_index <- which(rownames(NK_seuratclustering@meta.data) == f)
#   
#   # Get the UMAP_2 coordinate for the current cell 'f'
#   umap_value <- umap_coords[f, 2]  # Get the 2nd dimension of UMAP
#   
#   
#   
#   # Update final_clusters based on the UMAP_2 value
#   NK_seuratclustering@meta.data$final_clusters[cell_index] <- ifelse(
#     umap_value >= threshold_y,
#     "1",  # Assign cluster
#     "0"   # Assign cluster
#   )
# }


# Visualize the split groups on the UMAP plot
DimPlot(NK_seuratclustering, group.by = "final_clusters",reduction = "umap.rerun1",label=TRUE)


#------------------------------------------------------------------------------

# Perform Characterization

#------------------------------------------------------------------------------

###### rerun Azimuth ################


DimPlot(NK_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(NK_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)




#---------------------------
#final annotation level 1 

#------------------------------

my_levels <- c(0:4)

NK_seuratclustering@meta.data$final_clusters <- factor(x=NK_seuratclustering@meta.data$final_clusters, levels=my_levels)


#---------------------------
#final annontation level 3  

#------------------------------
# 
temp1 <- as.character(NK_seuratclustering@meta.data$predicted.celltype.l3)
temp2 <- as.character(NK_seuratclustering@meta.data$final_clusters)
names(temp2) <- dimnames(NK_seuratclustering@meta.data)[[1]]
temp3 <- NULL
for(i in levels(NK_seuratclustering@meta.data$final_clusters)) {
  print(i)
  temp5 <- as.character(i)
  temp6 <- temp1[temp2==temp5]
  temp7 <- names(rev(sort(table(temp6))))[1]
  temp8 <- names(temp2)[temp2==temp5]
  temp9 <- rep(temp7,length(temp8))
  names(temp9) <- temp8
  temp3 <- c(temp3,temp9)
}
temp3 <- temp3[names(temp2)]
NK_seuratclustering@meta.data$final.ann.3<- as.factor(temp3)

DimPlot(NK_seuratclustering, label=TRUE,group.by="final.ann.3", reduction = "umap.rerun1")


##### Stacked Plots
level.order <- as.character(table(NK_seuratclustering@meta.data$final_clusters))
temp <- NK_seuratclustering@meta.data
#### sample and cell type
temp <- as.data.frame(temp[,c(46,13)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-")
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="_",sep="_")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("CellType_Cluster","Cluster","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$CellType_Cluster <- factor(as.character(temp$CellType_Cluster))
temp$CellType <- factor(as.character(temp$CellType))
temp$Cluster <- factor(as.numeric(as.character(temp$Cluster)))
temp$CellType_nCells <-  paste(temp$CellType, temp$nCells, sep = "_")



bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
  geom_bar(width = 1, stat = "identity",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))#+geom_text(size = 1.5, position = position_stack(vjust = 0.2))
bp
bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
  geom_bar(width = 1,stat = "identity",position="fill",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
bp

NK_seuratclustering@meta.data$cluster_celltype <- paste( NK_seuratclustering@meta.data$final_clusters, NK_seuratclustering@meta.data$final.ann.3, sep = " :: "
)


DimPlot(NK_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1")



library(tidyr)

celltype_percentages_wide <- table(NK_seuratclustering@meta.data$cluster_celltype, NK_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()

NK_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100

print(NK_celltype_percentages_wide)


level.order <- as.character(levels(NK_seuratclustering@meta.data$cluster_celltype))
temp <- NK_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(1,50)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Sample') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Sample') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)




##### class##################

DimPlot(NK_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1",split.by="class",raster=FALSE)

level.order <- as.character(levels(NK_seuratclustering@meta.data$predicted.celltype.l3))
temp <- NK_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(5,50)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Class') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Class') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10) +scale_y_continuous(labels = scales::percent))

###### NK_seuratclustering Pheatmap################

#----------------------------------------------

###### NK_seuratclustering Characterization 
#------------------------------------------

###################################
#PCA Plot Cor = F Magnitude Based
##################################


level.order <- as.character(levels(NK_seuratclustering@meta.data$cluster_celltype))
temp <- NK_seuratclustering@meta.data
#### sample and predicted
temp <- as.data.frame(temp[,c(1,50)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
temp$Proportion <- (temp$nCells / ave(temp$nCells, temp$Sample, FUN = sum)) * 100


mat_temp <- temp[,c(2,3,5)]
mat_temp$CellType<-gsub(" ", "_", mat_temp$CellType)
cell_types <- unique(mat_temp$CellType)
samples <- unique(mat_temp$Sample)
mat <- matrix(0, nrow = length(samples), ncol = length(cell_types), dimnames = list(samples, cell_types))



for(i in 1:nrow(mat_temp)) {
  sample <- mat_temp[i, "Sample"]
  cell_type <- mat_temp[i, "CellType"]
  proportion <- mat_temp[i, "Proportion"]
  mat[sample, cell_type] <- proportion
}



#pca.results_mag <- princomp(t(mat),cor=F)
pca.results_mag <- prcomp(t(mat), center = TRUE, scale. = FALSE)
#pca.loadings <- loadings(pca.results_mag)
pca.loadings <- pca.results_mag$rotation
totalvar <- (pca.results_mag$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)



###################################
#PCA Plot Cor = T Pattern Based
##################################

#PCA PC1 PC2 COR T


#pca.results <- princomp(t(mat),cor=T)
pca.results <- prcomp(t(mat), center = TRUE, scale. = TRUE)

#pca.loadings <- loadings(pca.results)
pca.loadings <- pca.results$rotation
totalvar <- (pca.results$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)



# Remove HV outliers
# pattern <- "PBMC_HV_Rep"
# rowkeep <- grep(pattern,rownames(mat))
# mat_hv <- mat[rowkeep,]
# 
# 
# pca.results_outliers <- princomp(t(mat_hv),cor=F)
# temp3 <- loadings(pca.results_outliers)
# 
# temp4 <- temp3[,1]
# temp5 <- temp3[,2]
# temp6 <- mean(temp4,trim=0.20)
# temp7 <- mean(temp5,trim=0.20)
# temp44 <- abs((temp4-temp6)/sd(temp4))
# temp55 <- abs((temp5-temp7)/sd(temp5))
# X <- as.matrix(cbind(temp44,temp55))
# colnames(X) <- c("PCA1","PCA2")
# p1 <- ggplot(data = as.data.frame(X), aes(x = PCA1, y = PCA2)) +geom_point()
# use.x <- 3
# use.y <- 3
# 
# p1 <- p1 + geom_vline(xintercept=use.x,linetype='dashed')
# p1 <- p1 + geom_hline(yintercept=use.y,linetype='dashed')
# temp10 <- X
# temp10[,1] <- temp10[,1]>use.x
# temp10[,2] <- temp10[,2]>use.y
# temp11 <- dimnames(temp10)[[1]][apply(temp10,1,sum)>0]
# to.drop <- paste("Drop Samples:",temp11,sep = " ") 
# print(to.drop)
# 
# #drop HV from matrix if identified as outlier
# #mat_dropped <- -mat[rownames(mat)!="CSF_HV_Rep1_YA30",]


##-----------------------
#Pheatmap Percentage Cluster
##-----------------------
#colnames(mat) <- gsub("_"," ",colnames(mat))
print(pheatmap::pheatmap(t(mat),scale="none",fontsize_row=8,display_numbers=TRUE,number_color="Black"))

##-----------------------
#Pheatmap Correlation Cluster
##-----------------------
correlation_mat<-cor(t(mat))
print(pheatmap::pheatmap(correlation_mat,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="black"))


##-----------------------
#Pheatmap ZScore Cluster
##-----------------------
pattern <- "_HV"
rowkeep <- grep(pattern,rownames(mat))
mat_hv <- mat[rowkeep,]
hv_means<-colMeans(mat_hv)
hv_sd <- colSds(mat_hv)




num_rows <- nrow(mat)
num_cols <- ncol(mat)

standardized_mat <- matrix(NA, nrow = nrow(mat), ncol = ncol(mat))

for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    entry <- mat[i, j]
    s <- match(colnames(mat)[j], colnames(mat_hv))
    print(s)
    standardized_entry <- (entry - hv_means[s]) / hv_sd[s]
    print(standardized_entry)
    standardized_mat[i, j] <- standardized_entry
    
  }
}

rownames(standardized_mat) <- rownames(mat)
colnames(standardized_mat) <- colnames(mat)

zscore_mat<-standardized_mat[, !apply(is.na(standardized_mat), 2, any)]
zscore_final <- zscore_mat
num_rows <- nrow(zscore_final)
num_cols <- ncol(zscore_final)
for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    if (zscore_final[i,j]>=2) {
      zscore_final[i,j]<-1
    }
    else if (zscore_final[i,j]<=-2) {
      zscore_final[i,j]<-(-1)
    }
    else {
      zscore_final[i,j]<-0
    }
  }
}

zscore_mat <-round(zscore_mat, digits=2)
number_colors <- ifelse(zscore_mat >= 2 | zscore_mat <= -2, "white", "black")

pheatmapobj <-pheatmap(t(zscore_final),scale="none",fontsize_row=8,display_numbers=t(zscore_mat),number_color=t(number_colors))
reordered_number_colors <- number_colors[pheatmapobj$tree_col$order, pheatmapobj$tree_row$order]
pheatmap::pheatmap(
  t(zscore_final), 
  scale = "none", 
  fontsize_row = 8, 
  display_numbers = t(zscore_mat), 
  number_color = t(reordered_number_colors), 
  cluster_rows = TRUE, 
  cluster_cols = TRUE
)



saveRDS(NK_seuratclustering,file="NK_seuratclustering_temp.rds")

#------------------------------------------------------------------------------

#other cells


#------------------------------------------------------------------------------

other_seurat <- RunPCA(other_seurat,npcs=100)

p <- ElbowPlot(other_seurat,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
other_seurat <- RunUMAP(other_seurat, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun")
DimPlot(other_seurat, reduction = "umap.rerun", split.by = "orig.ident", group.by = "orig.ident",ncol=3)


other_seuratclustering <-other_seurat
other_seuratclustering[["RNA"]] <- JoinLayers(other_seuratclustering[["RNA"]])
other_seuratclustering <- RunAzimuth(other_seuratclustering, reference = "pbmcref")


svg("66_UMAP_Plot_Post_Annotation_Level3_Pre_Clustering.svg")
DimPlot(other_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

DimPlot(other_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()

table(other_seuratclustering@meta.data$predicted.celltype.l3)
Idents(other_seuratclustering) <- "predicted.celltype.l3"
names <- c("B intermediate kappa",
           "B intermediate lambda",
           "CD14 Mono",
           "CD16 Mono",
           "CD4 Proliferating",
           "CD4 TCM_2",
           "cDC1",
           "cDC2_2",
           "Eryth",
           "NK_CD56bright",
           "pDC",
           "Platelet")
other_seuratclustering <- subset(other_seuratclustering, idents=names ,invert=TRUE)
DimPlot(other_seuratclustering, reduction = "umap.rerun", group.by = "predicted.celltype.l3",label=T,label.size = 3)

other_seuratclustering <- RunPCA(other_seuratclustering,npcs=100)

p <- ElbowPlot(other_seuratclustering,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
other_seuratclustering <- RunUMAP(other_seuratclustering, dims = 1:100, reduction = "pca", reduction.name = "umap.rerun1")




#------------------------------------------------------------------------------
# Perform other_seuratclustering
#------------------------------------------------------------------------------

other_seuratclustering <- FindNeighbors(other_seuratclustering, reduction = "pca", dims = 1:50)
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(0.1), cluster.name = "harmony_cluster_0.1")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(0.2), cluster.name = "harmony_cluster_0.2")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(0.3), cluster.name = "harmony_cluster_0.3")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(0.4), cluster.name = "harmony_cluster_0.4")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(0.5), cluster.name = "harmony_cluster_0.5")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(0.6), cluster.name = "harmony_cluster_0.6")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(0.7), cluster.name = "harmony_cluster_0.7")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(0.8), cluster.name = "harmony_cluster_0.8")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(0.9), cluster.name = "harmony_cluster_0.9")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(1.0), cluster.name = "harmony_cluster_1.0")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(1.1), cluster.name = "harmony_cluster_1.1")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(1.2), cluster.name = "harmony_cluster_1.2")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(1.3), cluster.name = "harmony_cluster_1.3")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(1.4), cluster.name = "harmony_cluster_1.4")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(1.5), cluster.name = "harmony_cluster_1.5")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(1.6), cluster.name = "harmony_cluster_1.6")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(1.7), cluster.name = "harmony_cluster_1.7")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(1.8), cluster.name = "harmony_cluster_1.8")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(1.9), cluster.name = "harmony_cluster_1.9")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(2.0), cluster.name = "harmony_cluster_2.0")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(2.1), cluster.name = "harmony_cluster_2.1")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(2.2), cluster.name = "harmony_cluster_2.2")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(2.3), cluster.name = "harmony_cluster_2.3")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(2.4), cluster.name = "harmony_cluster_2.4")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(2.5), cluster.name = "harmony_cluster_2.5")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(2.6), cluster.name = "harmony_cluster_2.6")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(2.7), cluster.name = "harmony_cluster_2.7")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(2.8), cluster.name = "harmony_cluster_2.8")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(2.9), cluster.name = "harmony_cluster_2.9")
other_seuratclustering <- FindClusters(other_seuratclustering, resolution=c(3.0), cluster.name = "harmony_cluster_3.0")

#------------------------------------------------------------------------------
# Inspect First Round Clusters
#------------------------------------------------------------------------------

pdf("66_UMAP_Plots_Post_other_seuratclustering.pdf")

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_0.1)))))
other_seuratclustering@meta.data$harmony_cluster_0.1 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_0.1, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.1",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_0.2)))))
other_seuratclustering@meta.data$harmony_cluster_0.2 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_0.2, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_0.3)))))
other_seuratclustering@meta.data$harmony_cluster_0.3 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_0.3, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_0.4)))))
other_seuratclustering@meta.data$harmony_cluster_0.4 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_0.4, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_0.5)))))
other_seuratclustering@meta.data$harmony_cluster_0.5 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_0.5, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_0.6)))))
other_seuratclustering@meta.data$harmony_cluster_0.6 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_0.6, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_0.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_0.7)))))
other_seuratclustering@meta.data$harmony_cluster_0.7 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_0.7, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_0.8)))))
other_seuratclustering@meta.data$harmony_cluster_0.8 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_0.8, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.8",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_0.9)))))
other_seuratclustering@meta.data$harmony_cluster_0.9 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_0.9, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_1.0)))))
other_seuratclustering@meta.data$harmony_cluster_1.0 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_1.0, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_1.1)))))
other_seuratclustering@meta.data$harmony_cluster_1.1 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_1.1, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_1.2)))))
other_seuratclustering@meta.data$harmony_cluster_1.2 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_1.2, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_1.3)))))
other_seuratclustering@meta.data$harmony_cluster_1.3 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_1.3, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_1.4)))))
other_seuratclustering@meta.data$harmony_cluster_1.4 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_1.4, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_1.5)))))
other_seuratclustering@meta.data$harmony_cluster_1.5 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_1.5, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_1.6)))))
other_seuratclustering@meta.data$harmony_cluster_1.6 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_1.6, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_1.7)))))
other_seuratclustering@meta.data$harmony_cluster_1.7 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_1.7, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_1.8)))))
other_seuratclustering@meta.data$harmony_cluster_1.8 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_1.8, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.8",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_1.9)))))
other_seuratclustering@meta.data$harmony_cluster_1.9 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_1.9, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_2.0)))))
other_seuratclustering@meta.data$harmony_cluster_2.0 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_2.0, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_2.1)))))
other_seuratclustering@meta.data$harmony_cluster_2.1 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_2.1, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_2.2)))))
other_seuratclustering@meta.data$harmony_cluster_2.2 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_2.2, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_2.3)))))
other_seuratclustering@meta.data$harmony_cluster_2.3 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_2.3, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_2.4)))))
other_seuratclustering@meta.data$harmony_cluster_2.4 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_2.4, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_2.5)))))
other_seuratclustering@meta.data$harmony_cluster_2.5 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_2.5, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_2.6)))))
other_seuratclustering@meta.data$harmony_cluster_2.6 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_2.6, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_2.7)))))
other_seuratclustering@meta.data$harmony_cluster_2.7 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_2.7, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_2.8)))))
other_seuratclustering@meta.data$harmony_cluster_2.8 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_2.8, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.8",label.size = 3,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_2.9)))))
other_seuratclustering@meta.data$harmony_cluster_2.9 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_2.9, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_seuratclustering@meta.data$harmony_cluster_3.0)))))
other_seuratclustering@meta.data$harmony_cluster_3.0 <- factor(x=other_seuratclustering@meta.data$harmony_cluster_3.0, levels=my_levels)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_3.0",label.size = 6,pt.size=0.5,raster=FALSE)

dev.off()

other_seuratclustering  <- RunAzimuth(other_seuratclustering, reference = "pbmcref")
DimPlot(other_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)





#------------------------------------------------------------------------------

# Select Resolution

#------------------------------------------------------------------------------

Idents(other_seuratclustering) <- as.character(other_seuratclustering@meta.data$harmony_cluster_0.4)

DimPlot(other_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_0.4",label=T,label.size = 3,raster=FALSE)

svg("66_UMAP_Plot_Post_other_seuratclustering_Pre_Recoding.svg")
DimPlot(other_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_0.4",label=T,label.size = 3)
dev.off()


other_seuratclustering@meta.data$final_clusters <- other_seuratclustering@meta.data$harmony_cluster_0.4


DimPlot(other_seuratclustering, reduction = "umap.rerun1", group.by = "final_clusters",label=T,label.size = 3)







#------------------------------------------------------------------------------

# Perform Characterization

#------------------------------------------------------------------------------



###### rerun Azimuth ################


DimPlot(other_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(other_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)




#---------------------------
#final annotation level 1 

#------------------------------

my_levels <- c(0:1)

other_seuratclustering@meta.data$final_clusters <- factor(x=other_seuratclustering@meta.data$final_clusters, levels=my_levels)


#---------------------------
#final annontation level 3  

#------------------------------

temp1 <- as.character(other_seuratclustering@meta.data$predicted.celltype.l3)
temp2 <- as.character(other_seuratclustering@meta.data$final_clusters)
names(temp2) <- dimnames(other_seuratclustering@meta.data)[[1]]
temp3 <- NULL
for(i in levels(other_seuratclustering@meta.data$final_clusters)) {
  print(i)
  temp5 <- as.character(i)
  temp6 <- temp1[temp2==temp5]
  temp7 <- names(rev(sort(table(temp6))))[1]
  temp8 <- names(temp2)[temp2==temp5]
  temp9 <- rep(temp7,length(temp8))
  names(temp9) <- temp8
  temp3 <- c(temp3,temp9)
}
temp3 <- temp3[names(temp2)]
other_seuratclustering@meta.data$final.ann.3<- as.factor(temp3)

DimPlot(other_seuratclustering, label=TRUE,group.by="final.ann.3", reduction = "umap.rerun1")


##### Stacked Plots 
level.order <- as.character(table(other_seuratclustering@meta.data$final_clusters))
temp <- other_seuratclustering@meta.data
#### sample and cell type 
temp <- as.data.frame(temp[,c(46,13)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-")
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="_",sep="_")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("CellType_Cluster","Cluster","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$CellType_Cluster <- factor(as.character(temp$CellType_Cluster))
temp$CellType <- factor(as.character(temp$CellType))
temp$Cluster <- factor(as.numeric(as.character(temp$Cluster)))
temp$CellType_nCells <-  paste(temp$CellType, temp$nCells, sep = "_")



bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
  geom_bar(width = 1, stat = "identity",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))#+geom_text(size = 1.5, position = position_stack(vjust = 0.2))
bp
bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
  geom_bar(width = 1,stat = "identity",position="fill",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
bp

other_seuratclustering@meta.data$cluster_celltype <- paste( other_seuratclustering@meta.data$final_clusters, other_seuratclustering@meta.data$final.ann.3, sep = " :: "
)


DimPlot(other_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1")



library(tidyr)

celltype_percentages_wide <- table(other_seuratclustering@meta.data$cluster_celltype, other_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()

other_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100

print(other_celltype_percentages_wide)



level.order <- as.character(levels(other_seuratclustering@meta.data$cluster_celltype))
temp <- other_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(1,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Sample') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Sample') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)


##### class##################

DimPlot(other_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1",split.by="class",raster=FALSE)

level.order <- as.character(levels(other_seuratclustering@meta.data$predicted.celltype.l3))
temp <- other_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(5,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Class') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Class') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)

###### other_seuratclustering Pheatmap################

#----------------------------------------------

###### other_seuratclustering Characterization 
#------------------------------------------

###################################
#PCA Plot Cor = F Magnitude Based
##################################


level.order <- as.character(levels(other_seuratclustering@meta.data$cluster_celltype))
temp <- other_seuratclustering@meta.data
#### sample and predicted
temp <- as.data.frame(temp[,c(1,51)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
temp$Proportion <- (temp$nCells / ave(temp$nCells, temp$Sample, FUN = sum)) * 100


mat_temp <- temp[,c(2,3,5)]
mat_temp$CellType<-gsub(" ", "_", mat_temp$CellType)
cell_types <- unique(mat_temp$CellType)
samples <- unique(mat_temp$Sample)
mat <- matrix(0, nrow = length(samples), ncol = length(cell_types), dimnames = list(samples, cell_types))



for(i in 1:nrow(mat_temp)) {
  sample <- mat_temp[i, "Sample"]
  cell_type <- mat_temp[i, "CellType"]
  proportion <- mat_temp[i, "Proportion"]
  mat[sample, cell_type] <- proportion
}


shapes.2.use <- c(rep(15,8),rep(19,19))
col.2.use <-c(rep("red",8),rep("green",19))



#pca.results_mag <- princomp(t(mat),cor=F)
pca.results_mag <- prcomp(t(mat), center = TRUE, scale. = FALSE)
#pca.loadings <- loadings(pca.results_mag)
pca.loadings <- pca.results_mag$rotation
totalvar <- (pca.results_mag$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)



###################################
#PCA Plot Cor = T Pattern Based
##################################

#PCA PC1 PC2 COR T


#pca.results <- princomp(t(mat),cor=T)
pca.results <- prcomp(t(mat), center = TRUE, scale. = TRUE)

#pca.loadings <- loadings(pca.results)
pca.loadings <- pca.results$rotation
totalvar <- (pca.results$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)



# # Remove HV outliers
# pattern <- "PBMC_HV_Rep"
# rowkeep <- grep(pattern,rownames(mat))
# mat_hv <- mat[rowkeep,]
# 
# 
# pca.results_outliers <- princomp(t(mat_hv),cor=F)
# temp3 <- loadings(pca.results_outliers)
# 
# temp4 <- temp3[,1]
# temp5 <- temp3[,2]
# temp6 <- mean(temp4,trim=0.20)
# temp7 <- mean(temp5,trim=0.20)
# temp44 <- abs((temp4-temp6)/sd(temp4))
# temp55 <- abs((temp5-temp7)/sd(temp5))
# X <- as.matrix(cbind(temp44,temp55))
# colnames(X) <- c("PCA1","PCA2")
# p1 <- ggplot(data = as.data.frame(X), aes(x = PCA1, y = PCA2)) +geom_point()
# use.x <- 3
# use.y <- 3
# 
# p1 <- p1 + geom_vline(xintercept=use.x,linetype='dashed')
# p1 <- p1 + geom_hline(yintercept=use.y,linetype='dashed')
# temp10 <- X
# temp10[,1] <- temp10[,1]>use.x
# temp10[,2] <- temp10[,2]>use.y
# temp11 <- dimnames(temp10)[[1]][apply(temp10,1,sum)>0]
# to.drop <- paste("Drop Samples:",temp11,sep = " ") 
# print(to.drop)

#drop HV from matrix if identified as outlier
#mat_dropped <- -mat[rownames(mat)!="CSF_HV_Rep1_YA30",]


##-----------------------
#Pheatmap Percentage Cluster
##-----------------------

#colnames(mat) <- gsub("_"," ",colnames(mat))
print(pheatmap::pheatmap(t(mat),scale="none",fontsize_row=8,display_numbers=TRUE,number_color="Black"))

##-----------------------
#Pheatmap Correlation Cluster
##-----------------------
correlation_mat<-cor(t(mat))
print(pheatmap::pheatmap(correlation_mat,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="black"))


##-----------------------
#Pheatmap ZScore Cluster
##-----------------------


pattern <- "_HV"
rowkeep <- grep(pattern,rownames(mat))
mat_hv <- mat[rowkeep,]
hv_means<-colMeans(mat_hv)
hv_sd <- colSds(mat_hv)




num_rows <- nrow(mat)
num_cols <- ncol(mat)

standardized_mat <- matrix(NA, nrow = nrow(mat), ncol = ncol(mat))

for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    entry <- mat[i, j]
    s <- match(colnames(mat)[j], colnames(mat_hv))
    print(s)
    standardized_entry <- (entry - hv_means[s]) / hv_sd[s]
    print(standardized_entry)
    standardized_mat[i, j] <- standardized_entry
    
  }
}

rownames(standardized_mat) <- rownames(mat)
colnames(standardized_mat) <- colnames(mat)

zscore_mat<-standardized_mat[, !apply(is.na(standardized_mat), 2, any)]
zscore_final <- zscore_mat
num_rows <- nrow(zscore_final)
num_cols <- ncol(zscore_final)
for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    if (zscore_final[i,j]>=2) {
      zscore_final[i,j]<-1
    }
    else if (zscore_final[i,j]<=-2) {
      zscore_final[i,j]<-(-1)
    }
    else {
      zscore_final[i,j]<-0
    }
  }
}

#zscore_final<-zscore_final[, which(colSums(zscore_final) != 0)]
print(pheatmap::pheatmap(t(zscore_final),scale="none",fontsize_row=8,display_numbers=t(zscore_mat),number_color="white"))

pheatmap::pheatmap(
  t(zscore_final),  # Transpose for correct orientation
  scale = "none",
  fontsize_row = 8,
  display_numbers = t(zscore_mat),  # Transpose zscore_mat for alignment
  number_color = "white"
)



saveRDS(other_seuratclustering,file="other_seuratclustering.rds")






#------------------------------------------------------------------------------

#Other T cells





#------------------------------------------------------------------------------
other_T_seurat <- RunPCA(other_T_seurat,npcs=100)

p <- ElbowPlot(other_T_seurat,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
other_T_seurat <- RunUMAP(other_T_seurat, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun")
DimPlot(other_T_seurat, reduction = "umap.rerun", split.by = "orig.ident", group.by = "orig.ident",ncol=3)


other_T_seuratclustering <-other_T_seurat
other_T_seuratclustering[["RNA"]] <- JoinLayers(other_T_seuratclustering[["RNA"]])
other_T_seuratclustering <- RunAzimuth(other_T_seuratclustering, reference = "pbmcref")


svg("66_UMAP_Plot_Post_Annotation_Level3_Pre_Clustering.svg")
DimPlot(other_T_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()
dev.off()

DimPlot(other_T_seuratclustering, reduction = "umap.rerun", group.by = c("predicted.celltype.l3"),label=T,label.size = 3,repel=T) + NoLegend()


table(other_T_seuratclustering@meta.data$predicted.celltype.l3)

Idents(other_T_seuratclustering) <- "predicted.celltype.l3"
names <- c("CD8 Naive_2","CD8 TEM_1","CD8 TEM_2","CD8 TEM_3","CD8 TEM_6","NK_3","NK_4" )
other_T_seuratclustering <- subset(other_T_seuratclustering, idents=names ,invert=TRUE)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun", group.by = "predicted.celltype.l3",label=T,label.size = 3)

other_T_seuratclustering <- RunPCA(other_T_seuratclustering,npcs=100)

p <- ElbowPlot(other_T_seuratclustering,ndims=100) + geom_vline(xintercept=50,color="black",linetype=2)
p
other_T_seuratclustering <- RunUMAP(other_T_seuratclustering, dims = 1:50, reduction = "pca", reduction.name = "umap.rerun1")




#------------------------------------------------------------------------------
# Perform other_T_seuratclustering
#------------------------------------------------------------------------------

other_T_seuratclustering <- FindNeighbors(other_T_seuratclustering, reduction = "pca", dims = 1:50)
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(0.1), cluster.name = "harmony_cluster_0.1")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(0.2), cluster.name = "harmony_cluster_0.2")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(0.3), cluster.name = "harmony_cluster_0.3")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(0.4), cluster.name = "harmony_cluster_0.4")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(0.5), cluster.name = "harmony_cluster_0.5")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(0.6), cluster.name = "harmony_cluster_0.6")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(0.7), cluster.name = "harmony_cluster_0.7")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(0.8), cluster.name = "harmony_cluster_0.8")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(0.9), cluster.name = "harmony_cluster_0.9")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(1.0), cluster.name = "harmony_cluster_1.0")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(1.1), cluster.name = "harmony_cluster_1.1")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(1.2), cluster.name = "harmony_cluster_1.2")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(1.3), cluster.name = "harmony_cluster_1.3")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(1.4), cluster.name = "harmony_cluster_1.4")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(1.5), cluster.name = "harmony_cluster_1.5")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(1.6), cluster.name = "harmony_cluster_1.6")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(1.7), cluster.name = "harmony_cluster_1.7")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(1.8), cluster.name = "harmony_cluster_1.8")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(1.9), cluster.name = "harmony_cluster_1.9")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(2.0), cluster.name = "harmony_cluster_2.0")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(2.1), cluster.name = "harmony_cluster_2.1")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(2.2), cluster.name = "harmony_cluster_2.2")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(2.3), cluster.name = "harmony_cluster_2.3")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(2.4), cluster.name = "harmony_cluster_2.4")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(2.5), cluster.name = "harmony_cluster_2.5")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(2.6), cluster.name = "harmony_cluster_2.6")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(2.7), cluster.name = "harmony_cluster_2.7")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(2.8), cluster.name = "harmony_cluster_2.8")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(2.9), cluster.name = "harmony_cluster_2.9")
other_T_seuratclustering <- FindClusters(other_T_seuratclustering, resolution=c(3.0), cluster.name = "harmony_cluster_3.0")

#------------------------------------------------------------------------------
# Inspect First Round Clusters
#------------------------------------------------------------------------------

pdf("66_UMAP_Plots_Post_other_T_seuratclustering.pdf")

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_0.1)))))
other_T_seuratclustering@meta.data$harmony_cluster_0.1 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_0.1, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.1",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_0.2)))))
other_T_seuratclustering@meta.data$harmony_cluster_0.2 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_0.2, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_0.3)))))
other_T_seuratclustering@meta.data$harmony_cluster_0.3 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_0.3, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_0.4)))))
other_T_seuratclustering@meta.data$harmony_cluster_0.4 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_0.4, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_0.5)))))
other_T_seuratclustering@meta.data$harmony_cluster_0.5 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_0.5, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_0.6)))))
other_T_seuratclustering@meta.data$harmony_cluster_0.6 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_0.6, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun", label=TRUE,group.by="harmony_cluster_0.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_0.7)))))
other_T_seuratclustering@meta.data$harmony_cluster_0.7 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_0.7, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_0.8)))))
other_T_seuratclustering@meta.data$harmony_cluster_0.8 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_0.8, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.8",label.size = 6,pt.size=0.5,raster=FALSE)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_0.9)))))
other_T_seuratclustering@meta.data$harmony_cluster_0.9 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_0.9, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_0.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_1.0)))))
other_T_seuratclustering@meta.data$harmony_cluster_1.0 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_1.0, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_1.1)))))
other_T_seuratclustering@meta.data$harmony_cluster_1.1 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_1.1, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_1.2)))))
other_T_seuratclustering@meta.data$harmony_cluster_1.2 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_1.2, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_1.3)))))
other_T_seuratclustering@meta.data$harmony_cluster_1.3 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_1.3, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_1.4)))))
other_T_seuratclustering@meta.data$harmony_cluster_1.4 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_1.4, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_1.5)))))
other_T_seuratclustering@meta.data$harmony_cluster_1.5 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_1.5, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_1.6)))))
other_T_seuratclustering@meta.data$harmony_cluster_1.6 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_1.6, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_1.7)))))
other_T_seuratclustering@meta.data$harmony_cluster_1.7 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_1.7, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_1.8)))))
other_T_seuratclustering@meta.data$harmony_cluster_1.8 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_1.8, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.8",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_1.9)))))
other_T_seuratclustering@meta.data$harmony_cluster_1.9 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_1.9, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_1.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_2.0)))))
other_T_seuratclustering@meta.data$harmony_cluster_2.0 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_2.0, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.0",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_2.1)))))
other_T_seuratclustering@meta.data$harmony_cluster_2.1 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_2.1, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.1",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_2.2)))))
other_T_seuratclustering@meta.data$harmony_cluster_2.2 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_2.2, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.2",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_2.3)))))
other_T_seuratclustering@meta.data$harmony_cluster_2.3 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_2.3, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.3",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_2.4)))))
other_T_seuratclustering@meta.data$harmony_cluster_2.4 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_2.4, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.4",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_2.5)))))
other_T_seuratclustering@meta.data$harmony_cluster_2.5 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_2.5, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.5",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_2.6)))))
other_T_seuratclustering@meta.data$harmony_cluster_2.6 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_2.6, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.6",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_2.7)))))
other_T_seuratclustering@meta.data$harmony_cluster_2.7 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_2.7, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.7",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_2.8)))))
other_T_seuratclustering@meta.data$harmony_cluster_2.8 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_2.8, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.8",label.size = 3,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_2.9)))))
other_T_seuratclustering@meta.data$harmony_cluster_2.9 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_2.9, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_2.9",label.size = 6,pt.size=0.5)

my_levels <- as.character(c(0:length(table(as.character(other_T_seuratclustering@meta.data$harmony_cluster_3.0)))))
other_T_seuratclustering@meta.data$harmony_cluster_3.0 <- factor(x=other_T_seuratclustering@meta.data$harmony_cluster_3.0, levels=my_levels)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", label=TRUE,group.by="harmony_cluster_3.0",label.size = 6,pt.size=0.5,raster=FALSE)

dev.off()

other_T_seuratclustering  <- RunAzimuth(other_T_seuratclustering, reference = "pbmcref")
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)

table(other_T_seuratclustering@meta.data$predicted.celltype.l3)
Idents(other_T_seuratclustering) <- "predicted.celltype.l3"
names <- c("CD8 TEM_3", "CD8 TEM_6")
other_T_seuratclustering <- subset(other_T_seuratclustering, idents=names ,invert=TRUE)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)


#------------------------------------------------------------------------------

# Select Resolution

#------------------------------------------------------------------------------

Idents(other_T_seuratclustering) <- as.character(other_T_seuratclustering@meta.data$harmony_cluster_1.3)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_1.3",label=T,label.size = 3,raster=FALSE)
svg("66_UMAP_Plot_Post_other_T_seuratclustering_Pre_Recoding.svg")
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", group.by = "harmony_cluster_1.3",label=T,label.size = 3)
dev.off()


other_T_seuratclustering@meta.data$final_clusters <- other_T_seuratclustering@meta.data$harmony_cluster_1.3

i <- 6
temp2 <- other_T_seuratclustering[,(other_T_seuratclustering@meta.data$harmony_cluster_1.3==i)]
temp3 <- DimPlot(temp2, label=FALSE,group.by="harmony_cluster_1.3",reduction = "umap.rerun1")
temp3
temp4 <- temp3$data[,1]
temp5 <- temp3$data[,2]
X <- as.matrix(cbind(temp4,temp5))
dimnames(X)[[1]] <- colnames(temp2)
dimnames(X)[[2]] <- c("UMAP_1","UMAP_2")
umap_coords <- Embeddings(other_T_seuratclustering, "umap.rerun1")

cells_to_relabel <- rownames(umap_coords)[
  umap_coords[,1] < -6.5 & umap_coords[,2] > 4
]

cells_to_relabel<- cells_to_relabel[cells_to_relabel %in% colnames(temp2)]

other_T_seuratclustering@meta.data$final_clusters[
  rownames(other_T_seuratclustering@meta.data) %in% cells_to_relabel
] <- 9

my_levels <- as.character(0:9)
other_T_seuratclustering@meta.data$final_clusters <- factor(
  other_T_seuratclustering@meta.data$final_clusters,
  levels = my_levels
)

# set identities
Idents(other_T_seuratclustering) <- other_T_seuratclustering@meta.data$final_clusters

# plot
DimPlot(other_T_seuratclustering, reduction="umap.rerun1", group.by="final_clusters", label=TRUE, label.size=3)

temp1 <- as.character(other_T_seuratclustering@meta.data$final_clusters)
temp1 <- ifelse(temp1=="5","0",temp1)
temp1 <- ifelse(temp1=="7","0",temp1)
temp1 <- ifelse(temp1=="3","1",temp1)
temp1 <- ifelse(temp1=="4","1",temp1)


other_T_seuratclustering@meta.data$final_clusters <- factor(temp1)
temp0 <- rev(sort(table(other_T_seuratclustering@meta.data$final_clusters)))
temp1 <- as.character(other_T_seuratclustering@meta.data$final_clusters)
for (i in 1:length(temp0)) {
  temp1 <- ifelse(temp1==names(temp0[i]),paste(c("X",i-1),sep="",collapse=""),temp1)
  
}

temp1 <- str_replace_all(temp1,"X","")
other_T_seuratclustering@meta.data$final_clusters <- factor(temp1,levels=as.character(c(0:(length(temp0)-1))))

Idents(other_T_seuratclustering) <- as.character(other_T_seuratclustering@meta.data$final_clusters)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", group.by = "final_clusters",label=T,label.size = 3)


#------------------------------------------------------------------------------

# Perform Characterization

#------------------------------------------------------------------------------

###### rerun Azimuth ################

# temp0 <- sort(unique(other_T_seuratclustering@meta.data$final_clusters))
# other_T_seuratclustering  <- RunAzimuth(other_T_seuratclustering, reference = "pbmcref")
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l1",label=T,label.size = 3)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l2",label=T,label.size = 3)
DimPlot(other_T_seuratclustering, reduction = "umap.rerun1", group.by = "predicted.celltype.l3",label=T,label.size = 3)




#---------------------------
#final annotation level 1 

#------------------------------

my_levels <- c(0:5)

other_T_seuratclustering@meta.data$final_clusters <- factor(x=other_T_seuratclustering@meta.data$final_clusters, levels=my_levels)


#---------------------------
#final annontation level 3  

#------------------------------

temp1 <- as.character(other_T_seuratclustering@meta.data$predicted.celltype.l3)
temp2 <- as.character(other_T_seuratclustering@meta.data$final_clusters)
names(temp2) <- dimnames(other_T_seuratclustering@meta.data)[[1]]
temp3 <- NULL
for(i in levels(other_T_seuratclustering@meta.data$final_clusters)) {
  print(i)
  temp5 <- as.character(i)
  temp6 <- temp1[temp2==temp5]
  temp7 <- names(rev(sort(table(temp6))))[1]
  temp8 <- names(temp2)[temp2==temp5]
  temp9 <- rep(temp7,length(temp8))
  names(temp9) <- temp8
  temp3 <- c(temp3,temp9)
}
temp3 <- temp3[names(temp2)]
other_T_seuratclustering@meta.data$final.ann.3<- as.factor(temp3)

DimPlot(other_T_seuratclustering, label=TRUE,group.by="final.ann.3", reduction = "umap.rerun1")


##### Stacked Plots 
level.order <- as.character(table(other_T_seuratclustering@meta.data$final_clusters))
temp <- other_T_seuratclustering@meta.data
#### sample and cell type
temp <- as.data.frame(temp[,c(46,13)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-")
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="_",sep="_")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("CellType_Cluster","Cluster","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$CellType_Cluster <- factor(as.character(temp$CellType_Cluster))
temp$CellType <- factor(as.character(temp$CellType))
temp$Cluster <- factor(as.numeric(as.character(temp$Cluster)))
temp$CellType_nCells <-  paste(temp$CellType, temp$nCells, sep = "_")



bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
  geom_bar(width = 1, stat = "identity",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))#+geom_text(size = 1.5, position = position_stack(vjust = 0.2))
bp
bp <- ggplot(temp,aes(x=Cluster, y=nCells, fill=CellType,label=CellType_nCells))+
  geom_bar(width = 1,stat = "identity",position="fill",color="black") + xlab('Cluster') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
bp

other_T_seuratclustering@meta.data$cluster_celltype <- paste( other_T_seuratclustering@meta.data$final_clusters, other_T_seuratclustering@meta.data$final.ann.3, sep = " :: "
)


DimPlot(other_T_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1")



library(tidyr)

celltype_percentages_wide <- table(other_T_seuratclustering@meta.data$cluster_celltype, other_T_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()

other_T_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100

print(other_T_celltype_percentages_wide)



level.order <- as.character(levels(other_T_seuratclustering@meta.data$cluster_celltype))
temp <- other_T_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(1,53)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Sample') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Sample') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)




##### class##################

DimPlot(other_T_seuratclustering, label=TRUE,group.by="cluster_celltype", reduction = "umap.rerun1",split.by="class",raster=FALSE)


level.order <- as.character(levels(other_T_seuratclustering@meta.data$predicted.celltype.l3))
temp <- other_T_seuratclustering@meta.data
#### sample and class 
temp <- as.data.frame(temp[,c(5,53)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="stack",color="black") + xlab('Class') + ylab('nCells') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10))
ggplot(temp, aes(x=Sample, y=nCells, fill=CellType)) + geom_bar(stat = "identity",position="fill",color="black") + xlab('Class') + ylab('PROP') + theme(axis.text.x = element_text(angle = 45, hjust=1,size=10)) +scale_y_continuous(labels = scales::percent)

###### other_T_seuratclustering Pheatmap################

#----------------------------------------------

###### other_T_seuratclustering Characterization 
#------------------------------------------

###################################
#PCA Plot Cor = F Magnitude Based
##################################


level.order <- as.character(levels(other_T_seuratclustering@meta.data$cluster_celltype))
temp <- other_T_seuratclustering@meta.data
#### sample and predicted
temp <- as.data.frame(temp[,c(1,53)])
temptemp <- apply(temp,1,paste,collapse="-",sep="-")
temptemptemp <- table(temptemp)
temp <- cbind(names(temptemptemp),as.numeric(temptemptemp))
temptemp <- str_split(as.character(temp[,1]),"-", n =2)
temptemp <- as.data.frame(temptemp)
temptemp <- t(temptemp)
temp <- cbind(temp,temptemp)
temptemp <- temp[,c(3:4)]
temptemp <- apply(temptemp,1,paste,collapse="-",sep="-")
temp <- cbind(temp,temptemp)
rownames(temp) <- temp[,1]
temp[,1] <- temp[,5]
temp <- temp[,-c(5)]
temp <- temp[,c(1,3,4,2)]
dimnames(temp)[[2]] <- c("Sample_CellType","Sample","CellType","nCells")
temp <- as.data.frame(temp)
temp$nCells <- as.numeric(as.character(temp$nCells))
temp$Sample_CellType <- factor(as.character(temp$Sample_CellType))
temp$CellType <- factor(as.character(temp$CellType))
temp$Proportion <- (temp$nCells / ave(temp$nCells, temp$Sample, FUN = sum)) * 100


mat_temp <- temp[,c(2,3,5)]
mat_temp$CellType<-gsub(" ", "_", mat_temp$CellType)
cell_types <- unique(mat_temp$CellType)
samples <- unique(mat_temp$Sample)
mat <- matrix(0, nrow = length(samples), ncol = length(cell_types), dimnames = list(samples, cell_types))



for(i in 1:nrow(mat_temp)) {
  sample <- mat_temp[i, "Sample"]
  cell_type <- mat_temp[i, "CellType"]
  proportion <- mat_temp[i, "Proportion"]
  mat[sample, cell_type] <- proportion
}



#pca.results_mag <- princomp(t(mat),cor=F)
pca.results_mag <- prcomp(t(mat), center = TRUE, scale. = FALSE)
#pca.loadings <- loadings(pca.results_mag)
pca.loadings <- pca.results_mag$rotation
totalvar <- (pca.results_mag$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)



###################################
#PCA Plot Cor = T Pattern Based
##################################

#PCA PC1 PC2 COR T


#pca.results <- princomp(t(mat),cor=T)
pca.results <- prcomp(t(mat), center = TRUE, scale. = TRUE)

#pca.loadings <- loadings(pca.results)
pca.loadings <- pca.results$rotation
totalvar <- (pca.results$sdev^2)
variancePer <- round(totalvar/sum(totalvar)*100,1)
variancePer <- variancePer[1:3]
palette("default")
x.range <- range(pca.loadings[,1])
y.range <- range(pca.loadings[,2])
xlab <- paste(c("Principal Component 1 (",variancePer[1],"%)"),collapse="")	
ylab <- paste(c("Principal Component 2 (",variancePer[2],"%)"),collapse="")
plot(pca.loadings[,1],pca.loadings[,2],type='n',xlab=xlab,ylab=ylab,bg="gray")
points(pca.loadings[,1],pca.loadings[,2],lwd=0.5,col=col.2.use,cex=2,pch=shapes.2.use,bg=col.2.use)
text(pca.loadings[,1],pca.loadings[,2],c(rownames(mat)),cex=0.75,col="black",pos = 1, offset = 0.5)



##-----------------------
#Pheatmap Percentage Cluster
##-----------------------
#colnames(mat) <- gsub("_"," ",colnames(mat))
print(pheatmap::pheatmap(t(mat),scale="none",fontsize_row=8,display_numbers=TRUE,number_color="Black"))


##-----------------------
#Pheatmap Correlation Cluster
##-----------------------
correlation_mat<-cor(t(mat))
print(pheatmap::pheatmap(correlation_mat,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="black"))


##-----------------------
#Pheatmap ZScore Cluster
##-----------------------
pattern <- "_HV"
rowkeep <- grep(pattern,rownames(mat))
mat_hv <- mat[rowkeep,]
hv_means<-colMeans(mat_hv)
hv_sd <- colSds(mat_hv)




num_rows <- nrow(mat)
num_cols <- ncol(mat)

standardized_mat <- matrix(NA, nrow = nrow(mat), ncol = ncol(mat))

for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    entry <- mat[i, j]
    s <- match(colnames(mat)[j], colnames(mat_hv))
    print(s)
    standardized_entry <- (entry - hv_means[s]) / hv_sd[s]
    print(standardized_entry)
    standardized_mat[i, j] <- standardized_entry
    
  }
}

rownames(standardized_mat) <- rownames(mat)
colnames(standardized_mat) <- colnames(mat)

zscore_mat<-standardized_mat[, !apply(is.na(standardized_mat), 2, any)]
zscore_final <- zscore_mat
num_rows <- nrow(zscore_final)
num_cols <- ncol(zscore_final)
for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    if (zscore_final[i,j]>=2) {
      zscore_final[i,j]<-1
    }
    else if (zscore_final[i,j]<=-2) {
      zscore_final[i,j]<-(-1)
    }
    else {
      zscore_final[i,j]<-0
    }
  }
}

zscore_mat <-round(zscore_mat, digits=2)
number_colors <- ifelse(zscore_mat >= 2 | zscore_mat <= -2, "white", "black")

pheatmapobj <-pheatmap(t(zscore_final),scale="none",fontsize_row=8,display_numbers=t(zscore_mat),number_color=t(number_colors))
reordered_number_colors <- number_colors[pheatmapobj$tree_col$order, pheatmapobj$tree_row$order]
pheatmap::pheatmap(
  t(zscore_final), 
  scale = "none", 
  fontsize_row = 8, 
  display_numbers = t(zscore_mat), 
  number_color = t(reordered_number_colors), 
  cluster_rows = TRUE, 
  cluster_cols = TRUE
)



saveRDS(other_T_seuratclustering,file="other_T_seuratclustering.rds")

#########3 Alll samples pheatmap################


B_seuratclustering<-readRDS("B_seuratclustering.rds")

library(tidyr)
celltype_percentages_wide <- table(B_seuratclustering@meta.data$cluster_celltype, B_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()
B_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100
print(B_celltype_percentages_wide)


CD4_T_seuratclustering<-readRDS("CD4_T_seuratclustering.rds")


celltype_percentages_wide <- table(CD4_T_seuratclustering@meta.data$cluster_celltype, CD4_T_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()
CD4_T_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100
print(CD4_T_celltype_percentages_wide)


CD8_T_seuratclustering<-readRDS("CD8_T_seuratclustering.rds")


celltype_percentages_wide <- table(CD8_T_seuratclustering@meta.data$cluster_celltype, CD8_T_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()
CD8_T_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100
print(CD8_T_celltype_percentages_wide)


DC_seuratclustering<-readRDS("DC_seuratclustering.rds")


celltype_percentages_wide <- table(DC_seuratclustering@meta.data$cluster_celltype, DC_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()
DC_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100
print(DC_celltype_percentages_wide)


Mono_seuratclustering<-readRDS("Mono_seuratclustering.rds")

library(tidyr)
celltype_percentages_wide <- table(Mono_seuratclustering@meta.data$cluster_celltype, Mono_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()
Mono_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100
print(Mono_celltype_percentages_wide)



NK_seuratclustering<-readRDS("NK_seuratclustering_temp.rds")

library(tidyr)
celltype_percentages_wide <- table(NK_seuratclustering@meta.data$cluster_celltype, NK_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()
NK_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100
print(NK_celltype_percentages_wide)


other_seuratclustering<-readRDS("other_seuratclustering.rds")

library(tidyr)
celltype_percentages_wide <- table(other_seuratclustering@meta.data$cluster_celltype, other_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()
other_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100
print(other_celltype_percentages_wide)

other_T_seuratclustering<-readRDS("other_T_seuratclustering.rds")

celltype_percentages_wide <- table(other_T_seuratclustering@meta.data$cluster_celltype, other_T_seuratclustering@meta.data$orig.ident) %>%
  as.data.frame.matrix()
other_T_celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100
print(other_T_celltype_percentages_wide)



allcelltype<-rbind(B_celltype_percentages_wide,CD4_T_celltype_percentages_wide,CD8_T_celltype_percentages_wide,DC_celltype_percentages_wide,Mono_celltype_percentages_wide,NK_celltype_percentages_wide,other_celltype_percentages_wide,other_T_celltype_percentages_wide)


#colnames(allcelltype) <-c("HV-1","HV-2","PASC-1","PASC-2","PASC-3","PASC-4","PASC-5","PASC-6")

##-----------------------
#Pheatmap Percentage Cluster
##-----------------------
allcelltype[is.na(allcelltype)] = 0
print(pheatmap::pheatmap(allcelltype,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="Black"))

pc_only<- allcelltype[,-c(1,2)]
pc_only <- pc_only[rowSums(pc_only) != 0, ]

scaled<-pheatmap(pc_only,scale="row",fontsize_row=8,display_numbers=TRUE,number_color="Black")

scaled

scaled_matrix <- t(apply(pc_only, 1, function(row) {
  (row - mean(row, na.rm = TRUE)) / sd(row, na.rm = TRUE)
}))

filtered_matrix <- scaled_matrix[apply(scaled_matrix, 1, function(row) {
  any(row >= 2 | row <= -2)
}), ]
pheatmap(filtered_matrix,fontsize_row=8,display_numbers=TRUE,number_color="Black")


filtered_matrix1 <- scaled_matrix[apply(scaled_matrix, 1, function(row) {
  !any(row >= 2 | row <= -2)
}), ]
pheatmap(filtered_matrix1,fontsize_row=8,display_numbers=TRUE,number_color="Black")


set.seed(NULL)
results <- data.frame(
  RowName = rownames(pc_only),  
  PValue = NA,
  Norm =NA
)
library(EnvStats)
for (f in 1:nrow(pc_only)) {
  temp <-rnorm(pc_only[f,])
  print(f)
  t<-t.test(temp)
  results$PValue[f] <- t$p.value
  temp.1<- gofTest(y=temp,x=NULL,"ks")
  results$Norm[f] <- temp.1$p.value
}

results[order(results$PValue), ]



scaled_matrix
set.seed(NULL)
results_scaled <- data.frame(
  RowName = rownames(scaled_matrix),  
  PValue = NA,
  Norm =NA
)
library(EnvStats)
for (f in 1:nrow(scaled_matrix)) {
  temp <-rnorm(scaled_matrix[f,])
  print(f)
  t<-t.test(temp)
  results_scaled$PValue[f] <- t$p.value
  temp.1<- gofTest(y=temp,x=NULL,"ks")
  results_scaled$Norm[f] <- temp.1$p.value
}
results_scaled[order(results_scaled$PValue), ]



##-----------------------
#Pheatmap Correlation Cluster
##-----------------------
correlation_mat<-cor(allcelltype)
print(pheatmap::pheatmap(correlation_mat,scale="none",fontsize_row=8,display_numbers=TRUE,number_color="black"))


##-----------------------
#Pheatmap ZScore Cluster
##-----------------------
allcelltype1<-t(allcelltype)
pattern <- "_HV"
rowkeep <- grep(pattern,rownames(allcelltype1))
mat_hv <- allcelltype1[rowkeep,]

# Convert the numeric data frame to a matrix
mat_hv_num <- as.matrix(mat_hv)

# Preserve the row and column names
rownames(mat_hv_num) <- rownames(mat_hv)
colnames(mat_hv_num) <- colnames(mat_hv)
hv_means<-colMeans(mat_hv)
hv_sd <- colSds(mat_hv)




num_rows <- nrow(allcelltype1)
num_cols <- ncol(allcelltype1)

standardized_mat <- matrix(NA, nrow = nrow(allcelltype1), ncol = ncol(allcelltype1))

for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    entry <- allcelltype1[i, j]
    s <- match(colnames(allcelltype1)[j], colnames(mat_hv))
    print(s)
    standardized_entry <- (entry - hv_means[s]) / hv_sd[s]
    print(standardized_entry)
    standardized_mat[i, j] <- standardized_entry
    
  }
}

rownames(standardized_mat) <- rownames(allcelltype1)
colnames(standardized_mat) <- colnames(allcelltype1)

zscore_mat<-standardized_mat[, !apply(is.na(standardized_mat), 2, any)]
zscore_final <- zscore_mat
num_rows <- nrow(zscore_final)
num_cols <- ncol(zscore_final)
for (i in 1:num_rows) {
  for (j in 1:num_cols) {
    if (zscore_final[i,j]>=2) {
      zscore_final[i,j]<-1
    }
    else if (zscore_final[i,j]<=-2) {
      zscore_final[i,j]<-(-1)
    }
    else {
      zscore_final[i,j]<-0
    }
  }
}

#zscore_final<-zscore_final[, which(colSums(zscore_final) != 0)]
print(pheatmap::pheatmap(t(zscore_final),scale="none",fontsize_row=8,display_numbers=t(zscore_mat),number_color="white"))



zscore_mat <-round(zscore_mat, digits=2)
number_colors <- ifelse(zscore_mat >= 2 | zscore_mat <= -2, "white", "black")

pheatmapobj <-pheatmap(t(zscore_final),scale="none",fontsize_row=8,display_numbers=t(zscore_mat),number_color=t(number_colors))
reordered_number_colors <- number_colors[pheatmapobj$tree_col$order, pheatmapobj$tree_row$order]
pheatmap::pheatmap(
  t(zscore_final), 
  scale = "none", 
  fontsize_row = 8, 
  display_numbers = t(zscore_mat), 
  number_color = t(reordered_number_colors), 
  cluster_rows = TRUE, 
  cluster_cols = TRUE
)



#### drop 
# zscore_final<-zscore_final[, which(colSums(zscore_final) != 0)]
# zscore_mat <- zscore_mat[, apply(zscore_mat, 2, function(col) any(col >= 2 | col <= -2))]
# 
# print(pheatmap::pheatmap(t(zscore_final),scale="none",fontsize_row=8,display_numbers=t(zscore_mat),number_color="white"))
# 
# 
# 
# zscore_mat <-round(zscore_mat, digits=2)
# number_colors <- ifelse(zscore_mat >= 2 | zscore_mat <= -2, "white", "black")
# 
# pheatmapobj <-pheatmap(t(zscore_final),scale="none",fontsize_row=8,display_numbers=t(zscore_mat),number_color=t(number_colors))
# reordered_number_colors <- number_colors[pheatmapobj$tree_col$order, pheatmapobj$tree_row$order]
# pheatmap::pheatmap(
#   t(zscore_final), 
#   scale = "none", 
#   fontsize_row = 8, 
#   display_numbers = t(zscore_mat), 
#   number_color = t(reordered_number_colors), 
#   cluster_rows = TRUE, 
#   cluster_cols = TRUE
# )
# 
# #T-test
# allcelltype1<-t(allcelltype)
# #allcelltype1$Sample <- rownames(allcelltype1)
# #allcelltype1$group <- c("Healthy","Healthy","Post-Covid","Post-Covid","Post-Covid","Post-Covid","Post-Covid","Post-Covid")
# 
# 
# 
# #healthy_samples <- c("YA30_HV", "YA38_HV")
# 
# # Create a list to store Wilcoxon test results
# wilcox_results <- list()
# #allcelltype1 <- allcelltype1[,-c(72:73)]
# # Loop through each cell type column
# for(cell_type in colnames(allcelltype1)) {
#   
#   # Perform the Wilcoxon test
#   test_result <- wilcox.test(allcelltype1[c(1:2),cell_type], allcelltype1[c(3:8),cell_type])
#   
#   # Store the test result (p-value) in the results list
#   wilcox_results[[cell_type]] <- test_result$p.value
# }
# 
# # View the p-values for each cell type
# wilcox_results
# 
# allcelltype$wilcox <- wilcox_results
# 
# allcelltype_numeric <- data.frame(lapply(allcelltype, function(x) as.numeric(as.character(x))))
# allcelltype_numeric <- round(allcelltype_numeric, digits=2)
# rownames(allcelltype_numeric)<-rownames(allcelltype)
# 
# allcelltype_numeric



################# DGE TESTING ###################################


merged_obj <- merge(B_seuratclustering, y = CD4_T_seuratclustering)
merged_obj <- merge(merged_obj, y = CD8_T_seuratclustering)
merged_obj <- merge(merged_obj, y = DC_seuratclustering)
merged_obj <- merge(merged_obj, y = Mono_seuratclustering)
merged_obj <- merge(merged_obj, y = NK_seuratclustering)
merged_obj <- merge(merged_obj, y = other_seuratclustering)
merged_obj <- merge(merged_obj, y = other_T_seuratclustering)
merged_obj<- JoinLayers(merged_obj, overwrite = TRUE)

merged_obj@meta.data$cluster_celltype1 <- gsub(" ", "-", merged_obj@meta.data$cluster_celltype)
merged_obj@meta.data$cluster_celltype1 <- gsub("_", "-", merged_obj@meta.data$cluster_celltype)



###### Table of all #############
library(tidyr)

celltype_percentages_wide <- table(merged_obj@meta.data$cluster_celltype, merged_obj@meta.data$orig.ident) %>%
  as.data.frame.matrix()

celltype_percentages_wide <- sweep(celltype_percentages_wide, 2, colSums(celltype_percentages_wide), FUN = "/") * 100

print(celltype_percentages_wide)




library(Seurat)
library(openxlsx)

Idents(B_seuratclustering) <- B_seuratclustering@meta.data$cluster_celltype
B_seuratclustering@meta.data$cluster_celltype1 <- gsub(" ","_",B_seuratclustering@meta.data$cluster_celltype)
cellnames <- rownames(table(B_seuratclustering@meta.data$cluster_celltype1))

for (i in 1:length(cellnames)) {
  tryCatch({
    
    temp1 <- B_seuratclustering[, B_seuratclustering@meta.data$cluster_celltype1 == cellnames[i]]
    Idents(temp1) <- temp1@meta.data$class
    print(i)
    filename <- paste0("PC.vs.hv.de.genes.B_seuratclustering_celltype.", cellnames[i])
    assign(filename, FindMarkers(temp1, test.use="LR" , ident.1 = 'PC', ident.2 = 'HV'))
    print(filename)
  }, error = function(e) {
    cat("Error occurred for celltype", cellnames[i], ":", conditionMessage(e), "\n")
    
  })
}


for (i in 1:length(cellnames)) {
  tryCatch({
    filename <- paste0("PC.vs.hv.de.genes.B_seuratclustering_celltype.",cellnames[i], ".xlsx")
    data <- get(paste0("PC.vs.hv.de.genes.B_seuratclustering_celltype.",cellnames[i]))
    data <- cbind(Genes=rownames(data), data)
    write.xlsx(data, file = filename, sheetName = "Results", colnames = TRUE, rownames = TRUE)
    print(paste("File", filename, "created."))
  }, error = function(e) {
    cat("Error occurred for cluster", i, ":", conditionMessage(e), "\n")
  })
}


Idents(CD4_T_seuratclustering) <- CD4_T_seuratclustering@meta.data$cluster_celltype
CD4_T_seuratclustering@meta.data$cluster_celltype1 <- gsub(" ","_",CD4_T_seuratclustering@meta.data$cluster_celltype)
cellnames1 <- rownames(table(CD4_T_seuratclustering@meta.data$cluster_celltype1))
#cellnames1 <- gsub(" ", "_", cellnames)
for (i in 1:length(cellnames1)) {
  tryCatch({
    
    temp1 <- CD4_T_seuratclustering[, CD4_T_seuratclustering@meta.data$cluster_celltype1 == cellnames1[i]]
    Idents(temp1) <- temp1@meta.data$class
    print(i)
    filename <- paste0("PC.vs.hv.de.genes.CD4_T_seuratclustering_celltype.", cellnames1[i])
    assign(filename, FindMarkers(temp1, test.use="LR" , ident.1 = 'PC', ident.2 = 'HV'))
    print(filename)
  }, error = function(e) {
    cat("Error occurred for celltype", cellnames1[i], ":", conditionMessage(e), "\n")
  })
}


for (i in 1:length(cellnames1)) {
  tryCatch({
    filename <- paste0("PC.vs.hv.de.genes.CD4_T_seuratclustering_celltype.",cellnames1[i], ".xlsx")
    data <- get(paste0("PC.vs.hv.de.genes.CD4_T_seuratclustering_celltype.",cellnames1[i]))
    data <- cbind(Genes=rownames(data), data)
    write.xlsx(data, file = filename, sheetName = "Results", colnames = TRUE, rownames = TRUE)
    print(paste("File", filename, "created."))
  }, error = function(e) {
    cat("Error occurred for cluster", i, ":", conditionMessage(e), "\n")
  })
}


Idents(CD8_T_seuratclustering) <- CD8_T_seuratclustering@meta.data$cluster_celltype
CD8_T_seuratclustering@meta.data$cluster_celltype1 <- gsub(" ","_",CD8_T_seuratclustering@meta.data$cluster_celltype)
cellnames1 <- rownames(table(CD8_T_seuratclustering@meta.data$cluster_celltype1))
#cellnames1 <- gsub(" ", "_", cellnames)
for (i in 1:length(cellnames1)) {
  tryCatch({
    
    temp1 <- CD8_T_seuratclustering[, CD8_T_seuratclustering@meta.data$cluster_celltype1 == cellnames1[i]]
    Idents(temp1) <- temp1@meta.data$class
    print(i)
    filename <- paste0("PC.vs.hv.de.genes.CD8_T_seuratclustering_celltype.", cellnames1[i])
    assign(filename, FindMarkers(temp1, test.use="LR" , ident.1 = 'PC', ident.2 = 'HV'))
    print(filename)
  }, error = function(e) {
    cat("Error occurred for celltype", cellnames1[i], ":", conditionMessage(e), "\n")
  })
}


for (i in 1:length(cellnames1)) {
  tryCatch({
    filename <- paste0("PC.vs.hv.de.genes.CD8_T_seuratclustering_celltype.",cellnames1[i], ".xlsx")
    data <- get(paste0("PC.vs.hv.de.genes.CD8_T_seuratclustering_celltype.",cellnames1[i]))
    data <- cbind(Genes=rownames(data), data)
    write.xlsx(data, file = filename, sheetName = "Results", colnames = TRUE, rownames = TRUE)
    print(paste("File", filename, "created."))
  }, error = function(e) {
    cat("Error occurred for cluster", i, ":", conditionMessage(e), "\n")
    # You can add code here to handle the error, or simply skip it
  })
}


Idents(DC_seuratclustering) <- DC_seuratclustering@meta.data$cluster_celltype
DC_seuratclustering@meta.data$cluster_celltype1 <- gsub(" ","_",DC_seuratclustering@meta.data$cluster_celltype)
cellnames1 <- rownames(table(DC_seuratclustering@meta.data$cluster_celltype1))
#cellnames1 <- gsub(" ", "_", cellnames)
for (i in 1:length(cellnames1)) {
  tryCatch({
    
    temp1 <- DC_seuratclustering[, DC_seuratclustering@meta.data$cluster_celltype1 == cellnames1[i]]
    Idents(temp1) <- temp1@meta.data$class
    print(i)
    filename <- paste0("PC.vs.hv.de.genes.DC_seuratclustering_celltype.", cellnames1[i])
    assign(filename, FindMarkers(temp1, test.use="LR" , ident.1 = 'PC', ident.2 = 'HV'))
    print(filename)
  }, error = function(e) {
    cat("Error occurred for celltype", cellnames1[i], ":", conditionMessage(e), "\n")
  })
}


for (i in 1:length(cellnames1)) {
  tryCatch({
    filename <- paste0("PC.vs.hv.de.genes.DC_seuratclustering_celltype.",cellnames1[i], ".xlsx")
    data <- get(paste0("PC.vs.hv.de.genes.DC_seuratclustering_celltype.",cellnames1[i]))
    data <- cbind(Genes=rownames(data), data)
    write.xlsx(data, file = filename, sheetName = "Results", colnames = TRUE, rownames = TRUE)
    print(paste("File", filename, "created."))
  }, error = function(e) {
    cat("Error occurred for cluster", i, ":", conditionMessage(e), "\n")
  })
}


Idents(Mono_seuratclustering) <- Mono_seuratclustering@meta.data$cluster_celltype
Mono_seuratclustering@meta.data$cluster_celltype1 <- gsub(" ","_",Mono_seuratclustering@meta.data$cluster_celltype)
cellnames1 <- rownames(table(Mono_seuratclustering@meta.data$cluster_celltype1))
#cellnames1 <- gsub(" ", "_", cellnames)
for (i in 1:length(cellnames1)) {
  tryCatch({
    
    temp1 <- Mono_seuratclustering[, Mono_seuratclustering@meta.data$cluster_celltype1 == cellnames1[i]]
    Idents(temp1) <- temp1@meta.data$class
    print(i)
    filename <- paste0("PC.vs.hv.de.genes.Mono_seuratclustering_celltype.", cellnames1[i])
    assign(filename, FindMarkers(temp1, test.use="LR" , ident.1 = 'PC', ident.2 = 'HV'))
    print(filename)
  }, error = function(e) {
    cat("Error occurred for celltype", cellnames1[i], ":", conditionMessage(e), "\n")
  })
}


for (i in 1:length(cellnames1)) {
  tryCatch({
    filename <- paste0("PC.vs.hv.de.genes.Mono_seuratclustering_celltype.",cellnames1[i], ".xlsx")
    data <- get(paste0("PC.vs.hv.de.genes.Mono_seuratclustering_celltype.",cellnames1[i]))
    data <- cbind(Genes=rownames(data), data)
    write.xlsx(data, file = filename, sheetName = "Results", colnames = TRUE, rownames = TRUE)
    print(paste("File", filename, "created."))
  }, error = function(e) {
    cat("Error occurred for cluster", i, ":", conditionMessage(e), "\n")
  })
}



Idents(NK_seuratclustering) <- NK_seuratclustering@meta.data$cluster_celltype
NK_seuratclustering@meta.data$cluster_celltype1 <- gsub(" ","_",NK_seuratclustering@meta.data$cluster_celltype)
cellnames1 <- rownames(table(NK_seuratclustering@meta.data$cluster_celltype1))
#cellnames1 <- gsub(" ", "_", cellnames)
for (i in 1:length(cellnames1)) {
  tryCatch({
    
    temp1 <- NK_seuratclustering[, NK_seuratclustering@meta.data$cluster_celltype1 == cellnames1[i]]
    Idents(temp1) <- temp1@meta.data$class
    print(i)
    filename <- paste0("PC.vs.hv.de.genes.NK_seuratclustering_celltype.", cellnames1[i])
    assign(filename, FindMarkers(temp1, test.use="LR" , ident.1 = 'PC', ident.2 = 'HV'))
    print(filename)
  }, error = function(e) {
    cat("Error occurred for celltype", cellnames1[i], ":", conditionMessage(e), "\n")
  })
}


for (i in 1:length(cellnames1)) {
  tryCatch({
    filename <- paste0("PC.vs.hv.de.genes.NK_seuratclustering_celltype.",cellnames1[i], ".xlsx")
    data <- get(paste0("PC.vs.hv.de.genes.NK_seuratclustering_celltype.",cellnames1[i]))
    data <- cbind(Genes=rownames(data), data)
    write.xlsx(data, file = filename, sheetName = "Results", colnames = TRUE, rownames = TRUE)
    print(paste("File", filename, "created."))
  }, error = function(e) {
    cat("Error occurred for cluster", i, ":", conditionMessage(e), "\n")
  })
}


Idents(other_seuratclustering) <- other_seuratclustering@meta.data$cluster_celltype
other_seuratclustering@meta.data$cluster_celltype1 <- gsub(" ","_",other_seuratclustering@meta.data$cluster_celltype)
cellnames1 <- rownames(table(other_seuratclustering@meta.data$cluster_celltype1))
#cellnames1 <- gsub(" ", "_", cellnames)
for (i in 1:length(cellnames1)) {
  tryCatch({
    
    temp1 <- other_seuratclustering[, other_seuratclustering@meta.data$cluster_celltype1 == cellnames1[i]]
    Idents(temp1) <- temp1@meta.data$class
    print(i)
    filename <- paste0("PC.vs.hv.de.genes.other_seuratclustering_celltype.", cellnames1[i])
    assign(filename, FindMarkers(temp1, test.use="LR" , ident.1 = 'PC', ident.2 = 'HV'))
    print(filename)
  }, error = function(e) {
    cat("Error occurred for celltype", cellnames1[i], ":", conditionMessage(e), "\n")
  })
}


for (i in 1:length(cellnames1)) {
  tryCatch({
    filename <- paste0("PC.vs.hv.de.genes.other_seuratclustering_celltype.",cellnames1[i], ".xlsx")
    data <- get(paste0("PC.vs.hv.de.genes.other_seuratclustering_celltype.",cellnames1[i]))
    data <- cbind(Genes=rownames(data), data)
    write.xlsx(data, file = filename, sheetName = "Results", colnames = TRUE, rownames = TRUE)
    print(paste("File", filename, "created."))
  }, error = function(e) {
    cat("Error occurred for cluster", i, ":", conditionMessage(e), "\n")
  })
}

Idents(other_T_seuratclustering) <- other_T_seuratclustering@meta.data$cluster_celltype
other_T_seuratclustering@meta.data$cluster_celltype1 <- gsub(" ","_",other_T_seuratclustering@meta.data$cluster_celltype)
cellnames1 <- rownames(table(other_T_seuratclustering@meta.data$cluster_celltype1))
#cellnames1 <- gsub(" ", "_", cellnames)
for (i in 1:length(cellnames1)) {
  tryCatch({
    
    temp1 <- other_T_seuratclustering[, other_T_seuratclustering@meta.data$cluster_celltype1 == cellnames1[i]]
    Idents(temp1) <- temp1@meta.data$class
    print(i)
    filename <- paste0("PC.vs.hv.de.genes.other_T_seuratclustering_celltype.", cellnames1[i])
    assign(filename, FindMarkers(temp1, test.use="LR" , ident.1 = 'PC', ident.2 = 'HV'))
    print(filename)
  }, error = function(e) {
    cat("Error occurred for celltype", cellnames1[i], ":", conditionMessage(e), "\n")
  })
}


for (i in 1:length(cellnames1)) {
  tryCatch({
    filename <- paste0("PC.vs.hv.de.genes.other_T_seuratclustering_celltype.",cellnames1[i], ".xlsx")
    data <- get(paste0("PC.vs.hv.de.genes.other_T_seuratclustering_celltype.",cellnames1[i]))
    data <- cbind(Genes=rownames(data), data)
    write.xlsx(data, file = filename, sheetName = "Results", colnames = TRUE, rownames = TRUE)
    print(paste("File", filename, "created."))
  }, error = function(e) {
    cat("Error occurred for cluster", i, ":", conditionMessage(e), "\n")
  })
}


#######master table
base <- "PC.vs.hv.de.genes.*seuratclustering_celltype."
cellnames<-unique(merged_obj@meta.data$cluster_celltype)
cellnames <- gsub(" ","_",cellnames)
cellnames <- gsub("-","_",cellnames)
#cellnames<-gsub("_::_","_",cellnames)
mastertable <- data.frame(Cluster = character(),
                          NumDEG_FindMarkers = numeric(),
                          PercentDEG_FindMarkers = numeric(),
                          stringsAsFactors = FALSE)
for (f in cellnames) {
  
  
  tryCatch({
    files <- list.files(pattern = paste0(base, f, ".xlsx"))
    csv <- read.xlsx(files)
    
    res_fil <- csv %>%
      dplyr::filter(p_val_adj <= 0.05, abs(avg_log2FC) >= 1) %>% 
      dplyr::arrange(p_val_adj)
    
    csv.row <- nrow(csv)
    res_fil.row <- nrow(res_fil)
    perc.fm <- (res_fil.row/csv.row)*100
    print(perc.fm)
    mastertable <- rbind(mastertable, data.frame(Cluster = f,
                                                 Num_DEG_FindMarkers = res_fil.row,
                                                 Percent_DEG_FindMarkers = perc.fm))
  },error=function(e){})
  
}

combined_table_fm <- mastertable[rev(order(mastertable$Percent_DEG_FindMarkers)), ]
kable(combined_table_fm)

#---------------------------------------------------------------------

############findmarkers


#-------------------------------------------------------------------------
Idents(merged_obj) <- "cluster_celltype1"
temp <- subset(merged_obj, idents = "2 :: CD4 TCM-3")
fm_m<- read.xlsx("PC.vs.hv.de.genes.CD4_T_seuratclustering_celltype.2_::_CD4_TCM_3.xlsx")

fm_m$fc_p_p <- fm_m$avg_log2FC * -log(fm_m$p_val_adj)
fm_m<-fm_m[!duplicated(fm_m),]
fm_m<-subset(fm_m,fm_m$p_val_adj <=0.05)
fm_m <- fm_m[order(fm_m$fc_p_p), ]
fm_m<-fm_m[1:4,]
fm_m<- c(fm_m$Genes)
fm_m <- gsub(" ",",",fm_m)
VlnPlot(temp, features = fm_m, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)




fm_m<- read.xlsx("PC.vs.hv.de.genes.CD4_T_seuratclustering_celltype.2_::_CD4_TCM_3.xlsx")
fm_m$fc_p_p <- fm_m$avg_log2FC * -log(fm_m$p_val_adj) 
fm_m<-fm_m[!duplicated(fm_m),]
fm_m<-subset(fm_m,fm_m$p_val_adj <=0.05)
fm_m <- fm_m[rev(order(fm_m$fc_p_p)), ]
fm_m<-fm_m[1:4,]
fm_m<- c(fm_m$Genes)
fm_m <- gsub(" ",",",fm_m)
VlnPlot(temp, features = fm_m, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)


temp1 <-read.xlsx("PC.vs.hv.de.genes.CD4_T_seuratclustering_celltype.2_::_CD4_TCM_3.xlsx")
temp1$gene <- rownames(temp1)
temp1$fc_p_p <- temp1$avg_log2FC * -log(temp1$p_val_adj) 
temp1$`-log(p)` <- (-log(temp1$p_val_adj))
temp1<-temp1[!duplicated(temp1),]
temp1$color <- with(temp1, ifelse(avg_log2FC > 0.58 & -log(p_val_adj) > -log(0.05), "Up", 
                                  ifelse(avg_log2FC < -0.58 & -log(p_val_adj) > -log(0.05), "Down", "No")))

ggplot(data=temp1, aes(x=avg_log2FC,y=`-log(p)`,col= color))+
  geom_vline(xintercept = c(-0.58, 0.58), col = "gray", linetype = 'dashed') +
  geom_hline(yintercept = -log(0.05), col = "gray", linetype = 'dashed') + 
  geom_point()+
  scale_color_manual(values = c("red","black", "green")) +
  labs(title="PC vs HV : 2 :: CD4_TCM_3", x="avg_log2FC", y="-(log(p_val_adj))")

#--------------------------------------------
#enrichR 
#-------------------------------------------
library(stringr)
library(enrichR)
library(ggplot2)
library(gplots)
library(rgl)
library(stats)

#make table
csv <- read.xlsx("PC.vs.hv.de.genes.CD4_T_seuratclustering_celltype.2_::_CD4_TCM_3.xlsx")
filtered <- csv %>%
  dplyr::filter(p_val_adj <= 0.05, abs(avg_log2FC) >= 0.58) %>% 
  dplyr::arrange(p_val_adj)

dbs <- c("GO_Biological_Process_2023",                        
         "GO_Cellular_Component_2023",                        
         "GO_Molecular_Function_2023",                        
         "BioCarta_2016",
         "KEGG_2021_Human",                                   
         "WikiPathway_2023_Human",
         "Reactome_2022")   

enriched <- enrichr(filtered$Genes, dbs)
plotEnrich(enriched[[7]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "Reactome 2022 2_::_CD4_TCM_3")
plotEnrich(enriched[[5]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "KEGG 2_::_CD4_TCM_3")
plotEnrich(enriched[[6]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "WikiPathway 2_::_CD4_TCM_3")
plotEnrich(enriched[[3]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "GO_Molecular_Function_2023 2_::_CD4_TCM_3")



#---------------------------------------------------------------------

############findmarkers


#-------------------------------------------------------------------------
Idents(merged_obj) <- "cluster_celltype1"
temp <- subset(merged_obj, idents = "0 :: CD8 TEM-1")
fm_m<- read.xlsx("PC.vs.hv.de.genes.CD8_T_seuratclustering_celltype.0_::_CD8_TEM_1.xlsx")

fm_m$fc_p_p <- fm_m$avg_log2FC * -log(fm_m$p_val_adj)
fm_m<-fm_m[!duplicated(fm_m),]
fm_m<-subset(fm_m,fm_m$p_val_adj <=0.05)
fm_m <- fm_m[order(fm_m$fc_p_p), ]
fm_m<-fm_m[1:4,]
fm_m<- c(fm_m$Genes)
fm_m <- gsub(" ",",",fm_m)
VlnPlot(temp, features = fm_m, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)




fm_m<- read.xlsx("PC.vs.hv.de.genes.CD8_T_seuratclustering_celltype.0_::_CD8_TEM_1.xlsx")
fm_m$fc_p_p <- fm_m$avg_log2FC * -log(fm_m$p_val_adj) 
fm_m<-fm_m[!duplicated(fm_m),]
fm_m<-subset(fm_m,fm_m$p_val_adj <=0.05)
fm_m <- fm_m[rev(order(fm_m$fc_p_p)), ]
fm_m<-fm_m[1:4,]
fm_m<- c(fm_m$Genes)
fm_m <- gsub(" ",",",fm_m)
VlnPlot(temp, features = fm_m, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)


temp1 <-read.xlsx("PC.vs.hv.de.genes.CD8_T_seuratclustering_celltype.0_::_CD8_TEM_1.xlsx")
temp1$gene <- rownames(temp1)
temp1$fc_p_p <- temp1$avg_log2FC * -log(temp1$p_val_adj) 
temp1$`-log(p)` <- (-log(temp1$p_val_adj))
temp1<-temp1[!duplicated(temp1),]
temp1$color <- with(temp1, ifelse(avg_log2FC > 0.58 & -log(p_val_adj) > -log(0.05), "Up", 
                                  ifelse(avg_log2FC < -0.58 & -log(p_val_adj) > -log(0.05), "Down", "No")))

ggplot(data=temp1, aes(x=avg_log2FC,y=`-log(p)`,col= color))+
  geom_vline(xintercept = c(-0.58, 0.58), col = "gray", linetype = 'dashed') +
  geom_hline(yintercept = -log(0.05), col = "gray", linetype = 'dashed') + 
  geom_point()+
  scale_color_manual(values = c("red","black", "green")) +
  labs(title="PC vs HV : 0 :: CD8 TEM_1", x="avg_log2FC", y="-(log(p_val_adj))")


#--------------------------------------------
#enrichR 
#-------------------------------------------
library(stringr)
library(enrichR)
library(ggplot2)
library(gplots)
library(rgl)
library(stats)

#make table
csv <- read.xlsx("PC.vs.hv.de.genes.CD8_T_seuratclustering_celltype.0_::_CD8_TEM_1.xlsx")
filtered <- csv %>%
  dplyr::filter(p_val_adj <= 0.05, abs(avg_log2FC) >= 0.58) %>% 
  dplyr::arrange(p_val_adj)

dbs <- c("GO_Biological_Process_2023",                        
         "GO_Cellular_Component_2023",                        
         "GO_Molecular_Function_2023",                        
         "BioCarta_2016",
         "KEGG_2021_Human",                                   
         "WikiPathway_2023_Human",
         "Reactome_2022")   

enriched <- enrichr(filtered$Genes, dbs)
plotEnrich(enriched[[7]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "Reactome 2022 0_::_CD8_TEM_1")
plotEnrich(enriched[[5]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "KEGG 0_::_CD8_TEM_1")
plotEnrich(enriched[[6]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "WikiPathway 00_::_CD8_TEM_1")
plotEnrich(enriched[[3]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "GO_Molecular_Function_2023 0_::_CD8_TEM_1")




#---------------------------------------------------------------------

############findmarkers


#-------------------------------------------------------------------------
Idents(merged_obj) <- "cluster_celltype1"
temp <- subset(merged_obj, idents = "0 :: dnT-2")
fm_m<- read.xlsx("PC.vs.hv.de.genes.other_T_seuratclustering_celltype.0_::_dnT_2.xlsx")

fm_m$fc_p_p <- fm_m$avg_log2FC * -log(fm_m$p_val_adj)
fm_m<-fm_m[!duplicated(fm_m),]
fm_m<-subset(fm_m,fm_m$p_val_adj <=0.05)
fm_m <- fm_m[order(fm_m$fc_p_p), ]
fm_m<-fm_m[1:4,]
fm_m<- c(fm_m$Genes)
fm_m <- gsub(" ",",",fm_m)
VlnPlot(temp, features = fm_m, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)




fm_m<- read.xlsx("PC.vs.hv.de.genes.other_T_seuratclustering_celltype.0_::_dnT_2.xlsx")
fm_m$fc_p_p <- fm_m$avg_log2FC * -log(fm_m$p_val_adj) 
fm_m<-fm_m[!duplicated(fm_m),]
fm_m<-subset(fm_m,fm_m$p_val_adj <=0.05)
fm_m <- fm_m[rev(order(fm_m$fc_p_p)), ]
fm_m<-fm_m[1:4,]
fm_m<- c(fm_m$Genes)
fm_m <- gsub(" ",",",fm_m)
VlnPlot(temp, features = fm_m, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)


temp1 <-read.xlsx("PC.vs.hv.de.genes.other_T_seuratclustering_celltype.0_::_dnT_2.xlsx")
temp1$gene <- rownames(temp1)
temp1$fc_p_p <- temp1$avg_log2FC * -log(temp1$p_val_adj) 
temp1$`-log(p)` <- (-log(temp1$p_val_adj))
temp1<-temp1[!duplicated(temp1),]
temp1$color <- with(temp1, ifelse(avg_log2FC > 0.58 & -log(p_val_adj) > -log(0.05), "Up", 
                                  ifelse(avg_log2FC < -0.58 & -log(p_val_adj) > -log(0.05), "Down", "No")))

ggplot(data=temp1, aes(x=avg_log2FC,y=`-log(p)`,col= color))+
  geom_vline(xintercept = c(-0.58, 0.58), col = "gray", linetype = 'dashed') +
  geom_hline(yintercept = -log(0.05), col = "gray", linetype = 'dashed') + 
  geom_point()+
  scale_color_manual(values = c("red","black", "green")) +
  labs(title="PC vs HV : 0 :: dnT 2", x="avg_log2FC", y="-(log(p_val_adj))")

#--------------------------------------------
#enrichR 
#-------------------------------------------
library(stringr)
library(enrichR)
library(ggplot2)
library(gplots)
library(rgl)
library(stats)

#make table
csv <- read.xlsx("PC.vs.hv.de.genes.other_T_seuratclustering_celltype.0_::_dnT_2.xlsx")
filtered <- csv %>%
  dplyr::filter(p_val_adj <= 0.05, abs(avg_log2FC) >= 0.58) %>% 
  dplyr::arrange(p_val_adj)

dbs <- c("GO_Biological_Process_2023",                        
         "GO_Cellular_Component_2023",                        
         "GO_Molecular_Function_2023",                        
         "BioCarta_2016",
         "KEGG_2021_Human",                                   
         "WikiPathway_2023_Human",
         "Reactome_2022")   

enriched <- enrichr(filtered$Genes, dbs)
plotEnrich(enriched[[7]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "Reactome 2022 0_::_dnT_2")
plotEnrich(enriched[[5]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "KEGG 0_::_dnT_2")
plotEnrich(enriched[[6]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "WikiPathway 0_::_dnT_2")
plotEnrich(enriched[[3]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "GO_Molecular_Function_2023 0_::_dnT_2")



#---------------------------------------------------------------------

############findmarkers


#-------------------------------------------------------------------------
Idents(merged_obj) <- "cluster_celltype1"
temp <- subset(merged_obj, idents = "0 :: CD16 Mono")
fm_m<- read.xlsx("PC.vs.hv.de.genes.Mono_seuratclustering_celltype.0_::_CD16_Mono.xlsx")

fm_m$fc_p_p <- fm_m$avg_log2FC * -log(fm_m$p_val_adj)
fm_m<-fm_m[!duplicated(fm_m),]
fm_m<-subset(fm_m,fm_m$p_val_adj <=0.05)
fm_m <- fm_m[order(fm_m$fc_p_p), ]
fm_m<-fm_m[1:4,]
fm_m<- c(fm_m$Genes)
fm_m <- gsub(" ",",",fm_m)
VlnPlot(temp, features = fm_m, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)




fm_m<- read.xlsx("PC.vs.hv.de.genes.Mono_seuratclustering_celltype.0_::_CD16_Mono.xlsx")
fm_m$fc_p_p <- fm_m$avg_log2FC * -log(fm_m$p_val_adj) 
fm_m<-fm_m[!duplicated(fm_m),]
fm_m<-subset(fm_m,fm_m$p_val_adj <=0.05)
fm_m <- fm_m[rev(order(fm_m$fc_p_p)), ]
fm_m<-fm_m[1:4,]
fm_m<- c(fm_m$Genes)
fm_m <- gsub(" ",",",fm_m)
VlnPlot(temp, features = fm_m, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)


temp1 <-read.xlsx("PC.vs.hv.de.genes.Mono_seuratclustering_celltype.0_::_CD16_Mono.xlsx")
temp1$gene <- rownames(temp1)
temp1$fc_p_p <- temp1$avg_log2FC * -log(temp1$p_val_adj) 
temp1$`-log(p)` <- (-log(temp1$p_val_adj))
temp1<-temp1[!duplicated(temp1),]
temp1$color <- with(temp1, ifelse(avg_log2FC > 0.58 & -log(p_val_adj) > -log(0.05), "Up", 
                                  ifelse(avg_log2FC < -0.58 & -log(p_val_adj) > -log(0.05), "Down", "No")))

ggplot(data=temp1, aes(x=avg_log2FC,y=`-log(p)`,col= color))+
  geom_vline(xintercept = c(-0.58, 0.58), col = "gray", linetype = 'dashed') +
  geom_hline(yintercept = -log(0.05), col = "gray", linetype = 'dashed') + 
  geom_point()+
  scale_color_manual(values = c("red","black", "green")) +
  labs(title="PC vs HV : 0 :: CD16 Mono", x="avg_log2FC", y="-(log(p_val_adj))")


#--------------------------------------------
#enrichR 
#-------------------------------------------
library(stringr)
library(enrichR)
library(ggplot2)
library(gplots)
library(rgl)
library(stats)

#make table
csv <- read.xlsx("PC.vs.hv.de.genes.Mono_seuratclustering_celltype.0_::_CD16_Mono.xlsx")
filtered <- csv %>%
  dplyr::filter(p_val_adj <= 0.05, abs(avg_log2FC) >= 0.58) %>% 
  dplyr::arrange(p_val_adj)

dbs <- c("GO_Biological_Process_2023",                        
         "GO_Cellular_Component_2023",                        
         "GO_Molecular_Function_2023",                        
         "BioCarta_2016",
         "KEGG_2021_Human",                                   
         "WikiPathway_2023_Human",
         "Reactome_2022")   

enriched <- enrichr(filtered$Genes, dbs)


plotEnrich(enriched[[7]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "Reactome 2022 0_::_CD16_Mono")

plotEnrich(enriched[[5]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "KEGG 0_::_CD16_Mono")

plotEnrich(enriched[[6]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "WikiPathway 0_::_CD16_Mono")

plotEnrich(enriched[[3]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "GO_Molecular_Function_2023 0_::_CD16_Mono")



#---------------------------------------------------------------------

############findmarkers


#-------------------------------------------------------------------------
Idents(merged_obj) <- "cluster_celltype1"
temp <- subset(merged_obj, idents = "7 :: Treg Memory")
fm_m<- read.xlsx("PC.vs.hv.de.genes.CD4_T_seuratclustering_celltype.7_::_Treg_Memory.xlsx")

fm_m$fc_p_p <- fm_m$avg_log2FC * -log(fm_m$p_val_adj)
fm_m<-fm_m[!duplicated(fm_m),]
fm_m<-subset(fm_m,fm_m$p_val_adj <=0.05)
fm_m <- fm_m[order(fm_m$fc_p_p), ]
fm_m<-fm_m[1:4,]
fm_m<- c(fm_m$Genes)
fm_m <- gsub(" ",",",fm_m)
VlnPlot(temp, features = fm_m, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)




fm_m<- read.xlsx("PC.vs.hv.de.genes.CD4_T_seuratclustering_celltype.7_::_Treg_Memory.xlsx")
fm_m$fc_p_p <- fm_m$avg_log2FC * -log(fm_m$p_val_adj) 
fm_m<-fm_m[!duplicated(fm_m),]
fm_m<-subset(fm_m,fm_m$p_val_adj <=0.05)
fm_m <- fm_m[rev(order(fm_m$fc_p_p)), ]
fm_m<-fm_m[1:4,]
fm_m<- c(fm_m$Genes)
fm_m <- gsub(" ",",",fm_m)
VlnPlot(temp, features = fm_m, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)


temp1 <-read.xlsx("PC.vs.hv.de.genes.CD4_T_seuratclustering_celltype.7_::_Treg_Memory.xlsx")
temp1$gene <- rownames(temp1)
temp1$fc_p_p <- temp1$avg_log2FC * -log(temp1$p_val_adj) 
temp1$`-log(p)` <- (-log(temp1$p_val_adj))
temp1<-temp1[!duplicated(temp1),]
temp1$color <- with(temp1, ifelse(avg_log2FC > 0.58 & -log(p_val_adj) > -log(0.05), "Up", 
                                  ifelse(avg_log2FC < -0.58 & -log(p_val_adj) > -log(0.05), "Down", "No")))

ggplot(data=temp1, aes(x=avg_log2FC,y=`-log(p)`,col= color))+
  geom_vline(xintercept = c(-0.58, 0.58), col = "gray", linetype = 'dashed') +
  geom_hline(yintercept = -log(0.05), col = "gray", linetype = 'dashed') + 
  geom_point()+
  scale_color_manual(values = c("red","black", "green")) +
  labs(title="PC vs HV : 7 :: Treg Memory", x="avg_log2FC", y="-(log(p_val_adj))")

#--------------------------------------------
#enrichR 
#-------------------------------------------
library(stringr)
library(enrichR)
library(ggplot2)
library(gplots)
library(rgl)
library(stats)

#make table
csv <- read.xlsx("PC.vs.hv.de.genes.CD4_T_seuratclustering_celltype.7_::_Treg_Memory.xlsx")
filtered <- csv %>%
  dplyr::filter(p_val_adj <= 0.05, abs(avg_log2FC) >= 0.58) %>% 
  dplyr::arrange(p_val_adj)

dbs <- c("GO_Biological_Process_2023",                        
         "GO_Cellular_Component_2023",                        
         "GO_Molecular_Function_2023",                        
         "BioCarta_2016",
         "KEGG_2021_Human",                                   
         "WikiPathway_2023_Human",
         "Reactome_2022")   

enriched <- enrichr(filtered$Genes, dbs)


plotEnrich(enriched[[7]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "Reactome 2022 7 :: Treg_Memory")

plotEnrich(enriched[[5]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "KEGG 7 :: Treg_Memory")

plotEnrich(enriched[[6]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "WikiPathway 7 :: Treg_Memory")

plotEnrich(enriched[[3]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "GO_Molecular_Function_2023 7 :: Treg_Memory")






#---------------------------------------------------------------------

############findmarkers


#-------------------------------------------------------------------------
Idents(merged_obj) <- "cluster_celltype1"
temp <- subset(merged_obj, idents = "3 :: NK-CD56bright")
fm_m<- read.xlsx("PC.vs.hv.de.genes.NK_seuratclustering_celltype.3_::_NK_CD56bright.xlsx")

fm_m$fc_p_p <- fm_m$avg_log2FC * -log(fm_m$p_val_adj)
fm_m<-fm_m[!duplicated(fm_m),]
fm_m<-subset(fm_m,fm_m$p_val_adj <=0.05)
fm_m <- fm_m[order(fm_m$fc_p_p), ]
fm_m<-fm_m[1:4,]
fm_m<- c(fm_m$Genes)
fm_m <- gsub(" ",",",fm_m)
VlnPlot(temp, features = fm_m, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)




fm_m<- read.xlsx("PC.vs.hv.de.genes.NK_seuratclustering_celltype.3_::_NK_CD56bright.xlsx")
fm_m$fc_p_p <- fm_m$avg_log2FC * -log(fm_m$p_val_adj) 
fm_m<-fm_m[!duplicated(fm_m),]
fm_m<-subset(fm_m,fm_m$p_val_adj <=0.05)
fm_m <- fm_m[rev(order(fm_m$fc_p_p)), ]
fm_m<-fm_m[1:4,]
fm_m<- c(fm_m$Genes)
fm_m <- gsub(" ",",",fm_m)
VlnPlot(temp, features = fm_m, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)


temp1 <-read.xlsx("PC.vs.hv.de.genes.NK_seuratclustering_celltype.3_::_NK_CD56bright.xlsx")
temp1$gene <- rownames(temp1)
temp1$fc_p_p <- temp1$avg_log2FC * -log(temp1$p_val_adj) 
temp1$`-log(p)` <- (-log(temp1$p_val_adj))
temp1<-temp1[!duplicated(temp1),]
temp1$color <- with(temp1, ifelse(avg_log2FC > 0.58 & -log(p_val_adj) > -log(0.05), "Up", 
                                  ifelse(avg_log2FC < -0.58 & -log(p_val_adj) > -log(0.05), "Down", "No")))

ggplot(data=temp1, aes(x=avg_log2FC,y=`-log(p)`,col= color))+
  geom_vline(xintercept = c(-0.58, 0.58), col = "gray", linetype = 'dashed') +
  geom_hline(yintercept = -log(0.05), col = "gray", linetype = 'dashed') + 
  geom_point()+
  scale_color_manual(values = c("red","black", "green")) +
  labs(title="PC vs HV : 3 :: NK_CD56bright", x="avg_log2FC", y="-(log(p_val_adj))")

#--------------------------------------------
#enrichR 
#-------------------------------------------
library(stringr)
library(enrichR)
library(ggplot2)
library(gplots)
library(rgl)
library(stats)

#make table
csv <- read.xlsx("PC.vs.hv.de.genes.NK_seuratclustering_celltype.3_::_NK_CD56bright.xlsx")
filtered <- csv %>%
  dplyr::filter(p_val_adj <= 0.05, abs(avg_log2FC) >= 0.58) %>% 
  dplyr::arrange(p_val_adj)

dbs <- c("GO_Biological_Process_2023",                        
         "GO_Cellular_Component_2023",                        
         "GO_Molecular_Function_2023",                        
         "BioCarta_2016",
         "KEGG_2021_Human",                                   
         "WikiPathway_2023_Human",
         "Reactome_2022")   

enriched <- enrichr(filtered$Genes, dbs)


plotEnrich(enriched[[7]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "Reactome 2022 3 :: NK_CD56bright")

plotEnrich(enriched[[5]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "KEGG 3 :: NK_CD56bright")

plotEnrich(enriched[[6]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "WikiPathway 3 :: NK_CD56bright")

plotEnrich(enriched[[3]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "GO_Molecular_Function_2023 3 :: NK_CD56bright")


# Idents(CD4_T_seuratclustering)<- "cluster_celltype"
# sub_CD4_t <- subset(CD4_T_seuratclustering, ident = "0 :: CD4 TCM_3")
# enriched[["Reactome_2022"]][5,9]
# genes <- c("ST6GAL1","CREBBP","SEH1L","HDAC1")
# genes<-c("ROCK2","ARID4A","CHD4","HLA-F")
# genes<-c("PARP9","ZDHHC2","RNF135","RPS29")
# genes<-c("TRAF6","BRMS1L","S1PR1","PIK3C3") 
# genes<-c("TRAF6","BRMS1L","S1PR1","PIK3C3","VPS39","BRD4")
# 
# genes<-c("HDAC1","RPS29","S1PR1","BRD4","HLA-F")
# VlnPlot(sub_CD8_t, features = genes, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)
# 


write.xlsx(enriched[[7]],"CSF_enrichedR_Reactome_0_CD4_TCM_3.pvalue05.xlsx",colnames=TRUE)


##### CD4
#make table
csv <- read.xlsx("PC.vs.hv.de.genes.CD4_T_subset_celltype.1_::_CD4_TCM_1.xlsx")
filtered <- csv %>%
  dplyr::filter(p_val_adj <= 0.1, abs(avg_log2FC) >= 1) %>% 
  dplyr::arrange(p_val_adj)

dbs <- c("GO_Biological_Process_2023",                        
         "GO_Cellular_Component_2023",                        
         "GO_Molecular_Function_2023",                        
         "BioCarta_2016",
         "KEGG_2021_Human",                                   
         "WikiPathway_2023_Human",
         "Reactome_2022")   

enriched <- enrichr(filtered$Genes, dbs)


plotEnrich(enriched[[7]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "Reactome 2022 1 :: CD4 TCM 1")


# Idents(CD8_T_seuratclustering)<- "cluster_celltype"
# sub_CD8_t <- subset(CD8_T_seuratclustering, ident = "0 :: CD8 TEM_1")
# enriched[["Reactome_2022"]][5,9]
# genes <- c("IRS1","HRAS")
# 
# VlnPlot(sub_CD8_t, features = genes, pt.size = 0, cols = c("red", "green"), group.by = "class",ncol = 2)



write.xlsx(enriched[[7]],"CSF_enrichedR_Reactome_1_CD4_TCM_1.xlsx",colnames=TRUE)

#CD8
csv <- read.xlsx("PC.vs.hv.de.genes.CD8_T_subset_celltype.0_::_CD8_TEM_1.xlsx")
filtered <- csv %>%
  dplyr::filter(p_val_adj <= 0.1, abs(avg_log2FC) >= 1) %>% 
  dplyr::arrange(p_val_adj)

dbs <- c("GO_Biological_Process_2023",                        
         "GO_Cellular_Component_2023",                        
         "GO_Molecular_Function_2023",                        
         "BioCarta_2016",
         "KEGG_2021_Human",                                   
         "WikiPathway_2023_Human",
         "Reactome_2022")   

enriched <- enrichr(filtered$Genes, dbs)


plotEnrich(enriched[[7]], showTerms = 20, numChar = 40, y = "Count", orderBy = "P.value",title = "Reactome 2022 1 :: CD8 TEM 1")


#-----------------------------------------------
##### CellChat

#------------------------------------------------
library(CellChat)
library(patchwork)

labels <- Idents(merged_obj)
meta <- data.frame(labels = labels, row.names = names(labels)) # create a dataframe of the cell labels

Idents(merged_obj) <- "cluster_celltype"
cellChat <- createCellChat(object = merged_obj, group.by = "ident", assay = "RNA")
cellChat@meta$samples <-  cellChat@meta$orig.ident


# SET DB
CellChatDB <- CellChatDB.human
showDatabaseCategory(CellChatDB)


# use a subset of CellChatDB for cell-cell communication analysis
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation") # use Secreted Signaling
# set the used database in the object
cellChat@DB <- CellChatDB.use
options(future.globals.maxSize = 1e9)
# subset the expression data of signaling genes for saving computation cost
cellChat <- subsetData(cellChat) # This step is necessary even if using the whole database
future::plan("multisession", workers = 4) # do parallel
cellChat <- identifyOverExpressedGenes(cellChat)
cellChat <- identifyOverExpressedInteractions(cellChat)
# #The number of highly variable ligand-receptor pairs used for signaling inference is 662 
options(future.globals.maxSize = 100e9)
cellChat <- computeCommunProb(cellChat, type = "triMean")

#Users can filter out the cell-cell communication if there are only few cells in certain cell groups
cellChat <- filterCommunication(cellChat, min.cells = 10)
#CellChat computes the communication probability on signaling pathway level by summarizing the communication probabilities of all ligands-receptors interactions associated with each signaling pathway
cellchat <- computeCommunProbPathway(cellChat)
#CellChat calculates the aggregated cell-cell communication network by counting the number of links or summarizing the communication probability
cellchat <- aggregateNet(cellchat)

#CellChat can also visualize the aggregated cell-cell communication network

groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")


mat <- cellchat@net$weight

# Loop over each interaction
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  
  # Define PDF filename
  pdf_filename <- paste0("CellChat_", gsub(" :: ", "_", rownames(mat)[i]), ".pdf")
  pdf_filename <- gsub(" ", "_", pdf_filename)
  # Open PDF device
  pdf(pdf_filename, width = 18, height = 18)  # Adjust size as needed
  
  # Plot
  netVisual_circle(
    mat2,
    vertex.weight = groupSize,
    weight.scale = TRUE,
    edge.weight.max = max(mat),
    title.name = rownames(mat)[i]
  )
  
  dev.off()  # Close the PDF device
}


cellchat@netP$pathways

pathways.show <- c("CXCL") 
# Hierarchy plot
# Here we define `vertex.receive` so that the left portion of the hierarchy plot shows signaling to fibroblast and the right portion shows signaling to immune cells 
vertex.receiver = seq(1,4) # a numeric vector. 
netVisual_aggregate(cellchat, signaling = pathways.show,  vertex.receiver = vertex.receiver)
# Circle plot
par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle")



#################HV only #######################

library(CellChat)
library(patchwork)

Idents(merged_obj) <- "class"

HV_merged<-subset(merged_obj,ident="HV")

labels <- Idents(HV_merged)
meta <- data.frame(labels = labels, row.names = names(labels)) # create a dataframe of the cell labels

Idents(HV_merged) <- "cluster_celltype"
cellchat_hv <- createCellChat(object = HV_merged, group.by = "ident", assay = "RNA")
cellchat_hv@meta$samples <-  cellchat_hv@meta$orig.ident


# SET DB
CellChatDB <- CellChatDB.human 
showDatabaseCategory(CellChatDB)


# use a subset of cellchat_hvDB for cell-cell communication analysis
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation") # use Secreted Signaling
# set the used database in the object
cellchat_hv@DB <- CellChatDB.use
options(future.globals.maxSize = 1e9)
# subset the expression data of signaling genes for saving computation cost
cellchat_hv <- subsetData(cellchat_hv) # This step is necessary even if using the whole database
future::plan("multisession", workers = 4) # do parallel
cellchat_hv <- identifyOverExpressedGenes(cellchat_hv)
cellchat_hv <- identifyOverExpressedInteractions(cellchat_hv)
# #The number of highly variable ligand-receptor pairs used for signaling inference is 662 
options(future.globals.maxSize = 100e9)
cellchat_hv <- computeCommunProb(cellchat_hv, type = "triMean")

#Users can filter out the cell-cell communication if there are only few cells in certain cell groups
cellchat_hv <- filterCommunication(cellchat_hv, min.cells = 10)
#cellchat_hv computes the communication probability on signaling pathway level by summarizing the communication probabilities of all ligands-receptors interactions associated with each signaling pathway
cellchat_hv <- computeCommunProbPathway(cellchat_hv)
#cellchat_hv calculates the aggregated cell-cell communication network by counting the number of links or summarizing the communication probability
cellchat_hv <- aggregateNet(cellchat_hv)

#cellchat_hv can also visualize the aggregated cell-cell communication network

groupSize <- as.numeric(table(cellchat_hv@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat_hv@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat_hv@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")



mat <- cellchat_hv@net$weight

# Loop over each interaction
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  
  # Define PDF filename
  pdf_filename <- paste0("cellchat_hv_", gsub(" :: ", "_", rownames(mat)[i]), ".HV.pdf")
  pdf_filename <- gsub(" ", "_", pdf_filename)
  # Open PDF device
  pdf(pdf_filename, width = 18, height = 18)  # Adjust size as needed
  
  # Plot
  netVisual_circle(
    mat2,
    vertex.weight = groupSize,
    weight.scale = TRUE,
    edge.weight.max = max(mat),
    title.name = rownames(mat)[i]
  )
  
  dev.off()  # Close the PDF device
}

par(mfrow=c(1,1))

pathways<-cellchat_hv@netP$pathways

pathways.show <- c("CXCL") 
# Hierarchy plot
# Here we define `vertex.receive` so that the left portion of the hierarchy plot shows signaling to fibroblast and the right portion shows signaling to immune cells 

vertex.receiver = seq(1,4) # a numeric vector. 
netVisual_aggregate(cellchat_hv, signaling = pathways.show,  vertex.receiver = vertex.receiver)
# Circle plot
netVisual_aggregate(cellchat_hv, signaling = pathways.show, layout = "circle")



for (i in 1:length(pathways)) {
  pathways.show <- pathways[i]
  print(pathways[i])
  # Define PDF filename
  pdf_filename <- paste0("cellchat_pathways_",pathways[i], ".HV.pdf")
  # Open PDF device
  pdf(pdf_filename, width = 18, height = 18)  # Adjust size as needed
  
  # Plot
  netVisual_aggregate(cellchat_hv, signaling = pathways.show,  vertex.receiver = vertex.receiver)
  netVisual_aggregate(cellchat_hv, signaling = pathways.show, layout = "circle")
  
  
  dev.off()  # Close the PDF device
}




for (i in 1:length(pathways)) {
  pathways.show <- pathways[i]
  print(pathways[i])
  
  # Define PDF filename
  pdf_filename <- paste0("cellchat_pathways_chord_",pathways[i], ".HV.pdf")
  # Open PDF device
  pdf(pdf_filename, width = 18, height = 18)  # Adjust size as needed
  
  # Plot
  netVisual_aggregate(cellchat_hv, signaling = pathways.show, layout = "chord")
  #heatmap
  netVisual_heatmap(cellchat_hv, signaling = pathways.show, color.heatmap = "Reds")
  #contribution
  netAnalysis_contribution(cellchat_hv, signaling = pathways.show)
  #First contribution 
  pairLR.CXCL <- extractEnrichedLR(cellchat_hv, signaling = pathways.show, geneLR.return = FALSE)
  LR.show <- pairLR.CXCL[1,] # show one ligand-receptor pair
  # Hierarchy plot
  vertex.receiver = seq(1,4) # a numeric vector
  netVisual_individual(cellchat_hv, signaling = pathways.show,  pairLR.use = LR.show, vertex.receiver = vertex.receiver)
  # Circle plot
  netVisual_individual(cellchat_hv, signaling = pathways.show, pairLR.use = LR.show, layout = "circle")
  # Chord diagram
  netVisual_individual(cellchat_hv, signaling = pathways.show, pairLR.use = LR.show, layout = "chord")
  dev.off()  # Close the PDF device
}




library(NMF)
library(ggalluvial)
selectK(cellchat_hv, pattern = "outgoing")
nPatterns = 3
cellchat_hv <- identifyCommunicationPatterns(cellchat_hv, pattern = "outgoing", k = nPatterns)
netAnalysis_river(cellchat_hv, pattern = "outgoing")


selectK(cellchat_hv, pattern = "incoming")
nPatterns = 4
cellchat_hv <- identifyCommunicationPatterns(cellchat_hv, pattern = "incoming", k = nPatterns)
netAnalysis_river(cellchat_hv, pattern = "incoming")



#################PC only #######################

library(CellChat)
library(patchwork)

Idents(merged_obj) <- "class"

PC_merged<-subset(merged_obj,ident="PC")

labels <- Idents(PC_merged)
meta <- data.frame(labels = labels, row.names = names(labels)) # create a dataframe of the cell labels

Idents(PC_merged) <- "cluster_celltype"
cellchat_PC <- createCellChat(object = PC_merged, group.by = "ident", assay = "RNA")
cellchat_PC@meta$samples <-  cellchat_PC@meta$orig.ident


# SET DB
CellChatDB <- CellChatDB.human 
showDatabaseCategory(CellChatDB)


# use a subset of cellchat_PCDB for cell-cell communication analysis
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation") # use Secreted Signaling
# set the used database in the object
cellchat_PC@DB <- CellChatDB.use
options(future.globals.maxSize = 1e9)
# subset the expression data of signaling genes for saving computation cost
cellchat_PC <- subsetData(cellchat_PC) # This step is necessary even if using the whole database
future::plan("multisession", workers = 4) # do parallel
cellchat_PC <- identifyOverExpressedGenes(cellchat_PC)
cellchat_PC <- identifyOverExpressedInteractions(cellchat_PC)
# #The number of highly variable ligand-receptor pairs used for signaling inference is 638  
options(future.globals.maxSize = 100e9)
cellchat_PC <- computeCommunProb(cellchat_PC, type = "triMean")

#Users can filter out the cell-cell communication if there are only few cells in certain cell groups
cellchat_PC <- filterCommunication(cellchat_PC, min.cells = 10)
#cellchat_PC computes the communication probability on signaling pathway level by summarizing the communication probabilities of all ligands-receptors interactions associated with each signaling pathway
cellchat_PC <- computeCommunProbPathway(cellchat_PC)
#cellchat_PC calculates the aggregated cell-cell communication network by counting the number of links or summarizing the communication probability
cellchat_PC <- aggregateNet(cellchat_PC)

#cellchat_PC can also visualize the aggregated cell-cell communication network

groupSize <- as.numeric(table(cellchat_PC@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat_PC@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat_PC@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")






mat <- cellchat_PC@net$weight

# Loop over each interaction
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  
  # Define PDF filename
  pdf_filename <- paste0("cellchat_PC_", gsub(" :: ", "_", rownames(mat)[i]), ".PC.pdf")
  pdf_filename <- gsub(" ", "_", pdf_filename)
  # Open PDF device
  pdf(pdf_filename, width = 18, height = 18)  # Adjust size as needed
  
  # Plot
  netVisual_circle(
    mat2,
    vertex.weight = groupSize,
    weight.scale = TRUE,
    edge.weight.max = max(mat),
    title.name = rownames(mat)[i]
  )
  
  dev.off()  # Close the PDF device
}

par(mfrow=c(1,1))

pathways<-cellchat_PC@netP$pathways



for (i in 1:length(pathways)) {
  pathways.show <- pathways[i]
  print(pathways[i])
  # Define PDF filename
  pdf_filename <- paste0("cellchat_pathways_",pathways[i], ".PC.pdf")
  # Open PDF device
  pdf(pdf_filename, width = 18, height = 18)  # Adjust size as needed
  
  # Plot
  netVisual_aggregate(cellchat_PC, signaling = pathways.show,  vertex.receiver = vertex.receiver)
  netVisual_aggregate(cellchat_PC, signaling = pathways.show, layout = "circle")
  
  
  dev.off()  # Close the PDF device
}




for (i in 1:length(pathways)) {
  pathways.show <- pathways[i]
  print(pathways[i])
  
  # Define PDF filename
  pdf_filename <- paste0("cellchat_pathways_chord_",pathways[i], ".PC.pdf")
  # Open PDF device
  pdf(pdf_filename, width = 18, height = 18)  # Adjust size as needed
  
  # Plot
  netVisual_aggregate(cellchat_PC, signaling = pathways.show, layout = "chord")
  #heatmap
  netVisual_heatmap(cellchat_PC, signaling = pathways.show, color.heatmap = "Reds")
  #contribution
  netAnalysis_contribution(cellchat_PC, signaling = pathways.show)
  #First contribution 
  pairLR.CXCL <- extractEnrichedLR(cellchat_PC, signaling = pathways.show, geneLR.return = FALSE)
  LR.show <- pairLR.CXCL[1,] # show one ligand-receptor pair
  # Hierarchy plot
  vertex.receiver = seq(1,4) # a numeric vector
  netVisual_individual(cellchat_PC, signaling = pathways.show,  pairLR.use = LR.show, vertex.receiver = vertex.receiver)
  # Circle plot
  netVisual_individual(cellchat_PC, signaling = pathways.show, pairLR.use = LR.show, layout = "circle")
  # Chord diagram
  netVisual_individual(cellchat_PC, signaling = pathways.show, pairLR.use = LR.show, layout = "chord")
  dev.off()  # Close the PDF device
}




library(NMF)
library(ggalluvial)
selectK(cellchat_PC, pattern = "outgoing")
nPatterns = 4
cellchat_PC <- identifyCommunicationPatterns(cellchat_PC, pattern = "outgoing", k = nPatterns)
netAnalysis_river(cellchat_PC, pattern = "outgoing")


selectK(cellchat_PC, pattern = "incoming")
nPatterns = 3
cellchat_PC <- identifyCommunicationPatterns(cellchat_PC, pattern = "incoming", k = nPatterns)
netAnalysis_river(cellchat_PC, pattern = "incoming")
