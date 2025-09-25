#===============================
# 📦 Load Required Libraries
#===============================
getwd()
setwd("Path_to_the_file/Case_Control_analysis")

library(tibble)
library(WGCNA)
library(dplyr)
library(limma)
library(DESeq2)
library(edgeR)
library(preprocessCore)
library(ggplot2)
library(reshape2)
library(ggpubr)

#===============================
# 📂 1. Load Raw Count Data
#===============================

data <- read.table("Path_to_the_file/raw_counts.txt", 
                   header = TRUE, sep = "\t", check.names = FALSE) # 59050:70

#===============================
# 🧬 2. Load and Prepare Phenotype Data
#===============================
phenodata <- read.csv("Path_to_the_file/Compiled_phenodata.csv") # 70:107

# Create trait: eIS_TG/HDL_C
phenodata$TG_HDL_C <- phenodata$TG_mg_dL / phenodata$HDL_mg_dL # dim 70:108

#===============================
# 🎯 Define Genes of Interest
#===============================
genes_of_interest <- c("MEA1", "TEX264", "EDF1", "RALY", "MRPL28",
                       "DRAP1", "NUDT1", "PSENEN", "PRDX5", "PIN1",
                       "XYLT2", "AAAS", "DMWD", "POMGNT1", "ZNF133")

#===============================
# 🧪 3. Process Control Samples Only
#===============================

# Select control samples
selected_samples <- grep("^GS", colnames(data), value = TRUE)
phenodata_sub <- phenodata[grepl("^GS", phenodata$DMB), ]  # dim 20:108

# Subset expression data
data_sub <- data[, selected_samples] # dim 59050:20

# Filter genes
data_filt <- data_sub[apply(data_sub, 1, function(x) mean(x == 0)) <= 0.90 &
                        rowSums(data_sub > 4) > 0, ] # dim 29364:20
data_filt <- as.matrix(data_filt)

# VST normalization
vsd <- varianceStabilizingTransformation(data_filt)

# Match sample names
colnames(vsd) <- sub("_.*", "", colnames(vsd))
phenodata_sub$SampleID <- phenodata_sub$DMB

# Model matrix for covariate adjustment
design <- model.matrix(~Age_on_dt_sample_collectn +
                         Sex + BMI + Neutrophils_abs + Lymphocytes_abs +
                         Eosinophils_abs + Monocytes_abs + Basophils_abs,
                         data = phenodata_sub)

# Batch adjustment
vsd_adj <- removeBatchEffect(vsd,
                             batch = phenodata_sub$Batch_merged,
                             covariates = design[, -1])

# Subset to genes of interest
gene_data <- vsd_adj[rownames(vsd_adj) %in% genes_of_interest, ]

# Transpose and add SampleID
gene_data_t <- as.data.frame(t(gene_data))
gene_data_t$SampleID <- rownames(gene_data_t)

# Merge expression and trait
merged_data <- merge(gene_data_t, phenodata_sub[, c("SampleID", "TG_HDL_C")],
                     by = "SampleID") # dim 20:17

# Reshape for plotting
plot_data <- melt(merged_data, id.vars = c("SampleID", "TG_HDL_C"),
                  variable.name = "Gene", value.name = "Expression")

#===============================================================================
# 📊 4. Plot Correlations
#===============================================================================

ggscatter(plot_data, x = "TG_HDL_C", y = "Expression",
          add = "reg.line", conf.int = FALSE,
          cor.coef = TRUE, cor.method = "spearman",
          facet.by = "Gene", scales = "free_y",
          xlab = "TG/HDL_C", ylab = "Expression (VST)",
          title = "Correlation: Gene Expression vs eIS (Control Samples)")


