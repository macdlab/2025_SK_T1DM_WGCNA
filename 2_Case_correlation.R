#===============================
# 📦 Load Required Libraries
#===============================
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

data <- read.table("Path_to_the_file/raw_counts.txt", header=TRUE, 
                   sep="\t", check.names = FALSE) # dim 59050:70

colnames(data) <- sub("_.*", "", colnames(data))

#===============================
# 🧬 2. Load and Prepare Phenotype Data
#===============================
phenodata<- read.csv("Path_to_the_file/Compiled_phenodata.csv") # dim 70:107
rownames(phenodata)<- phenodata$DMB

#===============================
# 🧪 3. Process Case (T1DM) Samples Only
#===============================
phenodata_filtered <- phenodata[!grepl("^GS", phenodata$DMB), ] # dim 50:107
data <- data[!grepl("^GS", colnames(data))] # dim 59050:50

# removing outliers from both count matrix and phenodata of cases
outlier_samples <- c("1075", "286", "7", "52", "5", "302", "252") #on the basis of wgcna sample cluster
phenodata_filtered <- phenodata_filtered[!phenodata_filtered$DMB %in% outlier_samples, ]
ordered_samples <- rownames(phenodata_filtered)  # This gets the sample order from phenodata
ordered_samples

# removing same samples from expression data
names(data) # dim 39229 70 (data)   
rownames(phenodata) # dim 70 100 (phenodata)

colnames(data)
dim(data)
data_reordered <- data[, ordered_samples, drop=FALSE]
colnames(data_reordered)
rownames(phenodata_filtered)

design_case <- model.matrix(~ Age_on_dt_sample_collectn +
                              Sex + 
                              BMI +
                              DOD_yrs +
                              Neutrophils_abs + Lymphocytes_abs +
                              Eosinophils_abs + Monocytes_abs + Basophils_abs,
                              data = phenodata_filtered)

data_filt <- data_reordered[apply(data_reordered, 1, function(x) mean(x == 0, na.rm = TRUE)) <= 0.90 & rowSums(data > 4) > 0, ]
data_filt<- as.matrix(data_filt)
vsd<- varianceStabilizingTransformation(data_filt)

vsd_case_adj <- removeBatchEffect(vsd,
                                  batch = phenodata_filtered$Batch_merged,
                                  covariates = design_case[, -1])

#===============================
# 🎯 Define Genes of Interest
#===============================

genes_of_interest <- c("MEA1", "TEX264", "EDF1", "RALY", "MRPL28",
                       "DRAP1", "NUDT1", "PSENEN", "PRDX5", "PIN1",
                       "XYLT2", "AAAS", "DMWD", "POMGNT1", "ZNF133")

gene_data_case <- vsd_case_adj[rownames(vsd_case_adj) %in% genes_of_interest, ]
gene_data_case_t <- as.data.frame(t(gene_data_case)) # dim 43:15

# Add sample IDs as a column for merging
gene_data_case_t$SampleID <- rownames(gene_data_case_t)
gene_data_case_t$SampleID
phenodata_filtered$SampleID <- phenodata_filtered$DMB  # assuming DMB matches expression sample names
phenodata_filtered$SampleID
phenodata_filtered$eIS <- phenodata_filtered$Duca_et_al_2016

  
# Merge with phenotype data
merged_case <- merge(gene_data_case_t, phenodata_filtered[, c("SampleID", "eIS")], by = "SampleID") # dim 43:17

#===============================================================================
# 📊 4. Plot Correlations
#===============================================================================

# Melt to long format
plot_data_case <- melt(merged_case, id.vars = c("SampleID", "eIS"), 
                       variable.name = "Gene", value.name = "Expression") # dim 645:4

library(ggpubr)
library(dplyr)
library(writexl)

ggscatter(plot_data_case, x = "eIS", y = "Expression",
          add = "reg.line", conf.int = FALSE,
          cor.coef = TRUE, cor.method = "spearman",
          facet.by = "Gene", scales = "free_y",
          xlab = "eIS", ylab = "Expression (VST)",
          title = "Correlation: Gene Expression vs eIS (CASE samples)")



# Calculate Spearman correlations
cor_results <- plot_data_case %>%
  group_by(Gene) %>%
  summarise(
    cor = cor(eIS, Expression, method = "spearman"),
    pval = cor.test(eIS, Expression, method = "spearman")$p.value,
    .groups = "drop"
  )

# Save wide data, long data, and correlations in one Excel file
write_xlsx(
  list(
    Expression_Wide = merged_case,
    Expression_Long = plot_data_case,
    Correlations = cor_results
  ),
  "Path_to_the_file/GeneExpression_eIS_case_withCor.xlsx"
)
#--------------------------------------------------------------------------------------------------

# using TG/HDL for analysis 

#--------------------------------------------------------------------------------------------------

# Use TG/HDL as IR marker
phenodata_filtered$IR_TG_HDL <- phenodata_filtered$TG_mg_dL / phenodata_filtered$HDL_mg_dL # dim 43:110

# Merge with phenotype data
merged_case_TGHDL <- merge(gene_data_case_t, 
                           phenodata_filtered[, c("SampleID", "IR_TG_HDL")], 
                           by = "SampleID") # dim 43:17

#===============================================================================
# 📊 4. Plot Correlations
#===============================================================================
                                  
# Melt to long format
plot_data_case_TGHDL <- melt(merged_case_TGHDL, 
                             id.vars = c("SampleID", "IR_TG_HDL"), 
                             variable.name = "Gene", value.name = "Expression")

# Scatter plots (TG/HDL)
ggscatter(plot_data_case_TGHDL, x = "IR_TG_HDL", y = "Expression",
          add = "reg.line", conf.int = FALSE,
          cor.coef = TRUE, cor.method = "spearman",
          facet.by = "Gene", scales = "free_y",
          xlab = "TG/HDL ratio", ylab = "Expression (VST)",
          title = "Correlation: Gene Expression vs TG/HDL (CASE samples)")

# Spearman correlations
cor_results_TGHDL <- plot_data_case_TGHDL %>%
  group_by(Gene) %>%
  summarise(
    cor = cor(IR_TG_HDL, Expression, method = "spearman"),
    pval = cor.test(IR_TG_HDL, Expression, method = "spearman")$p.value,
    .groups = "drop"
  )

# Save to Excel
write_xlsx(
  list(
    Expression_Wide = merged_case_TGHDL,
    Expression_Long = plot_data_case_TGHDL,
    Correlations = cor_results_TGHDL
  ),
  "Path_to_the_file/GeneExpression_TGHDL_case_withCor.xlsx"
)








