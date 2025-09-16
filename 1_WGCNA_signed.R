getwd()
setwd("D:/WGCNA_data/Signed_WGCNA_results")

#-------------------------------------------------------------------------------
# BiocManager::install("WGCNA", force = TRUE)
# BiocManager::install("limma", force = TRUE)
# BiocManager::install("GO.db", force = TRUE)
# BiocManager::install("DESeq2")
# BiocManager::install("edgeR")
                # Call the Library #
#-------------------------------------------------------------------------------

library(tibble)
library(WGCNA) # version 1.73
library(dplyr)
library(limma) # version 3.62.2
library(BiocManager) # 1.30.25

data <- read.table("D:/WGCNA_data/Data_T1DM/raw_counts.txt", header=TRUE, 
                   sep="\t", check.names = FALSE)

colnames(data) <- sub("_.*", "", colnames(data))

# read phenodata
phenodata<- read.csv("D:/WGCNA_data/Phenodata_T1DM/Compiled_phenodata.csv")
rownames(phenodata)<- phenodata$DMB

# Filter out healthy controls (assuming 'SampleID' column has identifiers and healthy controls have 'GS' in them)
phenodata_filtered <- phenodata[!grepl("^GS", phenodata$DMB), ]

outlier_samples <- c("1075", "286", "7", "52", "5", "302", "252") #on the basis of wgcna sample cluster
phenodata_filtered <- phenodata_filtered[!phenodata_filtered$DMB %in% outlier_samples, ]
ordered_samples <- rownames(phenodata_filtered)  # This gets the sample order from phenodata
ordered_samples

# removing same samples from expression data
names(data) # dim 39229 70 (data)   
rownames(phenodata) # dim 70 100 (phenodata)

data_filtered <- data[, !grepl("^GS", colnames(data))]
colnames(data_filtered)
dim(data_filtered)
data_reordered <- data[, ordered_samples, drop=FALSE]
colnames(data_reordered)
rownames(phenodata_filtered)

write.table(data_reordered, "D:/WGCNA_data/Signed_WGCNA_results/reordered_raw_counts.txt", 
            sep="\t", row.names=TRUE, quote=FALSE)

write.csv(phenodata_filtered, file = "D:/WGCNA_data/Signed_WGCNA_results/phenodata_filtered.csv")

#-------------------------------------------------------------------------------------

# read data and phenodata with removed outliar samples 
# data is also rearranged for same sample sequence

#-------------------------------------------------------------------------------------

library(DESeq2)
library(edgeR)
library(dplyr)
library(edgeR)
library(preprocessCore)
library(ggplot2)

data<- read.table("D:/WGCNA_data/Signed_WGCNA_results/reordered_raw_counts.txt", 
              sep="\t", header = TRUE, check.names = FALSE)

phenodata<- read.csv("D:/WGCNA_data/Signed_WGCNA_results/phenodata_filtered.csv") # read phenodata

#--------------------------------------------------------------------------------

# prefiltration and Adjusting for Batch only

#---------------------------------------------------------------------------------

# preparing vector of Phenodata for WGCNA
coldata<- phenodata[c("DMB", "Batch", "Batch_merged", "Age_on_dt_sample_collectn", "Sex", 
                      "DOD_yrs", "BMI", "HbA1C_pc", "C.peptide_ng_mL",
                      "TC_mg_dL", "TG_mg_dL", "HDL_mg_dL", 
                      "VLDL_mg_dL", "LDL_mg_dL",
                      "hsCRP_mg_L", "Haemoglobin_g_dL", 
                      "WBC_count_10.4.ml", "Platelet_count_microL", 
                      "Duca_et_al_2016", "Williams_et_al_2000", "Dabelea_et_al_2011",
                      "Insulin_Units_day", "Fat_pc", "Muscle_mass_kg", 
                      "Insulin_U_day_kg", "waist.hip_ratio", "Neutrophils_abs",
                      "Lymphocytes_abs", "Eosinophils_abs", 
                      "Monocytes_abs", "Basophils_abs")]

#---------------------------------------------------------------------------------------------

# REMOVING GENES FROM MATRIX IF VALUE=0 IN CERTAIN PERCENT OF SAMPLES #

#--------------------------------------------------------------------------------------------

data_filt <- data[apply(data, 1, function(x) mean(x == 0, na.rm = TRUE)) <= 0.90 & rowSums(data > 4) > 0, ]

#--------------------------------------------------------------------------------------------

library(corrplot)
cor<-cor(coldata[, c("DOD_yrs", "BMI", "Age_on_dt_sample_collectn")], method = "spearman")
corrplot(cor)
lm<-lm(Duca_et_al_2016 ~ DOD_yrs + BMI + Age_on_dt_sample_collectn, data = coldata)
vif(lm)
library(MASS)
stepAIC(lm, direction = "both")

#------------------------------

# zero_proportion <- apply(data, 1, function(x) mean(x == 0, na.rm = TRUE)) # 1 means rows i.e genes
# genes_to_remove <- which(zero_proportion > 0.90)
# data_prefilt <- data[-genes_to_remove, ]
# data_filt <- as.data.frame(data_prefilt) # for cpm function
# data_filt <- as.matrix(data_prefilt) # for vst or rlog function
 
# expression_threshold = 4
# expression_above_threshold <- data > expression_threshold
# genes_to_keep <- rowSums(expression_above_threshold) > 0
# data_filt <- data[genes_to_keep, ]
 
# ------------------------------------------------------------------------------
# NORMALISATION AND BATCH CORRECTION
# ------------------------------------------------------------

# METHOD 1:  USING CPM (library:edgeR)

# data_filt <- cpm(data_filt, log=TRUE)
# data_adj <- removeBatchEffect(data_filt, Batch = coldata$Batch, covariates=NULL[,-1]) 
# design.Covariates <- model.matrix(~coldata$Batch)
# data_adj1 <- removeBatchEffect(data_filt, group = NULL, design = design.covariates)
# ----------------------------------------------------------------------

# METHOD 2: USING QUANTILE NORMALIZATION (library:preprocessCore)

# QST<- preprocessCore::normalize.quantiles(data_filt, copy = TRUE, keep.names = TRUE)
# rownames( QST) <- rownames(data_filt)
# colnames( QST) <- colnames(data_filt)
# data_adj <- removeBatchEffect(QST, Batch = coldata$Batch, covariates=NULL[,-1])
 
# ------------------------------------------------------------------------

# METHOD 3: USING DESEQ2 (library:DESeq2)
# dds <- DESeqDataSetFromMatrix(countData = data_filt, 
#                               colData = coldata, 
#                               design = ~1)
# dds <- DESeq(dds)
# norm_count <- counts(dds, normalized = TRUE)
# data_adj <- removeBatchEffect(norm_count, batch = coldata$Batch, covariates=NULL[,-1])
# ------------------------------------------------------------------------------


# METHOD 4: USING VST (library:DESeq2)
 data_filt <- as.matrix(data_filt) #requires matrix or DESeq object
 vsd <-varianceStabilizingTransformation(data_filt) 
 design.covariates<- model.matrix(~Age_on_dt_sample_collectn +
                                  DOD_yrs +
                                  Sex + 
                                  BMI +
                                  Neutrophils_abs+
                                  Lymphocytes_abs+ 
                                  Eosinophils_abs+ 
                                  Monocytes_abs + 
                                  Basophils_abs, 
                                  data = coldata)
 
 data_adj <- removeBatchEffect(vsd, 
                               batch = coldata$Batch_merged, 
                               covariates=design.covariates[,-1])

 write.csv(data_adj, file = "data_adj.csv")

 # -------------------------------------------------------------------------

# METHOD 5: USING RLOG (library: DESeq2)
# data_filt <- as.matrix(data_filt)
# rld <- rlogTransformation(data_filt)
# data_adj<-removeBatchEffect(rld, 
#                            batch = coldata$Batch_merged, 
#                            covariates = NULL[,-1])
 
# -------------------------------------------------------------------------
# PCA FOR BATCH CORRECTION 
 library(ggplot2)
 batch_levels <- levels(factor(phenodata$Batch_merged))
 batch_colors_vector <- setNames(rainbow(length(batch_levels)), batch_levels)
 
 # PCA before batch correction
 pca_raw <- prcomp(t(vsd))
 pca_data_raw <- data.frame(pca_raw$x, Batch = factor(phenodata$Batch_merged, levels = batch_levels))
 
 ggplot(pca_data_raw, aes(x = PC1, y = PC2, color = Batch)) +
   geom_point(size = 3) +
   scale_color_manual(values = batch_colors_vector) +
   labs(title = "PCA before Batch Correction") +
   theme_minimal()
 
 # PCA after batch correction
 pca_corrected <- prcomp(t(data_adj))
 pca_batch_corrected <- data.frame(pca_corrected$x, Batch = factor(phenodata$Batch_merged, levels = batch_levels))
 
 ggplot(pca_batch_corrected, aes(x = PC1, y = PC2, color = Batch)) +
   geom_point(size = 3) +
   scale_color_manual(values = batch_colors_vector) +
   labs(title = "PCA after Batch Correction") +
   theme_minimal()
 
#--------------------------------------------------------------------------
library("WGCNA")
data_adjusted<- data.frame(t(data_adj))
gsg = goodSamplesGenes(data_adjusted, verbose = 1);
gsg$allOK

sampleTree = hclust(dist(data_adjusted), method = "average")
sizeGrWindow(20,20)
par(cex = 0.6);
par(mar = c(0,4,2,0))
plot(sampleTree, main = "Sample clustering to detect outliers", 
     sub="", xlab="", cex.lab = 1.5,
     cex.axis = 1.5, cex.main = 2)

# Plot a line to show the cut
abline(h = 150, col = "blue");
clust = cutreeStatic(sampleTree, cutHeight = 150, minSize = 30) # Determine cluster under the line
table(clust)
# clust 1 contains the samples we want to keep.
keepSamples = (clust==1)
datExpr = data_adjusted[keepSamples, ] # this will remove outliar
nGenes = ncol(datExpr)
nSamples = nrow(datExpr)

traitData = coldata
dim(traitData)  # 42 24
rownames(traitData)<-traitData$DMB
traitData<-traitData[-c(1)]
names(traitData)

# Form a data frame analogous to expression data that will hold the clinical traits.
samples <- rownames(datExpr)
samples

sample1 <- rownames(traitData)
sample1
traitrows <- match(samples, sample1)
traitrows

datraits <- traitData[traitrows, ]
datraits
collectGarbage()

############################################################################################

library(dplyr)
sampleTree2 <- hclust(dist(datExpr), method = "average") 
sampleTree2
# male code is 1
datraits$Sex <- ifelse(datraits$Sex == "Male", 1, 0) # use once if used multiple times gives wrong code
traitData<- datraits %>% mutate_if(is.character, as.numeric)

# Convert traits to a color representation: white means low, red means high, grey means missing entry
traitColors <- numbers2colors(traitData, signed = FALSE)

# Plot the sample dendrogram and the colors underneath.
plotDendroAndColors(sampleTree2, traitColors,
                    groupLabels = names(traitData),
                    main = "Sample dendrogram and trait heatmap")

save(datExpr, datraits, traitData, file = "WGCNA_P1.RData") #to save the file in directory# 

#=============================== PART 1 END ===============================================

# PART2 
# Choose a set of soft-thresholding powers #

powers = c(c(1:10), seq(from = 12, to=20, by=2))

# Call the network topology analysis function#
sft = pickSoftThreshold(datExpr, powerVector = powers,
                        networkType ="signed", verbose = 3, 
                        enableWGCNAThreads(nThreads = 13))

# Plot the results #
sizeGrWindow(9, 5)
par(mfrow = c(1,2));
cex1 = 0.9

# Scale-free topology fit index as a function of the soft-thresholding power
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"));
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red")

# this line corresponds to using an R^2 cut-off of h #
abline(h=0.80, col="red")

# Mean connectivity as a function of the soft-thresholding power #
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
abline(h=0.80, col="red")
sft$fitIndices

#-------------------------------------------------------------------------------------------
#  One-step network construction and module detection 

cor <- WGCNA::cor
net <- blockwiseModules(datExpr, 
                        power = 9, 
                        networkType = "signed", 
                        minModuleSize = 30,
                        deepSplit = 2,
                        reassignThreshold = 0, 
                        mergeCutHeight = 0.25,
                        numericLabels = TRUE, 
                        pamRespectsDendro = FALSE,
                        saveTOMs = TRUE,
                        saveTOMFileBase = "TOM",
                        verbose = 3, 
                        nThreads = 13)

save(net, file = "net.RData")

table(net$colors) # To see how many modules were identified #
sizeGrWindow(12, 9) # open a graphics window
mergedColors = labels2colors(net$colors) # Convert labels to colors for plotting

# Plot the dendrogram and the module colors underneath #
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)

# save the module assignment and module eigengene information necessary for subsequent analysis #
moduleLabels = net$colors
moduleColors = labels2colors(net$colors)
MEs = net$MEs;
geneTree = net$dendrograms[[1]];
save(MEs, moduleLabels, moduleColors, geneTree, net, file = "WGCNA_P2.RData")  #gives cluster dendogram#

########################################################################################
# PART 3

nGenes = ncol(datExpr)
nSamples = nrow(datExpr)

#----------- traitdata with variables adjusted for in heatmap #-----------------
traitData<- traitData[c("Batch_merged", "Age_on_dt_sample_collectn", "Sex", 
                       "DOD_yrs", "BMI", "HbA1C_pc",
                        "TC_mg_dL", "TG_mg_dL", "HDL_mg_dL", 
                        "VLDL_mg_dL", "LDL_mg_dL",
                        "hsCRP_mg_L", "WBC_count_10.4.ml", "Duca_et_al_2016", 
                        "Dabelea_et_al_2011", "Williams_et_al_2000", "Neutrophils_abs",
                        "Lymphocytes_abs", "Eosinophils_abs", "Monocytes_abs",
                        "Basophils_abs", "Insulin_U_day_kg", "C.peptide_ng_mL")]

# -----------traitdata without adjusted variables in heatmap #------------------
traitData<- traitData[c("HbA1C_pc", "hsCRP_mg_L",  
                        "Duca_et_al_2016", 
                        "C.peptide_ng_mL")]


name_mapping <- c("Batch_merged"= "Batch", 
                  "Age_on_dt_sample_collectn"="Age", 
                  "Sex"="Sex", 
                  "DOD_yrs"="DOD", 
                  "BMI"="BMI", 
                  "HbA1C_pc" = "HbA1C(%)",
                  "TC_mg_dL" = "TC(mg/dL)",
                  "TG_mg_dL" = "TG(mg/dL)",
                  "HDL_mg_dL" = "HDL(mg/dL)",
                  "VLDL_mg_dL" = "VLDL(mg/dL)",
                  "LDL_mg_dL" = "LDL(mg/dL)",
                  "hsCRP_mg_L" = "hsCRP(mg/L)",
                  "WBC_count_10.4.ml" = "WBC",
                  "Duca_et_al_2016" = "Insulin sensitivity (eIS)",
                  "Williams_et_al_2000" = "Williams_eIS",
                  "Dabelea_et_al_2011" = "Dabelea_eIS",
                  "Insulin_U_day_kg" = "IU/day/kg", 
                  "Neutrophils_abs" = "Neutrophils",
                  "Lymphocytes_abs" = "Lymphocytes", 
                  "Eosinophils_abs"= "Eosinophils", 
                  "Monocytes_abs"= "Monocytes", 
                  "Basophils_abs"= "Basophils",
                  "C.peptide_ng_mL" = "C-peptide(ng/mL)")

names(traitData) <- name_mapping[names(traitData)]

# Verify the new column names
print(names(traitData))

# Recalculate MEs with color labels #
MEs0 = moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs = orderMEs(MEs0)

moduleTraitCor = cor(MEs, traitData, use = "all.obs", method = "spearman");
moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nSamples)


#Since we have a moderately large number of modules and traits, a suitable graphical representation will help in reading the table. We color code each association by the correlation value#
sizeGrWindow(17,17)

# Will display correlations and their p-values #
textMatrix = paste(signif(moduleTraitCor, 2), "\n(",
                   signif(moduleTraitPvalue, 1), ")", sep = "");
dim(textMatrix) = dim(moduleTraitCor)
par(mar = c(5, 8, 1, 5))

# Display the correlation values within a heatmap plot #
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(traitData),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.4,
               cex.lab = 0.5,
               zlim = c(-1,1),
               main = paste("Module-trait relationships"))

#===================================================================================#

                          # EXPLORING MODULES FOR GSMM  #

#===================================================================================#

##part3.B begins
# Define variable weight containing the weight column of datTrait
Duca = as.data.frame(datraits$Duca_et_al_2016)
names(Duca) = "Insulin Sensitivity"
modNames = substring(names(MEs), 3)
geneModuleMembership = as.data.frame(cor(datExpr, MEs, use = "all.obs", method = "spearman"))
MMPvalue = as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
names(geneModuleMembership) = paste("MM", modNames, sep="")
names(MMPvalue) = paste("p.MM", modNames, sep="")
geneTraitSignificance = as.data.frame(cor(datExpr, Duca, use = "all.obs", method = "spearman"))
GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples))
names(geneTraitSignificance) = paste("GS.", names(Duca), sep="")
names(GSPvalue) = paste("p.GS.", names(Duca), sep="")

geneInfo_duca = data.frame(colnames(datExpr),
                           moduleColor = moduleColors,
                           geneModuleMembership,
                           geneTraitSignificance,
                           GSPvalue)

write.csv(geneInfo_duca, file = "eIS.csv")

# -------------------------------------------------------------------------------------
# EXPLORING MODULES ASSOCIATED WITH DUCA IR formula

module = "plum1"
column = match(module, modNames);
moduleGenes = moduleColors==module;
sizeGrWindow(7, 7);
par(mfrow = c(1,1));
verboseScatterplot(abs(geneModuleMembership[moduleGenes, column]),
                   abs(geneTraitSignificance[moduleGenes, 1]),
                   xlab = paste("Module Membership in", module, "module"),
                   ylab = "Gene significance for Insulin Sensitivity",
                   main = paste("Module membership vs. gene significance\n"),
                   cex.main = 1.2, cex.lab = 1.2, cex.axis = 1, col = "black")

names(datExpr)
names(datExpr)[moduleColors=="plum1"]

# -------------------------------------------------------------------------------------

module = "darkgreen"
column = match(module, modNames);
moduleGenes = moduleColors==module;
sizeGrWindow(7, 7);
par(mfrow = c(1,1));
verboseScatterplot(abs(geneModuleMembership[moduleGenes, column]),
                   abs(geneTraitSignificance[moduleGenes, 1]),
                   xlab = paste("Module Membership in", module, "module"),
                   ylab = "Gene significance for Insulin Sensitivity",
                   main = paste("Module membership vs. gene significance\n"),
                   cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = "black")

names(datExpr)
names(datExpr)[moduleColors=="darkgreen"]


#----------------------------------------------------------------------------------------

#       ------------ END OF WGCNA ---------------

#------------------------------------------------------------------------------------------

# HUB GENE INVESTIGATION

# -------------------------------------------------------------------------------------
# SET THRESHOLDS
GS_threshold = 0.2  # Gene significance threshold
MM_threshold = 0.8  # Module membership threshold

module = "plum1"

# Ensure modNames and column are correctly defined
modNames = substring(names(MEs), 3)  # Assuming modNames has module names
column = match(module, modNames)  # Find the column index for the 'plum1' module
if (is.na(column)) stop("Module not found in modNames")

# Get genes belonging to the selected module
moduleGenes = moduleColors == module

# -------------------------------------------------------------------------------------
# PLOT SCATTER PLOT OF MODULE MEMBERSHIP VS. GENE SIGNIFICANCE
sizeGrWindow(7, 7)
par(mfrow = c(1, 1))

# Basic scatter plot with all genes (in black)
plot(abs(geneModuleMembership[moduleGenes, column]),
     abs(geneTraitSignificance[moduleGenes, 1]),
     xlab = paste("Module Membership in", module, "module"),
     ylab = "Gene significance for Insulin sensitivity",
     main = paste("Module membership vs. gene significance"),
     cex.main = 1.2, cex.lab = 1.2, cex.axis = 1, col = "black", pch = 16)

# Add cutoff threshold lines
abline(h = GS_threshold, col = "black", lty = 2, lwd=3)  # Horizontal line for GS threshold
abline(v = MM_threshold, col = "black", lty = 2, lwd=3)  # Vertical line for MM threshold

# Add labels for the thresholds
text(max(abs(geneModuleMembership[moduleGenes, column])) * 0.9, GS_threshold, 
     labels = paste("GS Threshold:", GS_threshold), col = "blue", pos = 4, cex = 0.8)
text(MM_threshold, max(abs(geneTraitSignificance[moduleGenes, 1])) * 0.9, 
     labels = paste("MM Threshold:", MM_threshold), col = "green", pos = 3, cex = 0.8)

# -------------------------------------------------------------------------------------
# IDENTIFY GENES ABOVE THRESHOLDS
# Using moduleGenes to filter only the genes belonging to the selected module
highlightGenes = (abs(geneTraitSignificance[moduleGenes, 1]) > GS_threshold) & 
  (abs(geneModuleMembership[moduleGenes, column]) > MM_threshold)

# Get the names of the highlighted genes
highlightedGeneNames = names(datExpr)[moduleGenes][highlightGenes]

# -------------------------------------------------------------------------------------
# SCATTER PLOT WITH HIGHLIGHTED GENES
sizeGrWindow(5, 5)
par(mfrow = c(1, 1))

# Extract data
MM_vals <- abs(geneModuleMembership[moduleGenes, column])
GS_vals <- abs(geneTraitSignificance[moduleGenes, 1])

# Calculate correlation and p-value
cor_result <- cor.test(MM_vals, GS_vals)
cor_value <- round(cor_result$estimate, 2)
p_val <- cor_result$p.value

# Format p-value nicely
if (p_val < 0.001) {
  p_text <- "p < 0.001"
} else if (p_val < 0.01) {
  p_text <- "p < 0.01"
} else if (p_val < 0.05) {
  p_text <- "p < 0.05"
} else {
  p_text <- paste("p =", round(p_val, 3))
}

# Create main title and subtitle text
main_title <- paste("Module membership vs. gene significance")
subtitle <- paste("cor =", cor_value, ",", p_text)

# Plot
plot(MM_vals, GS_vals,
     xlab = paste("Module Membership in", module, "module"),
     ylab = "Gene significance for Insulin Sensitivity",
     main = main_title,
     cex.main = 1.2, cex.lab = 1.5, 
     cex.axis = 1, col = "black", pch = 16)

# Add subtitle below main title
mtext(subtitle, side = 3, line = 0.5, cex = 1.2, font = 2)

# Highlight significant genes
points(MM_vals[highlightGenes], GS_vals[highlightGenes],
       col = "skyblue3", pch = 16, cex = 1.5)

# Label highlighted genes
text(MM_vals[highlightGenes], GS_vals[highlightGenes],
     labels = highlightedGeneNames,
     pos = 3, cex = 0.9, col = "red")

# Threshold lines
abline(h = GS_threshold, col = "darkgreen", lty = 2, lwd = 2)
abline(v = MM_threshold, col = "darkgreen", lty = 2, lwd = 2)

# -------------------------------------------------------------------------------------
# EXTRACT AND SAVE THE HIGHLIGHTED GENES ABOVE THRESHOLDS
highlightedGeneList = highlightedGeneNames
write.csv(highlightedGeneList, file = "highlighted_genes.csv")

# -------------------------------------------------------------------------------------
# OUTPUT THE NAMES OF THE HIGHLIGHTED GENES IN THE CONSOLE (Optional)
print("Highlighted Genes:")
print(highlightedGeneList)
#-----------------------------------------------------------------------------------

# SET THRESHOLDS
GS_threshold = 0.2  # Gene significance threshold
MM_threshold = 0.8  # Module membership threshold

module = "darkgreen"


# Ensure modNames and column are correctly defined
modNames = substring(names(MEs), 3)  # Assuming modNames has module names
column = match(module, modNames)  # Find the column index for the 'plum1' module
if (is.na(column)) stop("Module not found in modNames")

# Get genes belonging to the selected module
moduleGenes = moduleColors == module
# IDENTIFY GENES ABOVE THRESHOLDS
# Using moduleGenes to filter only the genes belonging to the selected module
highlightGenes = (abs(geneTraitSignificance[moduleGenes, 1]) > GS_threshold) & 
  (abs(geneModuleMembership[moduleGenes, column]) > MM_threshold)

# Get the names of the highlighted genes
highlightedGeneNames = names(datExpr)[moduleGenes][highlightGenes]

# -------------------------------------------------------------------------------------
# SCATTER PLOT WITH HIGHLIGHTED GENES
sizeGrWindow(5, 5)
par(mfrow = c(1, 1))

# Extract data
MM_vals <- abs(geneModuleMembership[moduleGenes, column])
GS_vals <- abs(geneTraitSignificance[moduleGenes, 1])

# Calculate correlation and p-value
cor_result <- cor.test(MM_vals, GS_vals)
cor_value <- round(cor_result$estimate, 2)
p_val <- cor_result$p.value

# Format p-value nicely
if (p_val < 0.001) {
  p_text <- "p < 0.001"
} else if (p_val < 0.01) {
  p_text <- "p < 0.01"
} else if (p_val < 0.05) {
  p_text <- "p < 0.05"
} else {
  p_text <- paste("p =", round(p_val, 3))
}

# Create main title and subtitle text
main_title <- paste("Module membership vs. gene significance")
subtitle <- paste("cor =", cor_value, ",", p_text)

# Plot
plot(MM_vals, GS_vals,
     xlab = paste("Module Membership in", module, "module"),
     ylab = "Gene significance for Insulin Sensitivity",
     main = main_title,
     cex.main = 1.2, cex.lab = 1.5, 
     cex.axis = 1, col = "black", pch = 16)

# Add subtitle below main title
mtext(subtitle, side = 3, line = 0.5, cex = 1.2, font = 2)

# Highlight significant genes
points(MM_vals[highlightGenes], GS_vals[highlightGenes],
       col = "skyblue3", pch = 16, cex = 1.5)

# Label highlighted genes
text(MM_vals[highlightGenes], GS_vals[highlightGenes],
     labels = highlightedGeneNames,
     pos = 3, cex = 0.9, col = "red")

# Threshold lines
abline(h = GS_threshold, col = "darkgreen", lty = 2, lwd = 2)
abline(v = MM_threshold, col = "darkgreen", lty = 2, lwd = 2)

