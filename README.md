# WGCNA_double_diabetes
The title of the project is "Predictive Biomarkers for Type 1 Diabetes: Complications and Associated Conditions". The work in the project includes an association of gene expression patterns with insulin sensitivity in the pediatric population with T1DM. Reduction in insulin sensitivity in T1DM is known as double diabetes. 
The given analysis can be performed using three R scripts 

Script 1 (**1_WGCNA_signed.R**): This includes the preprocessing for both the count matrix and phenodata. The processed data is stored as a new matrix and subjected to WGCNA (Weighted Gene Co-expression Network Analysis). It includes clustering for Hub gene detection. Visual representations include PCA for batch correction, dendrogram of samples, dendrogram of gene clusters, scale independence topology, heatmap for trait to gene cluster association, and scatter plot for hub gene investigation. 

Script 2 (**2_Case_correlation.R**): This includes Spearman's correlation between the hub genes and the eIS and TG/HDL (other markers of insulin resistance) for the population with T1DM.  The count matrix is processed similarly to the WGCNA preprocessing for participants with T1DM. Adjusted for the covariates and confounders. 

Script 3 (**3_Control_correlation.R**): This includes Spearman's correlation between the hub genes and TG/HDL (other markers of insulin resistance) in healthy control samples. The count matrix is processed similarly to the WGCNA preprocessing for healthy participants, who are adjusted for all covariates except duration of diabetes (DoD). 
