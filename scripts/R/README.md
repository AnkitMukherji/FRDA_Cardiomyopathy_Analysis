# Cardiomyocyte RNA-seq in R

Restore the R environment from this folder and launch stages from the repository root. Provide featureCounts tables, the sample metadata workbook, and the external path and plotting configuration noted in the root README.

## Script and notebook guide

| File | Purpose |
| --- | --- |
| [`01_data_preprocessing.R`](01_data_preprocessing.R) | Aligns count matrices and metadata and writes the combined analysis RDS. |
| [`02_qc_and_pca.R`](02_qc_and_pca.R) | Examines sample QC and PCA, including the relationship between expression structure and design or batch. |
| [`03_maturation_marker_analysis.R`](03_maturation_marker_analysis.R) | Evaluates expression of maturation marker genes across differentiation days. |
| [`04_differential_expression.R`](04_differential_expression.R) | Fits DESeq2 models for the configured condition, stage and cardiac phenotype contrasts. |
| [`05_pathway_analysis.R`](05_pathway_analysis.R) | Summarizes differential-expression findings through GO and gene-set enrichment. |
| [`06_wgcna_analysis.R`](06_wgcna_analysis.R) | Builds WGCNA modules and examines their relationships with measured traits. |
| [`helper_scripts.R`](helper_scripts.R) | Loads configuration and supplies metadata checks, statistical helpers and reusable plots. |

[Repository overview](../../README.md)
