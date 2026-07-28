# GO Enrichment Analysis (BP, CC, MP)
# GSEA Analysis (KEGG, Reactome, TFT, GO, Immunesigdb)

# Activate project-specific renv environment
renv::load("scripts/R")

# Activate helper scripts
source("scripts/R/helper_scripts.R")

# Load required packages
library(openxlsx)
library(tidyverse)

# Defining comparisons
comparisons_names <- c(
  "D15_Patient_vs_Control",
  "D15_CMP_vs_Control",
  "D15_NCMP_vs_Control",
  "D52_Patient_vs_Control",
  "D52_CMP_vs_Control",
  "D52_NCMP_vs_Control",
  "D15_CMP_vs_NCMP",
  "D52_CMP_vs_NCMP",
  "D52_Patient_vs_D15_Patient",
  "D52_CMP_vs_D15_CMP",
  "D52_NCMP_vs_D15_NCMP"
)

# Looping through each comparison 
# and performing GO enrichment and GSEA
for (comp_name in comparisons_names) {
  cat("\n=========================================\n")
  cat("Running Pathway Analysis for:", comp_name, "\n")

  dge_file_path <- file.path(de_analysis_dir, paste0(comp_name, ".xlsx"))
  res_df <- read.xlsx(dge_file_path)

  # GO Enrichment
  go_all_enrichment(
    dge_result = res_df, 
    output_dir = go_enrichment_dir,
    output_plots_dir = go_enrichment_plots,
    output_filename = comp_name
  )

  # GSEA
  run_multi_gsea(
    dge_result = res_df, 
    output_dir = gsea_enrichment_dir, 
    output_bubble_plots_dir = gsea_enrichment_bubble_plots, 
    output_running_score_plots_dir = gsea_enrichment_running_score_plots, 
    output_filename = comp_name)
}

write.csv(installed.packages(), "environment/R_packages.csv")
yaml::write_yaml(devtools::session_info(), "environment/sessionInfo.yaml")