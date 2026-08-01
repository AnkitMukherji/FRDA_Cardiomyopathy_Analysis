# Weighted Gene Co-Expression Network Analysis (WGCNA)

# Activate project-specific renv environment
renv::load("scripts/R")

# Activate helper scripts
source("scripts/R/helper_scripts.R")

# Load required packages
library(DESeq2)
library(limma)
library(tidyverse)

# Load processed data
rds_path <- "data/processed_data_batch_effect_corrected_qced_samples.rds"
obj <- readRDS(rds_path)

counts_raw <- obj$filtered_counts_samples_removed
counts_batch_effect_corrected <- obj$filtered_counts_batch_effect_corrected_samples_removed
metadata <- obj$metadata_samples_removed

cat("Input raw counts:", nrow(counts_raw), "genes x", ncol(counts_raw), "samples\n")
cat("Input pre-corrected matrix:", nrow(counts_batch_effect_corrected), "genes x", ncol(counts_batch_effect_corrected), "samples\n")
cat("Input metadata:", nrow(metadata), "samples x", ncol(metadata), "variables\n")

# RUN 1: WGCNA_all (Full Dataset, pre-corrected)
run_wgcna_pipeline(
  expr_matrix = counts_batch_effect_corrected, 
  meta_df = metadata, 
  wgcna_dir = wgcna_dir, 
  wgcna_plots_dir = file.path(wgcna_plots, "all"),
  run_name = "all", 
  fig_width = fig_width, 
  fig_height = fig_height, 
  fig_dpi = fig_dpi
)

# RUN 2: WGCNA_d15 (Day 15 Only)
meta_d15 <- metadata |> filter(day == "D15") |> droplevels()
counts_d15 <- counts_raw[, meta_d15$sample_id]
meta_d15$cardiac_phenotype <- relevel(factor(meta_d15$cardiac_phenotype), ref = "Control")

# VST and removeBatchEffect
dds_d15 <- DESeqDataSetFromMatrix(
  countData = counts_d15,
  colData = meta_d15,
  design = ~ sequencing_batch + sex + age + cardiac_phenotype
)
vsd_d15 <- vst(dds_d15, blind = FALSE)
mat_d15 <- removeBatchEffect(
  assay(vsd_d15),
  batch = meta_d15$sequencing_batch,
  design = model.matrix(~ sex + age + cardiac_phenotype, meta_d15)
)

run_wgcna_pipeline(
  expr_matrix = mat_d15,
  meta_df = meta_d15,
  wgcna_dir = wgcna_dir, 
  wgcna_plots_dir = file.path(wgcna_plots, "d15"),
  run_name = "d15", 
  fig_width = fig_width, 
  fig_height = fig_height, 
  fig_dpi = fig_dpi
)

# RUN 3: WGCNA_d52 (Day 52 Only)
meta_d52 <- metadata |> filter(day == "D52") |> droplevels()
counts_d52 <- counts_raw[, meta_d52$sample_id]
meta_d52$cardiac_phenotype <- relevel(factor(meta_d52$cardiac_phenotype), ref = "Control")

# VST (no batch correction, single batch)
dds_d52 <- DESeqDataSetFromMatrix(
  countData = counts_d52,
  colData = meta_d52,
  design = ~ sex + age + cardiac_phenotype
)
vsd_d52 <- vst(dds_d52, blind = FALSE)
mat_d52 <- assay(vsd_d52)

run_wgcna_pipeline(
  expr_matrix = mat_d52,
  meta_df = meta_d52,
  wgcna_dir = wgcna_dir, 
  wgcna_plots_dir = file.path(wgcna_plots, "d52"),
  run_name = "d52", 
  fig_width = fig_width, 
  fig_height = fig_height, 
  fig_dpi = fig_dpi
)

write.csv(installed.packages(), "environment/R_packages.csv")
yaml::write_yaml(devtools::session_info(), "environment/sessionInfo.yaml")