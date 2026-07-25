# Differential expression analysis

# # Activate project-specific renv environment
renv::load("scripts/R")

# Activate helper scripts
source("scripts/R/helper_scripts.R")

# Load required packages
library(tidyverse)

# Load Processed QCed data
rds_path <- "data/processed_data_batch_effect_corrected_qced_samples.rds"
obj <- readRDS(rds_path)

counts <- obj$filtered_counts_samples_removed
metadata <- obj$metadata_samples_removed

cat("Input counts matrix:", nrow(counts), "genes x", ncol(counts), "samples\n")
cat("Input metadata:", nrow(metadata), "samples x", ncol(metadata), "variables\n")

# Defining comparisons
comparisons <- list(
  # 27 Controls (10 F, 17 M)
  # 34 Patients (34 M)
  list(
    name = "D15_Patient_vs_Control",
    subset_expr = quote(day == "D15"),
    design = ~ sequencing_batch + sex + age + condition,
    contrast = c("condition", "Patient", "Control"),
    ref_level = c("condition" = "Control")
  ),
  # 27 Controls (10 F, 17 M)
  # 20 CMP (All M)
  list(
    name = "D15_CMP_vs_Control",
    subset_expr = quote(day == "D15" & cardiac_phenotype != "NCMP"),
    design = ~ sequencing_batch + sex + age + cardiac_phenotype,
    contrast = c("cardiac_phenotype", "CMP", "Control"),
    ref_level = c("cardiac_phenotype" = "Control")
  ),
  # Not using the single Day 15 sample sequenced in Batch3
  # 27 Controls (10 F, 17 M)
  # 13 CMP (All M)
  list(
    name = "D15_NCMP_vs_Control",
    subset_expr = quote(day == "D15" & cardiac_phenotype != "CMP"  & sample_id != "ATC198D15_S33"),
    design = ~ sequencing_batch + sex + age + cardiac_phenotype,
    contrast = c("cardiac_phenotype", "NCMP", "Control"),
    ref_level = c("cardiac_phenotype" = "Control")
  ),
  # 14 Controls (10 F, 4 M)
  # 15 Patients (15 M)
  list(
    name = "D52_Patient_vs_Control",
    subset_expr = quote(day == "D52"),
    design = ~ sex + age + condition,
    contrast = c("condition", "Patient", "Control"),
    ref_level = c("condition" = "Control")
  ),
  # 14 Controls (10 F, 4 M)
  # 8 CMP (All M)
  list(
    name = "D52_CMP_vs_Control",
    subset_expr = quote(day == "D52" & cardiac_phenotype != "NCMP"),
    design = ~ sex + age + cardiac_phenotype,
    contrast = c("cardiac_phenotype", "CMP", "Control"),
    ref_level = c("cardiac_phenotype" = "Control")
  ),
  # 14 Controls (10 F, 4 M)
  # 7 NCMP (All M)
  list(
    name = "D52_NCMP_vs_Control",
    subset_expr = quote(day == "D52" & cardiac_phenotype != "CMP"),
    design = ~ sex + age + cardiac_phenotype,
    contrast = c("cardiac_phenotype", "NCMP", "Control"),
    ref_level = c("cardiac_phenotype" = "Control")
  ),
  # Not using the single Day 15 sample sequenced in Batch3
  # 20 CMP
  # 13 NCMP
  # All M
  list(
    name = "D15_CMP_vs_NCMP",
    subset_expr = quote(day == "D15" & condition == "Patient" & sample_id != "ATC198D15_S33"),
    design = ~ sequencing_batch + age + cardiac_phenotype,
    contrast = c("cardiac_phenotype", "CMP", "NCMP"),
    ref_level = c("cardiac_phenotype" = "NCMP")
  ),
  # 8 CMP
  # 7 NCMP
  # All M
  list(
    name = "D52_CMP_vs_NCMP",
    subset_expr = quote(day == "D52" & condition == "Patient"),
    design = ~ age + cardiac_phenotype,
    contrast = c("cardiac_phenotype", "CMP", "NCMP"),
    ref_level = c("cardiac_phenotype" = "NCMP")
  ),
  # 34 Day 15 P (20 CMP, 14 NCMP)
  # 15 Day 52 P (8 CMP, 7 NCMP)
  # All M
  list(
    name = "D52_Patient_vs_D15_Patient",
    subset_expr = quote(condition == "Patient"),
    design = ~ sequencing_batch + age + day,
    contrast = c("day", "D52", "D15"),
    ref_level = c("day" = "D15")
  ),
  # 20 Day 15 CMP
  # 8 Day 52 CMP
  # All M
  # Day 52 CMP confound with batch
  list(
    name = "D52_CMP_vs_D15_CMP",
    subset_expr = quote(cardiac_phenotype == "CMP"),
    design = ~ age + day,
    contrast = c("day", "D52", "D15"),
    ref_level = c("day" = "D15")
  ),
  # 14 Day 15 NCMP
  # 7 Day 52 NCMP
  # All M
  list(
    name = "D52_NCMP_vs_D15_NCMP",
    subset_expr = quote(cardiac_phenotype == "NCMP"),
    design = ~ sequencing_batch + age + day,
    contrast = c("day", "D52", "D15"),
    ref_level = c("day" = "D15")
  )
)

# Looping through comparisons and performing differential expression
for (comp in comparisons) {
  cat("\n=========================================\n")
  cat("Running Comparison:", comp$name, "\n")
  
  # Filter and subset
  subset_meta <- metadata |> 
    dplyr::filter(eval(comp$subset_expr)) |>
    droplevels()
  
  subset_counts <- counts[, subset_meta$sample_id]
  
  cat("Subset dimensions:", nrow(subset_counts), "genes x", ncol(subset_counts), "samples\n")
  
  # Set Reference Levels
  for (var in names(comp$ref_level)) {
    ref_val <- comp$ref_level[var]
    subset_meta[[var]] <- relevel(factor(subset_meta[[var]]), ref = ref_val)
    cat("Setting reference level for", var, "to:", ref_val, "\n")
  }
  
  # Running differential expression and generating volcano plot
  dge(
    counts = subset_counts, 
    meta = subset_meta, 
    design = comp$design, 
    comparison = comp$contrast, 
    filename = file.path(de_analysis_dir, paste0(comp$name, ".xlsx")), 
    filename_volcano = file.path(de_plots, paste0(comp$name, ".png"))
  )
}

write.csv(installed.packages(), "environment/R_packages.csv")
yaml::write_yaml(devtools::session_info(), "environment/sessionInfo.yaml")