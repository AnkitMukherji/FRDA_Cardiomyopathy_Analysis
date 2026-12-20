# FRDA Cardiomyopathy: RNA-seq Across Cardiac Maturation

A study-specific RNA-seq workflow for **human iPSC-derived cardiomyocytes at Day 15 and Day 52**, examining transcriptional differences associated with Friedreich ataxia and heterogeneous cardiac involvement.

The biological focus is the relationship between FXN deficiency, cardiac maturation, and susceptibility to cardiomyopathy. The analysis connects sequencing QC with expression modeling, pathway interpretation, and co-expression networks.

## Folder guides

- [scripts](scripts/README.md)

## Workflow

`Sequencing → read QC → alignment → gene counts → sample QC/PCA → maturation markers → differential expression → pathways → WGCNA`

| Stage | Files |
| --- | --- |
| Sequencing processing | [scripts/bash/](scripts/bash/): DRAGEN BCL conversion, FastQC/fastp, DRAGEN or STAR mapping, RSeQC, featureCounts, Qualimap, MultiQC, and rRNA summaries |
| Count/metadata preparation | [01_data_preprocessing.R](scripts/R/01_data_preprocessing.R) |
| Technical and biological structure | [02_qc_and_pca.R](scripts/R/02_qc_and_pca.R), [03_maturation_marker_analysis.R](scripts/R/03_maturation_marker_analysis.R) |
| Expression and mechanisms | [04_differential_expression.R](scripts/R/04_differential_expression.R), [05_pathway_analysis.R](scripts/R/05_pathway_analysis.R), [06_wgcna_analysis.R](scripts/R/06_wgcna_analysis.R) |
| Shared functions | [helper_scripts.R](scripts/R/helper_scripts.R) |

## Inputs and environment

The preprocessing code expects featureCounts tables and a metadata workbook named `metadata_clean.xlsx` with sheet `Metadata_Clean`. Metadata includes sample ID, condition, differentiation day, sequencing batch, sex, cardiac phenotype, donor ID, age, and allele-size fields.

R package versions are recorded in [scripts/R/renv.lock](scripts/R/renv.lock). Additional environment records are in [environment/](environment/).

From an R session at the repository root:

```r
renv::restore(project = "scripts/R")
```

The scripts expect **`config/paths.yaml` and `config/plotting.yaml`**, which are absent from this checkout. Supply these configuration files and study inputs, inspect the path keys in the helper script, and adapt the Bash paths/tool installations before execution. DRAGEN stages require access to the relevant platform; STAR is supplied as a separate mapping script. Review which mapping route applies to your data.

## Outputs and interpretation

The workflow writes processed expression objects, QC/PCA visualizations, differential-expression workbooks and volcano plots, enrichment tables/figures, and network analyses.

Interpret disease and cardiac-phenotype contrasts alongside differentiation day, donor structure, and sequencing batch. Repeated donor measurements need an appropriate design; apparent maturation differences may affect disease contrasts. Enrichment and co-expression nominate candidate mechanisms rather than demonstrating them.

Related project: [FRDA blood-transcriptomics study](https://github.com/AnkitMukherji/FRDA_Biomarker_Study_From_Blood_Transcriptomics) and [FXN isoform analysis](https://github.com/AnkitMukherji/Isoform-level-analysis-of-Friedreich-Ataxia).
