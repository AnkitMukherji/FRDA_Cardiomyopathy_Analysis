# Sequencing, alignment and counting

Inspect tool installations, genome/annotation inputs and study-specific paths before running these Bash scripts. Use the relevant alignment route in step 04. Some QC reports can be generated independently once the required files exist.

## Script and notebook guide

| File | Purpose |
| --- | --- |
| [`01_dragen_bcl_to_fastq.sh`](01_dragen_bcl_to_fastq.sh) | Converts sequencing-run BCL files to sample FASTQs with DRAGEN. |
| [`02_fastqc_of_fastq_files.sh`](02_fastqc_of_fastq_files.sh) | Runs FastQC on input FASTQs. |
| [`03_fastp_trimming_and_fastqc.sh`](03_fastp_trimming_and_fastqc.sh) | Uses fastp for read trimming and runs FastQC on the trimmed reads. |
| [`04_dragen_rna_mapping.sh`](04_dragen_rna_mapping.sh) | Alternative alignment route using DRAGEN RNA alignment. |
| [`04_star_rna_mapping.sh`](04_star_rna_mapping.sh) | Alternative alignment route using STAR. |
| [`05_strandedness_rseqc.sh`](05_strandedness_rseqc.sh) | Uses RSeQC to infer strandedness from alignments and the configured gene model. |
| [`06_feature_counts.sh`](06_feature_counts.sh) | Runs featureCounts to produce gene-level count tables. |
| [`07_qualimap.sh`](07_qualimap.sh) | Runs Qualimap QC for RNA-seq alignments. |
| [`08_MultiQC.sh`](08_MultiQC.sh) | Aggregates available QC reports with MultiQC. |
| [`09_qualimap_summary.sh`](09_qualimap_summary.sh) | Collects Qualimap summaries for review across samples. |
| [`10_rRNA_count.sh`](10_rRNA_count.sh) | Counts alignments assigned to ribosomal RNA using the configured inputs. |

[Repository overview](../../README.md)
