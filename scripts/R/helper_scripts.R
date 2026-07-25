# Load config files
library(yaml)

path_config <- yaml::read_yaml("config/paths.yaml")

qc_dir <- path_config$qc
pca_blinded_to_design <- path_config$pca$blind_to_design
pca_design_batch_effect_removed <- path_config$pca$design_and_batch_effect_removed

marker_analysis_dir <- path_config$day_specific_marker_analysis

de_analysis_dir <- path_config$de_dir
de_plots <- path_config$de_plots

dir_names <- c(
  qc_dir, 
  pca_blinded_to_design, 
  pca_design_batch_effect_removed, 
  marker_analysis_dir,
  de_analysis_dir,
  de_plots
)
lapply(dir_names, function(dir_names){
  dir.create(dir_names, recursive = TRUE, showWarnings = FALSE)
})

plotting_config <- yaml::read_yaml("config/plotting.yaml")
fig_width <- plotting_config$figure_width
fig_height <- plotting_config$figure_height
fig_dpi <- plotting_config$dpi
pca_ntop <- plotting_config$PCA$ntop

# Convert metadata colums
# Categorical variables = Factor
# Continuous variables = Numeric
prepare_metadata_types <- function(metadata, factor_cols = NULL, numeric_cols = NULL) {

  metadata <- as.data.frame(metadata)
  
  # 1. Convert specified columns to factors
  if (!is.null(factor_cols)) {
    for (col in factor_cols) {
      if (col %in% colnames(metadata)) {
        metadata[[col]] <- as.factor(metadata[[col]])
      } else {
        warning(paste("Column", col, "not found in metadata. Skipping factor conversion."))
      }
    }
  }
  
  # 2. Convert specified columns to numeric
  if (!is.null(numeric_cols)) {
    for (col in numeric_cols) {
      if (col %in% colnames(metadata)) {
        metadata[[col]] <- as.numeric(as.character(metadata[[col]]))
      } else {
        warning(paste("Column", col, "not found in metadata. Skipping numeric conversion."))
      }
    }
  }
  
  return(metadata)
}

# Check Design Matrix
# Check whether the model matrix is full rank or not 
# (i.e. there are no collinearities between covariates in the design formula)
check_design_collinearity <- function(formula, data) {
  design_matrix <- model.matrix(formula, data = data)
  # Check rank
  is_full_rank <- qr(design_matrix)$rank == ncol(design_matrix) # QR decomposition to check rank
  cat("Design matrix full rank: ", is_full_rank, "\n")
  if (!is_full_rank) {
    cat("\nDetected linear dependencies:\n")
    lm_obj <- lm(rep(1, nrow(design_matrix)) ~ design_matrix) # Fit linear model to identify dependencies
    print(alias(lm_obj)) # Display linear dependencies
  } else {
    cat("No linear dependencies detected.\n")
  }
  invisible(design_matrix)
}

# Define color palettes
color_palettes <- list(
  condition = c("Control" = "#2ec4b6", "Patient" = "#e71d36"),
  day = c("D15" = "#ff9f1c", "D52" = "#4361ee"),
  sequencing_batch = c("Batch1" = "#7209b7", "Batch2" = "#f72585", "Batch3" = "#4cc9f0"),
  sex = c("M" = "#0077b6", "F" = "#ffb703"),
  cardiac_phenotype = c("Control" = "#2ec4b6", "CMP" = "#d90429", "NCMP" = "#ffb703")
)

# Custom theme
theme_custom <- function() {
  theme_minimal(base_size = 12, base_family = "Arial") +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
      plot.subtitle = element_text(size = 10, hjust = 0.5, color = "gray40", margin = margin(b = 15)),
      axis.title = element_text(face = "bold", size = 11),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold", size = 10),
      legend.text = element_text(size = 9),
      legend.background = element_rect(fill = "white", color = "gray90", linewidth = 0.5),
      panel.grid.major = element_line(color = "gray95"),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(fill = NA, color = "gray80", linewidth = 0.5)
    )
}

# Plot: PCA
plot_and_save_pca <- function(expr_matrix, metadata, top_n = pca_ntop, 
                                         color_by, shape_by = NULL, palettes, title, 
                                         pca_output_dir, filename) {
  
  suppressPackageStartupMessages({
    library(ggplot2)
    library(matrixStats)
    library(plotly)
    library(htmlwidgets)
  })
  
  expr_matrix <- as.matrix(expr_matrix)
  metadata <- metadata[colnames(expr_matrix), , drop = FALSE]
  
  topVarGenes <- order(matrixStats::rowVars(expr_matrix), decreasing = TRUE)[seq_len(top_n)]
  pca_res <- prcomp(t(expr_matrix[topVarGenes, ]))
  percent_var <- pca_res$sdev^2 / sum(pca_res$sdev^2)
  
  pca_data <- data.frame(
    Sample = colnames(expr_matrix),
    PC1 = pca_res$x[, 1],
    PC2 = pca_res$x[, 2],
    Color = metadata[[color_by]]
  )
  
  if (!is.null(shape_by)) {
    pca_data$Shape <- metadata[[shape_by]]
  }
  
  pca_data <- na.omit(pca_data)
  
  counts <- table(pca_data$Color)
  legend_labels <- paste0(names(palettes), " (n = ", counts[names(palettes)], ")")
  names(legend_labels) <- names(palettes)
  
  if (!is.null(shape_by)) {
    shape_counts <- table(pca_data$Shape)
    unique_shapes <- names(shape_counts)
    shape_labels <- paste0(unique_shapes, " (n = ", shape_counts[unique_shapes], ")")
    names(shape_labels) <- unique_shapes
    
    p <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Color, shape = Shape, label = Sample)) +
      geom_point(size = 3, alpha = 0.8) +
      scale_shape_manual(values = 15:(15 + length(unique_shapes) - 1), labels = shape_labels) +
      labs(shape = tools::toTitleCase(shape_by))
  } else {
    p <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Color, label = Sample)) +
      geom_point(size = 3, alpha = 0.8)
  }
  
  p <- p + 
    scale_color_manual(values = palettes, labels = legend_labels) +
    labs(
      title = title,
      subtitle = paste0("Top ", top_n, " most variable genes (VST normalized)"),
      x = paste0("PC1: ", round(percent_var[1] * 100, 1), "% variance"),
      y = paste0("PC2: ", round(percent_var[2] * 100, 1), "% variance"),
      color = tools::toTitleCase(color_by)
    ) + 
    theme_custom()
  
  p_interactive <- ggplotly(p, tooltip = c("label", "x", "y", "color", "shape"))
  
  full_path <- file.path(pca_output_dir, filename)
  
  htmlwidgets::saveWidget(p_interactive, file = paste0(full_path, ".html"), selfcontained = TRUE)
  ggsave(filename = paste0(full_path, ".png"), plot = p, width = fig_width, height = fig_height, dpi = fig_dpi)
  
  cat("Saved PCA plot to:", full_path, "\n")
  return(p_interactive)
}

# Plot: Volcano
volcano_plot <- function(res,
                         gene_label_col,
                         lfc_threshold = 1,
                         padj_threshold = 0.05,
                         top_n = 10,
                         base_size = 14) {
    
    suppressPackageStartupMessages({
        library(dplyr)
        library(ggplot2)
        library(ggrepel)
    })

    vol_data <- res |>
        filter(!is.na(padj)) |> 
        mutate(Expression = case_when(
        log2FoldChange >= lfc_threshold & padj <= padj_threshold ~ "Upregulated",
        log2FoldChange <= -lfc_threshold & padj <= padj_threshold ~ "Downregulated",
        TRUE ~ "Not significant"
        ))

    top_up <- vol_data |>
        filter(Expression == "Upregulated") |>
        arrange(padj) |>
        head(top_n)
    
    top_down <- vol_data |>
        filter(Expression == "Downregulated") |>
        arrange(padj) |>
        head(top_n)
    
    top_genes <- bind_rows(top_up, top_down)

    p <- ggplot(vol_data, aes(x = log2FoldChange, y = -log10(padj))) +
        geom_point(aes(color = Expression)) +
        geom_text_repel(
        data = top_genes,
        aes(label = .data[[gene_label_col]]),
        size = 4,
        max.overlaps = 15
        ) +
        scale_color_manual(values = c(
        "Upregulated" = "#D55E00",
        "Downregulated" = "#0072B2",
        "Not significant" = "gray70"
        )) +
        scale_x_continuous(name = "Log2 fold change") +
        scale_y_continuous(name = "-Log10 adjusted p-value") +
        geom_hline(yintercept = -log10(padj_threshold), linetype = 2, color = "black") +
        geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), linetype = 2, color = "black") +
        theme_classic(base_size = base_size) +
        theme(
        panel.grid = element_blank(),
        plot.background = element_rect(fill = "white"),
        legend.position = "right"
        )
    
    return(p)
}

# DGE Wrapper
dge <- function(counts, meta, design, comparison, filename, filename_volcano,
                lfc_threshold = 1, padj_threshold = 0.05, top_n = 10) {
    
    suppressPackageStartupMessages({
        library(ashr)
        library(DESeq2)
        library(tibble)
        library(writexl)
    })

    check_design_collinearity(design, meta)
  
    dds <- DESeqDataSetFromMatrix(countData = counts,
                                    colData = meta,
                                    design = design)
    dds <- DESeq(dds, parallel = FALSE)
    print(resultsNames(dds))
    
    res <- lfcShrink(dds, contrast = comparison, type = "ashr") |>
    as.data.frame() |>
    rownames_to_column("gene_names")

    resOrdered <- res[order(res$padj), ]
    write_xlsx(resOrdered, filename)

    volcano <- volcano_plot(resOrdered,
                            gene_label_col = "gene_names",
                            lfc_threshold = lfc_threshold,
                            padj_threshold = padj_threshold,
                            top_n = top_n)
    ggsave(
        filename = filename_volcano,
        plot = volcano,
        device = "png",
        height = fig_height + 3,
        width = fig_width + 8,
        dpi = fig_dpi
    )

    return(list(
    dds = dds,
    results = resOrdered
  ))
}

dge_interactive <- function(counts, meta, design, filename, filename_volcano,
                lfc_threshold = 1, padj_threshold = 0.05, top_n = 10) {
    
    suppressPackageStartupMessages({
        library(DESeq2)
        library(tibble)
        library(writexl)
    })

    dds <- DESeqDataSetFromMatrix(countData = counts,
                                    colData = meta,
                                    design = design)
    dds <- DESeq(dds, parallel = FALSE)

    save_dds <- readline(prompt = "Save DESeqDataSet object? (yes/no): ")
    if (tolower(save_dds) == "yes") {
        dds_filename <- readline(prompt = "Enter filename to save DESeqDataSet object (e.g., dds.rds): ")
        saveRDS(dds, file.path(DIR_RDS, dds_filename))
    }
    
    cat("\nCoefficients:\n")
    print(resultsNames(dds))

    mode_choice <- readline(prompt = "\nUse 'coef' or 'contrast'? ")
    
    if (tolower(mode_choice) == "coef") {
        coef_choice <- readline(prompt = "Enter the coefficient name: ")
        res <- lfcShrink(dds, coef = coef_choice, type = "apeglm") |>
        as.data.frame() |>
        rownames_to_column("gene_names")
        
    } else if (tolower(mode_choice) == "contrast") {
        cat("\nEnter contrast as a single R expression.\n")
        cat("Examples:\n")
        cat("# Biological Question                               | Intercept Model (~ genotype + cond + g:c)                    | No-Intercept Model (~ 0 + group)\n")
        cat("# --------------------------------------------------------------------------------------------------------------------------\n")
        cat("# Condition effect in Genotype I (B vs A in I)       | results(dds, name=\"condition_B_vs_A\")                     | results(dds, contrast=list(\"groupI_B\", \"groupI_A\"))\n")
        cat("# Condition effect in Genotype II (B vs A in II)     | results(dds, list(c(\"condition_B_vs_A\", \"genotypeII.conditionB\"))) | results(dds, contrast=list(\"groupII_B\", \"groupII_A\"))\n")
        cat("# Interaction effect (Is B vs A different in II vs I?) | results(dds, name=\"genotypeII.conditionB\")               | results(dds, contrast=list(c(\"groupII_B\", \"groupI_A\"), c(\"groupII_A\", \"groupI_B\")))\n")
        cat("# ---------------------------------------------------------------------------\n")
        cat("Wrap the contrast in list(), e.g. list(\"Condition_Treated_vs_Control\") or list(\"Batch1.ConditionControl\", \"Batch9.ConditionControl\")\n\n")
        
        contrast_input <- readline(prompt = "Enter your contrast: ")
        contrast_list <- eval(parse(text = contrast_input))
        
        res <- lfcShrink(dds, contrast = contrast_list, type = "ashr") |>
        as.data.frame() |>
        rownames_to_column("gene_names")
        
    } else {
        stop("Invalid input")
    }

    resOrdered <- res[order(res$padj), ]
    write_xlsx(resOrdered, filename)

    volcano <- volcano_plot(resOrdered,
                            gene_label_col = "gene_names",
                            lfc_threshold = lfc_threshold,
                            padj_threshold = padj_threshold,
                            top_n = top_n)
    ggsave(
        filename = filename_volcano,
        plot = volcano,
        device = "jpeg",
        units = "in",
        height = fig_height + 3,
        width = fig_width + 8,
        dpi = fig_dpi
    )

    return(resOrdered)
}
