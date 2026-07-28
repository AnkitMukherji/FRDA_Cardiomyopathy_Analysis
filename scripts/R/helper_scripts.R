# Load config files
library(yaml)

path_config <- yaml::read_yaml("config/paths.yaml")

# QC
qc_dir <- path_config$qc
pca_blinded_to_design <- path_config$pca$blind_to_design
pca_design_batch_effect_removed <- path_config$pca$design_and_batch_effect_removed

# Marker analysis
marker_analysis_dir <- path_config$day_specific_marker_analysis

# Differential Expression analysis
de_analysis_dir <- path_config$de_dir
de_plots <- path_config$de_plots

# Pathway analysis
go_enrichment_dir <- path_config$go_enrichment_dir
go_enrichment_plots <- path_config$go_enrichment_plots
gsea_enrichment_dir <- path_config$gsea_enrichment_dir
gsea_enrichment_bubble_plots <- path_config$gsea_enrichment_bubble_plots
gsea_enrichment_running_score_plots <- path_config$gsea_enrichment_running_score_plots

dir_names <- c(
  qc_dir, 
  pca_blinded_to_design, 
  pca_design_batch_effect_removed, 
  marker_analysis_dir,
  de_analysis_dir,
  de_plots,
  go_enrichment_dir,
  go_enrichment_plots,
  gsea_enrichment_dir,
  gsea_enrichment_bubble_plots,
  gsea_enrichment_running_score_plots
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

# Analysis: GO Enrichment
go_all_enrichment <- function(
    dge_result,
    output_dir,
    output_plots_dir,
    output_filename,
    pval = 0.05,
    qval = 0.20,
    top_terms = 20
){

    suppressPackageStartupMessages({
        library(clusterProfiler)
        library(org.Hs.eg.db)
        library(openxlsx)
        library(tidyverse)
    })

    up_genes <- dge_result |>
        filter(log2FoldChange > 0, padj < pval, !is.na(gene_names), gene_names != "") |>
        pull(gene_names) |>
        unique()

    down_genes <- dge_result |>
        filter(log2FoldChange < 0, padj < pval, !is.na(gene_names), gene_names != "") |>
        pull(gene_names) |>
        unique()

    cat("Upregulated genes:", length(up_genes), "\n")
    cat("Downregulated genes:", length(down_genes), "\n\n")

    gene_lists <- list(
        Up = up_genes,
        Down = down_genes
    )

    onts <- c("BP","CC","MF")

    GO_results <- list()

    # Loop over Up/Down
    for(direction in names(gene_lists)){

        genes <- gene_lists[[direction]]

        if(length(genes) < 5){
            cat(direction, ": Too few genes. Skipping.\n")
            next
        }

        GO_results[[direction]] <- list()

        # Loop over GO ontology
        for(go_term in onts){

            cat("Running", direction, go_term, "\n")

            ego <- tryCatch({
                enrichGO(
                    gene = genes,
                    OrgDb = org.Hs.eg.db,
                    keyType = "SYMBOL",
                    ont = go_term,
                    pAdjustMethod = "BH",
                    pvalueCutoff = pval,
                    qvalueCutoff = qval,
                    readable = TRUE
                )
            }, error = function(e){
                message("Error: ", e$message)
                return(NULL)
            })

            GO_results[[direction]][[go_term]] <- ego

            if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
              cat(direction, go_term, ": No enriched GO terms.\n")
              next
            }
          
            go_df <- as.data.frame(ego)

            if(nrow(go_df) == 0){
                cat("No enriched terms.\n")
                next
            }

            excel_file <- file.path(output_dir, paste0(output_filename, "_", direction, "_", go_term, "_GO.xlsx"))
            write.xlsx(go_df, excel_file, overwrite = TRUE)

            # Plotting dataframe
            plot_df <- go_df |>
                mutate(
                  GeneRatio_num = as.numeric(sub("/.*","",GeneRatio)) / as.numeric(sub(".*/","",GeneRatio)),
                  Description_short = stringr::str_trunc(Description, width = 45)
                ) |>
                arrange(p.adjust) |>
                slice_head(n = top_terms)

            # Bubble plot
            p <- ggplot(plot_df, 
              aes(x = GeneRatio_num, y = reorder(Description_short, GeneRatio_num), size = Count, colour = -log10(p.adjust))
            ) +
                geom_point() +
                scale_colour_gradient(
                    low = "red",
                    high = "blue",
                    trans = "reverse",
                    name = "Adjusted\np-value"
                ) +
                labs(title = paste(output_filename, "-", direction, "-", go_term),
                    x = "Gene Ratio",
                    y = NULL,
                    size = "Gene Count"
                ) +
                theme_bw(base_size = 12) +
                theme(
                    plot.title = element_text(face = "bold"),
                    axis.text.y = element_text(size = 9)
                )

            png_file <- file.path(output_plots_dir,
                paste0(output_filename, "_", direction, "_", go_term, "_GO.png"))

            ggsave(
                png_file,
                p,
                width = fig_width + 3,
                height = fig_height + 1,
                dpi = fig_dpi
            )

            cat("Saved:", basename(excel_file), "\n")
            cat("Saved:", basename(png_file), "\n\n")
        }
    }
    return(GO_results)
}

# Analysis: GSEA
run_multi_gsea <- function(
    dge_result,
    sets = c(
        "CP:KEGG_LEGACY", "CP:KEGG_MEDICUS", "CP:REACTOME",
        "TFT:GTRD", "TFT:TFT_LEGACY", "GO:BP",
        "GO:CC", "GO:MF", "IMMUNESIGDB"
    ),
    output_dir,
    output_bubble_plots_dir,
    output_running_score_plots_dir,
    output_filename,
    species = "Homo sapiens",
    minGSize = 10,
    maxGSize = 500,
    pval = 0.05,
    top_terms = 20,
    top_running = 10
){

    suppressPackageStartupMessages({
        library(clusterProfiler)
        library(enrichplot)
        library(msigdbr)
        library(openxlsx)
        library(tidyverse)
    })

    # Ranked gene list
    filtered_df <- dge_result |>
        dplyr::filter(
            !is.na(gene_names),
            !is.na(log2FoldChange),
            !is.na(padj)
        ) |>
        dplyr::distinct(gene_names, .keep_all = TRUE)

    # Replacing padj = 0 with a minimum value to prevent error while log conversion
    filtered_df$padj[filtered_df$padj == 0] <- .Machine$double.xmin
    # Ranking metric: sign(LFC) x –log10(padj)
    ranking_vector <- sign(filtered_df$log2FoldChange) * -log10(filtered_df$padj)
    names(ranking_vector) <- filtered_df$gene_names
    ranking_vector <- ranking_vector[is.finite(ranking_vector)]
    # Adding tiny jitter only if ties are present
    if(any(duplicated(ranking_vector))){
        ranking_vector <- ranking_vector + rnorm(length(ranking_vector),0,1e-8)
    }

    ranking_vector <- sort(ranking_vector, decreasing = TRUE)


    # Download MSigDB collections
    gene_sets <- lapply(setNames(sets, sets), function(x){
        msigdbr(species = species, subcollection = x)
    })

    gene_sets <- lapply(gene_sets,function(x){
        x |> dplyr::filter(gene_symbol %in% names(ranking_vector))
    })

    # Run GSEA
    GSEA_results <- list()

    for(set_name in names(gene_sets)){
        
      message("\nRunning ", set_name)
      gs_df <- gene_sets[[set_name]]

      gsea_res <- tryCatch({
          GSEA(
              geneList = ranking_vector,
              TERM2GENE = gs_df |> dplyr::select(gs_name,gene_symbol),
              minGSSize = 10,
              maxGSSize = 500,
              pvalueCutoff = pval,
              pAdjustMethod = "BH",
              eps = 0,
              seed = TRUE,
              nPermSimple = 10000
          )
        }, error=function(e){
            message(e$message)
            return(NULL)
        })

        if(is.null(gsea_res))
            next

        res_df <- as.data.frame(gsea_res)

        if(nrow(res_df)==0){
            message("No significant pathways.")
            next
        }

        GSEA_results[[gsub(":","_",set_name)]] <- gsea_res

        excel_file <- file.path(output_dir, paste0(output_filename, "_", gsub(":","_",set_name), ".xlsx"))
        write.xlsx(res_df, excel_file, overwrite = TRUE)

        # Bubble plot
        plot_df <- res_df |>
            dplyr::arrange(p.adjust) |>
            dplyr::slice_head(n=top_terms) |>
            dplyr::mutate(
              Description = stringr::str_trunc(Description, 50),
              logFDR = -log10(p.adjust)
            )

        p <- ggplot(
            plot_df,
            aes(
                x = NES,
                y = reorder(Description,NES),
                size = setSize,
                colour = logFDR
            )
        ) +
            geom_point() +
            scale_colour_gradient(
                low="blue",
                high="red",
                name="-log10(FDR)"
            ) +
            theme_bw() +
            labs(
                title=set_name,
                x="Normalized Enrichment Score",
                y=NULL,
                size="Gene Set Size"
            )

        ggsave(
            file.path(output_bubble_plots_dir, paste0(output_filename, "_", gsub(":","_",set_name), "_Bubble.png")),
            p,
            width=fig_width+3,
            height=fig_height+1,
            dpi=fig_dpi
        )

        # Running score plots
        top_up <- res_df |>
            dplyr::filter(NES > 0) |>
            dplyr::arrange(p.adjust) |>
            dplyr::slice_head(n = top_running)

        top_down <- res_df |>
            dplyr::filter(NES < 0) |>
            dplyr::arrange(p.adjust) |>
            dplyr::slice_head(n = top_running)

        top_ids <- c(top_up$ID, top_down$ID)

        for(i in seq_along(top_ids)){

            pathway <- top_ids[i]
            p_run <- gseaplot2(
                gsea_res,
                geneSetID = pathway,
                title = res_df$Description[match(pathway, res_df$ID)]
            )

            ggsave(file.path(output_running_score_plots_dir, 
              paste0(output_filename, "_", gsub(":","_",set_name), "_Running_Score_", pathway, ".png")),
                p_run,
                width=fig_width+3,
                height=fig_height+1,
                dpi=fig_dpi
            )
        }
        message("Finished ", set_name)
    }
    return(GSEA_results)
}