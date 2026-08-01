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

# WGCNA
wgcna_dir <- path_config$wgcna_dir
wgcna_plots <- path_config$wgcna_plots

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
  gsea_enrichment_running_score_plots,
  wgcna_dir,
  wgcna_plots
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

# Enrichr enrich
run_enrichr_analysis <- function(
    gene_list_by_module, 
    output_dir, 
    plots_dir, 
    run_name, 
    dbs = c(
      "ClinVar_2025",
      "GWAS_Catalog_2025",
      "GO_Biological_Process_2025",
      "GO_Cellular_Component_2025",
      "GO_Molecular_Function_2025",
      "Reactome_Pathways_2024",
      "WikiPathways_2024_Human",
      "KEGG_2019_Human"
    ),
    fig_width = fig_width + 3,
    fig_height = fig_height + 1,
    fig_dpi = fig_dpi
) {

  suppressPackageStartupMessages({
    library(enrichR)
    library(ggplot2)
    library(openxlsx)
  })
  
  websiteLive <- getOption("enrichR.live")
  if (!websiteLive) {
    cat("Enrichr server is not reachable. Skipping Enrichr analysis.\n")
    return(invisible(NULL))
  }
  
  setEnrichrSite("Enrichr") # Human genes
  
  enrichr_results <- list()
  
  for (mod in names(gene_list_by_module)) {
    genes_in_module <- gene_list_by_module[[mod]]
    if (length(genes_in_module) < 5) {
      cat("Module", mod, "has fewer than 5 genes. Skipping Enrichr.\n")
      next
    }
    
    cat("Running Enrichr for Module:", mod, "\n")
    enrichr_enrich <- tryCatch({
      enrichr(genes_in_module, dbs)
    }, error = function(e) {
      cat("Error running enrichr for module", mod, ":", e$message, "\n")
      return(NULL)
    })
    
    if (is.null(enrichr_enrich)) next
    
    for (db in names(enrichr_enrich)) {
      df <- enrichr_enrich[[db]]
      if (nrow(df) > 0 && any(df$Adjusted.P.value < 0.05)) {
        sheet_key <- substr(paste0("M", mod, "_", db), 1, 31)
        enrichr_results[[sheet_key]] <- df
        
        # Save enrichment plot
        p <- plotEnrich(
          df, 
          showTerms = 20, 
          y = "Count", 
          orderBy = "P.value", 
          title = paste0("Enrichr ", db, " - Module ", mod, " (", run_name, ")")
        ) + theme_minimal()
        
        plot_file <- file.path(
          plots_dir, 
          paste0("Enrichr_", run_name, "_Mod_", mod, "_", gsub(" ", "_", tolower(db)), ".png")
        )
        ggsave(plot_file, plot = p, width = fig_width, height = fig_height, dpi = fig_dpi)
      }
    }
  }
  
  if (length(enrichr_results) > 0) {
    excel_path <- file.path(output_dir, paste0("WGCNA_", run_name, "_enrichr_all_modules.xlsx"))
    write.xlsx(enrichr_results, excel_path, overwrite = TRUE)
    cat("Enrichr results saved to:", excel_path, "\n")
  } else {
    cat("No significant Enrichr results found across modules.\n")
  }
}

# Analysis: WGCNA
run_wgcna_pipeline <- function(
    expr_matrix, 
    meta_df, 
    wgcna_dir, 
    wgcna_plots_dir, 
    run_name,
    fig_width,
    fig_height,
    fig_dpi,
    save_bnet = TRUE) {
  
  suppressPackageStartupMessages({
    library(ggplot2)
    library(openxlsx)
    library(tidyverse)
    library(WGCNA)
  })
  
  options(stringsAsFactors = FALSE)
  enableWGCNAThreads()

  dir.create(wgcna_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(wgcna_plots_dir, showWarnings = FALSE, recursive = TRUE)
  
  cat("\n=========================================================================\n")
  cat("STARTING WGCNA PIPELINE FOR RUN:", run_name, "\n")
  cat("=========================================================================\n")
  
  # A. Filter to top 5,000 most variable genes (based on MAD)
  cat("Filtering to top 5,000 most variable genes (MAD)...\n")
  keep <- rowMeans(expr_matrix) > 5
  expr_matrix <- expr_matrix[keep, ]
  mads <- apply(expr_matrix, 1, mad)
  select_genes <- order(mads, decreasing = TRUE)[1:min(5000, nrow(expr_matrix))]
  expr_matrix_filtered <- expr_matrix[select_genes, ]
  
  # Transpose expression matrix for WGCNA (samples in rows, genes in columns)
  datExpr <- t(expr_matrix_filtered)
  cat("Filtered Expression Matrix Dimensions:", nrow(datExpr), "samples x", ncol(datExpr), "genes\n")
  
  # B. Run goodSamplesGenes check
  gsg <- goodSamplesGenes(datExpr, verbose = 3)
  if (!gsg$allOK) {
    if (sum(!gsg$goodGenes) > 0)
      printFlush(paste("Removing genes:", paste(colnames(datExpr)[!gsg$goodGenes], collapse = ", ")))
    if (sum(!gsg$goodSamples) > 0)
      printFlush(paste("Removing samples:", paste(rownames(datExpr)[!gsg$goodSamples], collapse = ", ")))
    
    datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
    meta_df <- meta_df[match(rownames(datExpr), meta_df$sample_id), ]
  }
  
  # C. pickSoftThreshold
  cat("Performing scale-free topology soft-thresholding analysis...\n")
  powers <- c(1:10, seq(from = 12, to = 50, by = 2))
  sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 5, networkType = "signed")
  
  # Generate scale-free topology diagnostic plot
  sft_plot_file <- file.path(wgcna_plots_dir, paste0("WGCNA_", run_name, "_scale_free_topology.png"))
  png(sft_plot_file, width = (fig_width + 3) * fig_dpi, height = fig_height * fig_dpi, res = fig_dpi)
  par(mfrow = c(1, 2))
  cex1 <- 0.9
  
  # Fit plot
  plot(sft$fitIndices$Power, -sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq,
       xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit, signed R^2", type = "n",
       main = paste("Scale independence -", run_name))
  text(sft$fitIndices$Power, -sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq,
       labels = sft$fitIndices$Power, cex = cex1, col = "red")
  abline(h = 0.85, col = "blue")
  
  # Mean connectivity plot
  plot(sft$fitIndices$Power, sft$fitIndices$mean.k.,
       xlab = "Soft Threshold (power)", ylab = "Mean Connectivity", type = "n",
       main = paste("Mean connectivity -", run_name))
  text(sft$fitIndices$Power, sft$fitIndices$mean.k.,
       labels = sft$fitIndices$Power, cex = cex1, col = "red")
  dev.off()
  
  # Determine power programmatically
  idx <- which(sft$fitIndices$SFT.R.sq >= 0.85)
  if (length(idx) > 0) {
    power <- sft$fitIndices$Power[min(idx)]
  } else {
    idx <- which(sft$fitIndices$SFT.R.sq >= 0.80)
    if (length(idx) > 0) {
      power <- sft$fitIndices$Power[min(idx)]
    } else {
      power <- 12 # WGCNA default signed power for N < 130 samples
      cat("SFT fit did not reach 0.80. Falling back to default power:", power, "\n")
    }
  }
  cat("Selected soft-thresholding power:", power, "\n")
  
  # D. blockwiseModules detection
  cat("Constructing network and detecting co-expression modules...\n")
  bnet <- blockwiseModules(
    datExpr,
    power = min(power, 29),
    networkType = "signed",
    TOMType = "signed",
    minModuleSize = 50,
    mergeCutHeight = 0.20,
    maxBlockSize = 6000,
    numericLabels = TRUE,  # 0 = grey
    randomSeed = 1234,
    saveTOMs = FALSE,
    verbose = 3
  )
  
  # Save the bnet object to avoid recomputing later
  if (save_bnet) {
    bnet_file <- file.path(wgcna_dir, paste0("WGCNA_", run_name, "_bnet.rds"))
    saveRDS(bnet, bnet_file)
    cat("Saved bnet network object to:", bnet_file, "\n")
  }
  
  cat("Modules detected (numeric labels):\n")
  print(table(bnet$colors))
  
  # Plot gene dendrogram
  dendro_plot_file <- file.path(wgcna_plots_dir, paste0("WGCNA_", run_name, "_gene_dendrogram.png"))
  png(dendro_plot_file, width = (fig_width + 1) * fig_dpi, height = (fig_height + 1) * fig_dpi, res = fig_dpi)
  plotDendroAndColors(
    bnet$dendrograms[[1]], 
    labels2colors(bnet$colors[bnet$blockGenes[[1]]]),
    "Module colors",
    dendroLabels = FALSE, hang = 0.03,
    addGuide = TRUE, guideHang = 0.05,
    main = paste("Cluster Dendrogram & Modules -", run_name)
  )
  dev.off()
  
  # E. Relate Modules to Traits
  cat("Correlating modules with trait matrix...\n")
  meta_matched <- meta_df[match(rownames(datExpr), meta_df$sample_id), ]
  
  traits_df <- data.frame(
    row.names = meta_matched$sample_id,
    condition = as.numeric(meta_matched$condition == "Patient"),
    is_CMP = as.numeric(meta_matched$cardiac_phenotype == "CMP"),
    is_NCMP = as.numeric(meta_matched$cardiac_phenotype == "NCMP"),
    sex = as.numeric(meta_matched$sex == "M"),
    age = as.numeric(meta_matched$age),
    LA = as.numeric(meta_matched$LA),
    UA = as.numeric(meta_matched$UA)
  )
  
  if ("day" %in% colnames(meta_matched) && length(unique(meta_matched$day)) > 1) {
    traits_df$day <- as.numeric(meta_matched$day == "D52")
  }
  
  MEs <- bnet$MEs
  moduleTraitCor <- cor(MEs, traits_df, use = "pairwise.complete.obs")
  moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(datExpr))
  
  # Save Module-Trait Correlations and P-values
  cor_df <- as.data.frame(moduleTraitCor) |> rownames_to_column("Module")
  pval_df <- as.data.frame(moduleTraitPvalue) |> rownames_to_column("Module")
  
  write.csv(cor_df, file.path(wgcna_dir, paste0("WGCNA_", run_name, "_module_trait_correlations.csv")), row.names = FALSE)
  write.csv(pval_df, file.path(wgcna_dir, paste0("WGCNA_", run_name, "_module_trait_pvalues.csv")), row.names = FALSE)
  
  # Plot Module-Trait relationship heatmap
  heatmap_plot_file <- file.path(wgcna_plots_dir, paste0("WGCNA_", run_name, "_module_trait_relationships.png"))
  png(heatmap_plot_file, width = (fig_width + 1) * fig_dpi, height = (fig_height + 3) * fig_dpi, res = fig_dpi)
  
  textMatrix <- paste(round(moduleTraitCor, 2), "\n(", signif(moduleTraitPvalue, 1), ")", sep = "")
  dim(textMatrix) <- dim(moduleTraitCor)
  
  par(mar = c(6, 8.5, 3, 3))
  labeledHeatmap(
    Matrix = moduleTraitCor,
    xLabels = colnames(traits_df),
    yLabels = colnames(MEs),
    ySymbols = colnames(MEs),
    colorLabels = FALSE,
    colors = blueWhiteRed(50),
    textMatrix = textMatrix,
    setStdMargins = FALSE,
    cex.text = 0.55,
    zlim = c(-1, 1),
    main = paste("Module-Trait Relationships -", run_name)
  )
  dev.off()
  
  # F. Gene Significance and Module Membership
  cat("Calculating Gene Significance (GS) and Module Membership (MM)...\n")
  geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
  MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nrow(datExpr)))
  names(geneModuleMembership) <- paste("MM.", colnames(MEs), sep = "")
  names(MMPvalue) <- paste("p.MM.", colnames(MEs), sep = "")
  
  GS_list <- list()
  GSP_list <- list()
  for (trait in colnames(traits_df)) {
    trait_vec <- traits_df[[trait]]
    geneTraitSignificance <- as.data.frame(cor(datExpr, trait_vec, use = "pairwise.complete.obs"))
    GSP <- as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nrow(datExpr)))
    names(geneTraitSignificance) <- paste("GS.", trait, sep = "")
    names(GSP) <- paste("p.GS.", trait, sep = "")
    GS_list[[trait]] <- geneTraitSignificance
    GSP_list[[trait]] <- GSP
  }
  GS_df <- do.call(cbind, GS_list)
  GSP_df <- do.call(cbind, GSP_list)
  
  gene_info <- data.frame(
    Gene = colnames(datExpr),
    ModuleNumeric = bnet$colors,
    stringsAsFactors = FALSE
  )
  gene_info <- cbind(gene_info, geneModuleMembership, MMPvalue, GS_df, GSP_df)
  
  own_MM <- sapply(1:nrow(gene_info), function(i) {
    mod_num <- gene_info$ModuleNumeric[i]
    if (mod_num == 0) return(0) # 0 is Grey
    col_me <- paste0("MM.ME", mod_num)
    if (col_me %in% colnames(gene_info)) return(gene_info[i, col_me]) else return(0)
  })
  gene_info$OwnModuleMembership <- own_MM
  
  write.csv(gene_info, file.path(wgcna_dir, paste0("WGCNA_", run_name, "_gene_info_all.csv")), row.names = FALSE)
  
  # Extract and save hub genes (OwnModuleMembership > 0.85 and |GS.condition| > 0.30 or |GS.is_CMP| > 0.30)
  hub_genes <- gene_info |>
    filter(OwnModuleMembership > 0.85 & (abs(GS.is_CMP) > 0.30 | abs(GS.condition) > 0.30)) |>
    arrange(desc(OwnModuleMembership))
  
  write.csv(hub_genes, file.path(wgcna_dir, paste0("WGCNA_", run_name, "_hub_genes.csv")), row.names = FALSE)
  cat("Hub genes written:", nrow(hub_genes), "\n")
  
  # G. Enrichment Analyses for All Modules (Except Grey = 0)
  all_modules <- setdiff(unique(bnet$colors), 0)
  cat("Running enrichment for non-grey modules:", paste(all_modules, collapse = ", "), "\n")
  
  # Build named list of gene symbols for each module
  gene_list_by_module <- lapply(all_modules, function(mod) {
    gene_info$Gene[gene_info$ModuleNumeric == mod]
  })
  names(gene_list_by_module) <- as.character(all_modules)
  
  # Enrichr Analysis
  cat("Executing Enrichr analysis...\n")
  run_enrichr_analysis(
    gene_list_by_module = gene_list_by_module,
    output_dir = wgcna_dir,
    plots_dir = wgcna_plots_dir,
    run_name = run_name,
    fig_width = fig_width,
    fig_height = fig_height,
    fig_dpi = fig_dpi
  )
  
  cat("WGCNA PIPELINE COMPLETED FOR RUN:", run_name, "\n\n")
  return(invisible(bnet))
}