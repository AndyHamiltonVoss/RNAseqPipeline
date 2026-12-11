################################################################################
# RNAseqPipeline
#
# File: ssgsea.R
#
# Description:
#   Single-sample GSEA (ssGSEA, Barbie et al. 2009) per-sample KEGG pathway
#   activity scores -- the rank-based sibling of R/gsva.R's GSVA scoring,
#   using the same VST expression matrix and KEGG gene sets
#   (build_kegg_gene_sets()) but GSVA::ssgseaParam() in place of
#   GSVA::gsvaParam(). Restricted to each compound's single highest tested
#   dose plus Control (same subset as run_umap_top_dose() in R/umap.R and
#   save_gsva_top_dose_heatmap() in R/gsva.R) -- VST is computed on the full
#   dataset first for stable size-factor/dispersion estimates, then columns
#   are subset down to just the top-dose samples before scoring, since
#   ssGSEA's per-sample rank normalization only needs to see the samples
#   being compared, not the full dose series.
#
#   Entry point: run_ssgsea_top_dose(config, metadata).
#
################################################################################

run_ssgsea_top_dose <- function(config, metadata) {

    message("Running ssGSEA (KEGG gene sets), top tested dose per compound + Control...")

    if (!requireNamespace("GSVA", quietly = TRUE)) {
        stop("Package 'GSVA' is required.")
    }

    dds_file <- file.path(config$output_directory, "DESeq2", "Objects", "dds_object.rds")

    if (!file.exists(dds_file)) {
        stop("DESeq2 dds object not found at ", dds_file, "; run DESeq2 first.")
    }

    dds <- readRDS(dds_file)

    vst_data <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = TRUE))

    groups <- unique(as.character(metadata$group))

    parsed <- lapply(groups, parse_dose_group)

    keep <- vapply(parsed, function(x) !is.null(x), logical(1))

    dose_table <- data.frame(
        group = groups[keep],
        compound = vapply(parsed[keep], `[[`, character(1), "compound"),
        dose_nM = vapply(parsed[keep], `[[`, numeric(1), "dose_nM")
    )

    top_dose_table <- do.call(
        rbind,
        lapply(split(dose_table, dose_table$compound), function(d) {
            d[which.max(d$dose_nM), ]
        })
    )

    selected_groups <- c(config$reference_group, top_dose_table$group)

    metadata <- metadata[metadata$group %in% selected_groups, , drop = FALSE]

    sample_names <- intersect(rownames(metadata), colnames(vst_data))

    message(sprintf(
        "Top-dose ssGSEA: %d compounds at their highest tested dose + %s, %d samples total.",
        nrow(top_dose_table), config$reference_group, length(sample_names)
    ))

    vst_data <- vst_data[, sample_names, drop = FALSE]
    metadata <- metadata[sample_names, , drop = FALSE]

    org_pkg <- get_organism_db(config$organism)
    kegg_organism <- get_kegg_organism_code(config$organism)

    gene_sets <- build_kegg_gene_sets(
        kegg_organism = kegg_organism,
        org_pkg = org_pkg,
        universe_gene_ids = rownames(vst_data)
    )

    message("Scoring ", length(gene_sets), " candidate KEGG pathways across ", ncol(vst_data), " samples (ssGSEA)...")

    ssgsea_param <- GSVA::ssgseaParam(
        exprData = vst_data,
        geneSets = gene_sets,
        minSize = config$gsva_min_gene_set_size,
        maxSize = config$gsva_max_gene_set_size
    )

    ssgsea_scores <- GSVA::gsva(ssgsea_param, verbose = FALSE)

    message(nrow(ssgsea_scores), " pathways passed the gene-set size filter.")

    output_dir <- file.path(config$output_directory, "ssGSEA")
    table_dir <- file.path(output_dir, "Tables")
    figure_dir <- file.path(output_dir, "Figures")
    object_dir <- file.path(output_dir, "Objects")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        data.frame(pathway = rownames(ssgsea_scores), as.data.frame(ssgsea_scores)),
        file.path(table_dir, "ssGSEA_KEGG_scores_top_dose.csv"),
        row.names = FALSE
    )

    saveRDS(ssgsea_scores, file.path(object_dir, "ssgsea_kegg_scores_top_dose.rds"))

    # Order columns by group (reference first, then alphabetically) and turn
    # off column clustering -- same convention as save_gsva_top_dose_heatmap()
    # in R/gsva.R, keeping each group's replicates together as a contiguous
    # block instead of letting the dendrogram interleave them.
    group_order <- c(config$reference_group, sort(setdiff(unique(as.character(metadata$group)), config$reference_group)))
    sample_order <- sample_names[order(match(as.character(metadata[sample_names, "group"]), group_order))]

    scores_ordered <- ssgsea_scores[, sample_order, drop = FALSE]

    pathway_vars <- apply(scores_ordered, 1, stats::var)

    n_heatmap <- min(config$gsva_heatmap_top_pathways, nrow(scores_ordered))

    heatmap_pathways <- names(sort(pathway_vars, decreasing = TRUE))[seq_len(n_heatmap)]

    heatmap_matrix <- scores_ordered[heatmap_pathways, , drop = FALSE]

    annotation_col <- data.frame(
        Group = factor(as.character(metadata[colnames(heatmap_matrix), "group"]), levels = group_order),
        row.names = colnames(heatmap_matrix)
    )

    column_groups <- as.character(metadata[colnames(heatmap_matrix), "group"])
    gaps_col <- cumsum(rle(column_groups)$lengths)
    gaps_col <- gaps_col[-length(gaps_col)]

    heatmap_height <- max(config$figure_height, 3 + n_heatmap * 0.2)
    heatmap_width <- max(config$figure_width, ncol(heatmap_matrix) * 0.2) + 4

    if (isTRUE(config$save_png)) {

        pheatmap::pheatmap(
            heatmap_matrix,
            scale = "row",
            cluster_rows = isTRUE(config$cluster_rows),
            cluster_cols = FALSE,
            gaps_col = gaps_col,
            annotation_col = annotation_col,
            show_colnames = FALSE,
            main = "Top Variable KEGG Pathway Activity (ssGSEA) - Top Dose Per Compound",
            filename = file.path(figure_dir, "Heatmap_ssGSEA_KEGG_top_pathways_top_dose.png"),
            width = heatmap_width,
            height = heatmap_height,
            res = config$figure_dpi
        )

    }

    if (isTRUE(config$save_pdf)) {

        pheatmap::pheatmap(
            heatmap_matrix,
            scale = "row",
            cluster_rows = isTRUE(config$cluster_rows),
            cluster_cols = FALSE,
            gaps_col = gaps_col,
            annotation_col = annotation_col,
            show_colnames = FALSE,
            main = "Top Variable KEGG Pathway Activity (ssGSEA) - Top Dose Per Compound",
            filename = file.path(figure_dir, "Heatmap_ssGSEA_KEGG_top_pathways_top_dose.pdf"),
            width = heatmap_width,
            height = heatmap_height
        )

    }

    message("Top-dose ssGSEA complete.")

    return(list(scores = ssgsea_scores, metadata = metadata, top_dose_table = top_dose_table))

}

#===============================================================================
# Build an ssGSEA Volcano Plot
#===============================================================================
#
# Same plot as build_gsva_volcano_plot()/save_gsva_volcano_figure() in
# R/gsva.R, duplicated (not reused) only so the title/filename say "ssGSEA"
# rather than "GSVA" -- matching this codebase's one-function-per-view
# convention (see R/umap.R's run_umap_top_dose_by_library() comment).
#===============================================================================

build_ssgsea_volcano_plot <- function(result_df, group1, group2, alpha, label_pathways = NULL) {

    plot_data <- result_df
    plot_data$neg_log10_p <- -log10(plot_data$P.Value)
    plot_data$significant <- plot_data$adj.P.Val < alpha

    if (!is.null(label_pathways)) {
        label_data <- plot_data[plot_data$pathway %in% label_pathways, ]
    } else {
        n_label <- min(10, sum(plot_data$significant))
        label_data <- plot_data[order(plot_data$P.Value), ][seq_len(n_label), ]
    }

    ggplot2::ggplot(
        plot_data,
        ggplot2::aes(x = diff_score, y = neg_log10_p, color = significant)
    ) +
        ggplot2::geom_point(size = 2, alpha = 0.7) +
        ggplot2::scale_color_manual(
            values = c(`TRUE` = "#d95f02", `FALSE` = "grey60"),
            labels = c(`TRUE` = paste0("padj < ", alpha), `FALSE` = "n.s."),
            name = NULL
        ) +
        ggrepel::geom_text_repel(
            data = label_data,
            ggplot2::aes(label = pathway),
            color = "black",
            size = 3,
            max.overlaps = Inf,
            box.padding = 0.6,
            point.padding = 0.3,
            force = 4,
            min.segment.length = 0,
            seed = 1234,
            show.legend = FALSE
        ) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
        ggplot2::labs(
            title = paste0(
                "ssGSEA KEGG Pathway Activity (Batch-Corrected): ",
                gsub("_", " ", group1), " vs. ", gsub("_", " ", group2)
            ),
            x = paste0("Difference in ssGSEA score (", group1, " − ", group2, ")"),
            y = expression(-log[10](p~value))
        ) +
        ggplot2::theme_bw()

}

save_ssgsea_volcano_figure <- function(result_df, group1, group2, config, figure_dir, alpha = config$alpha, label_pathways = NULL) {

    if (!requireNamespace("ggrepel", quietly = TRUE)) {
        stop("Package 'ggrepel' is required for ssGSEA volcano plots.")
    }

    comparison_label <- paste0(group1, "_vs_", group2)

    volcano_plot <- build_ssgsea_volcano_plot(result_df, group1, group2, alpha, label_pathways)

    if (isTRUE(config$save_png)) {

        ggplot2::ggsave(
            file.path(figure_dir, paste0("Volcano_ssGSEA_KEGG_", comparison_label, ".png")),
            plot = volcano_plot,
            width = config$figure_width,
            height = config$figure_height,
            dpi = config$figure_dpi
        )

    }

    if (isTRUE(config$save_pdf)) {

        ggplot2::ggsave(
            file.path(figure_dir, paste0("Volcano_ssGSEA_KEGG_", comparison_label, ".pdf")),
            plot = volcano_plot,
            width = config$figure_width,
            height = config$figure_height
        )

    }

    invisible(volcano_plot)

}

#===============================================================================
# Batch-Correct the Top-Dose ssGSEA Scores, Then Compare Every Ligand to
# Control
#===============================================================================
#
# limma::removeBatchEffect() on the top-dose ssGSEA score matrix (batch =
# metadata$library, design = model.matrix(~ group) so the group effect is
# protected rather than regressed out along with the batch effect) -- same
# correction strategy as run_gsva_umap_batch_corrected() in R/gsva_umap.R,
# applied here to the ssGSEA scores instead of GSVA scores or VST
# expression. Then fits ONE limma model on the corrected scores (design
# "~ group", library NOT re-added since removeBatchEffect() already
# purged it from the data) and pulls every compound-vs-Control contrast
# out of that single fit -- same one-fit/many-contrasts structure as
# run_gsva_limma() in R/gsva.R, minus the library term.
#===============================================================================

run_ssgsea_batch_corrected_vs_control <- function(config, metadata) {

    message("Batch-correcting top-dose ssGSEA scores and comparing every ligand to Control...")

    if (!requireNamespace("limma", quietly = TRUE)) {
        stop("Package 'limma' is required.")
    }

    scores <- readRDS(file.path(config$output_directory, "ssGSEA", "Objects", "ssgsea_kegg_scores_top_dose.rds"))

    metadata <- metadata[colnames(scores), , drop = FALSE]

    if (!"library" %in% names(metadata) || length(unique(metadata$library)) < 2) {
        stop("run_ssgsea_batch_corrected_vs_control() requires a metadata 'library' column with more than one level.")
    }

    metadata <- relevel_group(metadata, config$reference_group)

    design_matrix <- stats::model.matrix(~group, data = metadata)

    corrected_scores <- limma::removeBatchEffect(
        scores,
        batch = metadata$library,
        design = design_matrix
    )

    output_dir <- file.path(config$output_directory, "ssGSEA")
    table_dir <- file.path(output_dir, "Tables")
    figure_dir <- file.path(output_dir, "Figures")
    object_dir <- file.path(output_dir, "Objects")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        data.frame(pathway = rownames(corrected_scores), as.data.frame(corrected_scores)),
        file.path(table_dir, "ssGSEA_KEGG_scores_top_dose_batch_corrected.csv"),
        row.names = FALSE
    )

    saveRDS(corrected_scores, file.path(object_dir, "ssgsea_kegg_scores_top_dose_batch_corrected.rds"))

    fit <- limma::lmFit(corrected_scores, design_matrix)
    fit <- limma::eBayes(fit)

    coef_names <- colnames(design_matrix)
    contrast_names <- coef_names[grepl("^group", coef_names)]

    results_list <- list()

    for (coef_name in contrast_names) {

        contrast_label <- sub("^group", "", coef_name)

        res_df <- limma::topTable(fit, coef = coef_name, number = Inf, sort.by = "P")

        res_df$pathway <- rownames(res_df)
        res_df <- res_df[, c("pathway", setdiff(colnames(res_df), "pathway"))]

        # limma always calls the coefficient "logFC"; here it's a difference
        # of ssGSEA enrichment scores, not a log fold change of expression.
        colnames(res_df)[colnames(res_df) == "logFC"] <- "diff_score"

        save_csv(
            res_df,
            file.path(
                table_dir,
                paste0("ssGSEA_KEGG_", contrast_label, "_vs_", config$reference_group, "_limma_batch_corrected.csv")
            ),
            row.names = FALSE
        )

        save_ssgsea_volcano_figure(res_df, contrast_label, config$reference_group, config, figure_dir)

        n_sig <- sum(res_df$adj.P.Val < config$alpha, na.rm = TRUE)
        message(sprintf("%s vs %s: %d / %d pathways significant (padj < %.2f).", contrast_label, config$reference_group, n_sig, nrow(res_df), config$alpha))

        results_list[[coef_name]] <- res_df

    }

    message("Batch-corrected ssGSEA vs-Control comparison complete.")

    return(list(corrected_scores = corrected_scores, results = results_list))

}
