################################################################################
# RNAseqPipeline
#
# File: pathway_scoring_pre_corrected.R
#
# Description:
#   "Correct batch effects before pathway scoring" variant of the
#   already-built post-hoc pipelines (run_gsva_top_dose_batch_corrected_vs_control()
#   in R/gsva_top_dose_comparison.R, run_ssgsea_batch_corrected_vs_control()
#   in R/ssgsea.R), which both ran GSVA/ssGSEA first and then
#   limma::removeBatchEffect()'d the resulting pathway scores. GSVA/ssGSEA are
#   non-linear, rank-based transforms of expression, so a batch effect that
#   distorts a sample's gene ranking differently per batch is only partially
#   undone by correcting the scores afterward -- correcting the VST
#   expression matrix FIRST (same additive model, same batch/design) removes
#   the distortion before the non-linear scoring step can bake it in
#   pathway-specific ways.
#
#   Same sample scope as both post-hoc versions for a controlled comparison:
#   each compound's single highest tested dose + Control (156 samples). VST
#   is computed on the full 600-sample dataset first (stable dispersion
#   estimates), then columns are subset to the top-dose samples, THEN
#   batch-corrected on just that subset (batch = library, design = ~ group
#   over the 21 top-dose-subset groups) -- then GSVA/ssGSEA scores that
#   corrected expression matrix directly.
#
#   Entry points:
#     run_gsva_top_dose_pre_corrected_vs_control(config, metadata)
#     run_ssgsea_top_dose_pre_corrected_vs_control(config, metadata)
#
################################################################################

#===============================================================================
# Shared Step: VST -> Subset to Top Dose + Control -> Batch-Correct
#===============================================================================

build_pre_corrected_top_dose_vst <- function(config, metadata) {

    dds_file <- file.path(config$output_directory, "DESeq2", "Objects", "dds_object.rds")

    if (!file.exists(dds_file)) {
        stop("DESeq2 dds object not found at ", dds_file, "; run DESeq2 first.")
    }

    dds <- readRDS(dds_file)

    vst_data <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = TRUE))

    rownames(metadata) <- metadata$sample
    metadata <- metadata[colnames(vst_data), , drop = FALSE]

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

    message(sprintf(
        "Pre-correction: %d compounds at their highest tested dose + %s, %d samples total.",
        nrow(top_dose_table), config$reference_group, nrow(metadata)
    ))

    vst_data <- vst_data[, rownames(metadata), drop = FALSE]

    if (!"library" %in% names(metadata) || length(unique(metadata$library)) < 2) {
        stop("build_pre_corrected_top_dose_vst() requires a metadata 'library' column with more than one level.")
    }

    metadata <- relevel_group(metadata, config$reference_group)

    design_matrix <- stats::model.matrix(~group, data = metadata)

    corrected_vst <- limma::removeBatchEffect(
        vst_data,
        batch = metadata$library,
        design = design_matrix
    )

    list(vst = corrected_vst, metadata = metadata, design_matrix = design_matrix, top_dose_table = top_dose_table)

}

#===============================================================================
# Shared Step: Score the Pre-Corrected Expression (GSVA or ssGSEA)
#===============================================================================

score_pre_corrected_top_dose <- function(config, pre_corrected, method = c("gsva", "ssgsea")) {

    method <- match.arg(method)

    org_pkg <- get_organism_db(config$organism)
    kegg_organism <- get_kegg_organism_code(config$organism)

    gene_sets <- build_kegg_gene_sets(
        kegg_organism = kegg_organism,
        org_pkg = org_pkg,
        universe_gene_ids = rownames(pre_corrected$vst)
    )

    message(sprintf("Scoring %d candidate KEGG pathways across %d samples (%s, pre-corrected)...", length(gene_sets), ncol(pre_corrected$vst), toupper(method)))

    if (identical(method, "gsva")) {

        param <- GSVA::gsvaParam(
            exprData = pre_corrected$vst,
            geneSets = gene_sets,
            kcdf = config$gsva_kcdf,
            minSize = config$gsva_min_gene_set_size,
            maxSize = config$gsva_max_gene_set_size
        )

    } else {

        param <- GSVA::ssgseaParam(
            exprData = pre_corrected$vst,
            geneSets = gene_sets,
            minSize = config$gsva_min_gene_set_size,
            maxSize = config$gsva_max_gene_set_size
        )

    }

    scores <- GSVA::gsva(param, verbose = FALSE)

    message(nrow(scores), " pathways passed the gene-set size filter.")

    scores

}

#===============================================================================
# Shared Step: Fit limma on the Pre-Corrected Scores, One Contrast Per Ligand
#===============================================================================

run_limma_vs_control_pre_corrected <- function(scores, pre_corrected, config, table_dir, figure_dir, method_label, file_prefix, save_volcano_fn) {

    fit <- limma::lmFit(scores, pre_corrected$design_matrix)
    fit <- limma::eBayes(fit)

    coef_names <- colnames(pre_corrected$design_matrix)
    contrast_names <- coef_names[grepl("^group", coef_names)]

    results_list <- list()

    for (coef_name in contrast_names) {

        contrast_label <- sub("^group", "", coef_name)

        res_df <- limma::topTable(fit, coef = coef_name, number = Inf, sort.by = "P")

        res_df$pathway <- rownames(res_df)
        res_df <- res_df[, c("pathway", setdiff(colnames(res_df), "pathway"))]

        colnames(res_df)[colnames(res_df) == "logFC"] <- "diff_score"

        save_csv(
            res_df,
            file.path(
                table_dir,
                paste0(file_prefix, "_", contrast_label, "_vs_", config$reference_group, "_limma_pre_corrected.csv")
            ),
            row.names = FALSE
        )

        save_volcano_fn(res_df, contrast_label, config$reference_group, config, figure_dir)

        n_sig <- sum(res_df$adj.P.Val < config$alpha, na.rm = TRUE)
        message(sprintf("[%s, pre-corrected] %s vs %s: %d / %d pathways significant (padj < %.2f).", method_label, contrast_label, config$reference_group, n_sig, nrow(res_df), config$alpha))

        results_list[[coef_name]] <- res_df

    }

    results_list

}

#===============================================================================
# GSVA, Pre-Corrected, Top Dose Per Compound vs Control
#===============================================================================

build_gsva_pre_corrected_volcano_plot <- function(result_df, group1, group2, alpha, label_pathways = NULL) {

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
            color = "black", size = 3, max.overlaps = Inf,
            box.padding = 0.6, point.padding = 0.3, force = 4,
            min.segment.length = 0, seed = 1234, show.legend = FALSE
        ) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
        ggplot2::labs(
            title = paste0("GSVA KEGG Pathway Activity (Top Dose, Pre-Corrected): ", gsub("_", " ", group1), " vs. ", gsub("_", " ", group2)),
            x = paste0("Difference in GSVA score (", group1, " − ", group2, ")"),
            y = expression(-log[10](p~value))
        ) +
        ggplot2::theme_bw()

}

save_gsva_pre_corrected_volcano_figure <- function(result_df, group1, group2, config, figure_dir, alpha = config$alpha, label_pathways = NULL) {

    comparison_label <- paste0(group1, "_vs_", group2)
    volcano_plot <- build_gsva_pre_corrected_volcano_plot(result_df, group1, group2, alpha, label_pathways)

    if (isTRUE(config$save_png)) {
        ggplot2::ggsave(file.path(figure_dir, paste0("Volcano_GSVA_KEGG_top_dose_pre_corrected_", comparison_label, ".png")), plot = volcano_plot, width = config$figure_width, height = config$figure_height, dpi = config$figure_dpi)
    }

    if (isTRUE(config$save_pdf)) {
        ggplot2::ggsave(file.path(figure_dir, paste0("Volcano_GSVA_KEGG_top_dose_pre_corrected_", comparison_label, ".pdf")), plot = volcano_plot, width = config$figure_width, height = config$figure_height)
    }

    invisible(volcano_plot)

}

run_gsva_top_dose_pre_corrected_vs_control <- function(config, metadata) {

    message("GSVA: correcting VST expression first, then scoring top dose per compound vs Control...")

    pre_corrected <- build_pre_corrected_top_dose_vst(config, metadata)
    scores <- score_pre_corrected_top_dose(config, pre_corrected, method = "gsva")

    output_dir <- file.path(config$output_directory, "GSVA")
    table_dir <- file.path(output_dir, "Tables")
    figure_dir <- file.path(output_dir, "Figures")
    object_dir <- file.path(output_dir, "Objects")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        data.frame(pathway = rownames(scores), as.data.frame(scores)),
        file.path(table_dir, "GSVA_KEGG_scores_top_dose_pre_corrected.csv"),
        row.names = FALSE
    )
    saveRDS(scores, file.path(object_dir, "gsva_kegg_scores_top_dose_pre_corrected.rds"))

    results_list <- run_limma_vs_control_pre_corrected(
        scores, pre_corrected, config, table_dir, figure_dir,
        method_label = "GSVA", file_prefix = "GSVA_KEGG_top_dose",
        save_volcano_fn = save_gsva_pre_corrected_volcano_figure
    )

    message("GSVA pre-corrected top-dose vs-Control comparison complete.")

    list(scores = scores, pre_corrected = pre_corrected, results = results_list)

}

#===============================================================================
# ssGSEA, Pre-Corrected, Top Dose Per Compound vs Control
#===============================================================================

build_ssgsea_pre_corrected_volcano_plot <- function(result_df, group1, group2, alpha, label_pathways = NULL) {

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
            color = "black", size = 3, max.overlaps = Inf,
            box.padding = 0.6, point.padding = 0.3, force = 4,
            min.segment.length = 0, seed = 1234, show.legend = FALSE
        ) +
        ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
        ggplot2::labs(
            title = paste0("ssGSEA KEGG Pathway Activity (Top Dose, Pre-Corrected): ", gsub("_", " ", group1), " vs. ", gsub("_", " ", group2)),
            x = paste0("Difference in ssGSEA score (", group1, " − ", group2, ")"),
            y = expression(-log[10](p~value))
        ) +
        ggplot2::theme_bw()

}

save_ssgsea_pre_corrected_volcano_figure <- function(result_df, group1, group2, config, figure_dir, alpha = config$alpha, label_pathways = NULL) {

    comparison_label <- paste0(group1, "_vs_", group2)
    volcano_plot <- build_ssgsea_pre_corrected_volcano_plot(result_df, group1, group2, alpha, label_pathways)

    if (isTRUE(config$save_png)) {
        ggplot2::ggsave(file.path(figure_dir, paste0("Volcano_ssGSEA_KEGG_top_dose_pre_corrected_", comparison_label, ".png")), plot = volcano_plot, width = config$figure_width, height = config$figure_height, dpi = config$figure_dpi)
    }

    if (isTRUE(config$save_pdf)) {
        ggplot2::ggsave(file.path(figure_dir, paste0("Volcano_ssGSEA_KEGG_top_dose_pre_corrected_", comparison_label, ".pdf")), plot = volcano_plot, width = config$figure_width, height = config$figure_height)
    }

    invisible(volcano_plot)

}

run_ssgsea_top_dose_pre_corrected_vs_control <- function(config, metadata) {

    message("ssGSEA: correcting VST expression first, then scoring top dose per compound vs Control...")

    pre_corrected <- build_pre_corrected_top_dose_vst(config, metadata)
    scores <- score_pre_corrected_top_dose(config, pre_corrected, method = "ssgsea")

    output_dir <- file.path(config$output_directory, "ssGSEA")
    table_dir <- file.path(output_dir, "Tables")
    figure_dir <- file.path(output_dir, "Figures")
    object_dir <- file.path(output_dir, "Objects")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        data.frame(pathway = rownames(scores), as.data.frame(scores)),
        file.path(table_dir, "ssGSEA_KEGG_scores_top_dose_pre_corrected.csv"),
        row.names = FALSE
    )
    saveRDS(scores, file.path(object_dir, "ssgsea_kegg_scores_top_dose_pre_corrected.rds"))

    results_list <- run_limma_vs_control_pre_corrected(
        scores, pre_corrected, config, table_dir, figure_dir,
        method_label = "ssGSEA", file_prefix = "ssGSEA_KEGG_top_dose",
        save_volcano_fn = save_ssgsea_pre_corrected_volcano_figure
    )

    message("ssGSEA pre-corrected top-dose vs-Control comparison complete.")

    list(scores = scores, pre_corrected = pre_corrected, results = results_list)

}

#===============================================================================
# GSVA, Pre-Corrected, Full Dataset (Every Dose, Every Compound)
#===============================================================================
#
# Same "correct VST before scoring" principle as
# run_gsva_top_dose_pre_corrected_vs_control() above, but scoped like
# run_gsva() in R/gsva.R (every sample, every tested dose, exclude_pattern =
# NULL so T007 co-treatment combos are included too) rather than restricted
# to each compound's top dose -- this is the scope R/gsva_dose_response_fit.R's
# 4PL curve fitting needs, since a dose-response curve requires the whole
# dose series, not just the top dose. Batch is corrected once, over the full
# 95-group design, before KEGG scoring; the resulting score matrix is a
# drop-in replacement for GSVA/Objects/gsva_kegg_scores.rds (raw) and
# GSVA/Objects/gsva_kegg_scores_batch_corrected.rds (post-hoc-corrected) at
# GSVA/Objects/gsva_kegg_scores_pre_corrected.rds.
#===============================================================================

run_gsva_pre_corrected_full <- function(config, metadata, exclude_pattern = config$exclude_groups_pattern) {

    message("GSVA: correcting VST expression first (full dataset), then scoring every dose for every compound...")

    dds_file <- file.path(config$output_directory, "DESeq2", "Objects", "dds_object.rds")

    if (!file.exists(dds_file)) {
        stop("DESeq2 dds object not found at ", dds_file, "; run DESeq2 first.")
    }

    dds <- readRDS(dds_file)

    vst_data <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = TRUE))

    rownames(metadata) <- metadata$sample
    metadata <- metadata[colnames(vst_data), , drop = FALSE]

    if (!is.null(exclude_pattern) && nzchar(exclude_pattern)) {

        excluded_groups <- unique(metadata$group[grepl(exclude_pattern, metadata$group)])

        if (length(excluded_groups) > 0) {
            message("Excluding groups matching '", exclude_pattern, "': ", paste(excluded_groups, collapse = ", "))
            metadata <- metadata[!metadata$group %in% excluded_groups, , drop = FALSE]
            vst_data <- vst_data[, rownames(metadata), drop = FALSE]
        }

    }

    if (!"library" %in% names(metadata) || length(unique(metadata$library)) < 2) {
        stop("run_gsva_pre_corrected_full() requires a metadata 'library' column with more than one level.")
    }

    metadata <- relevel_group(metadata, config$reference_group)

    design_matrix <- stats::model.matrix(~group, data = metadata)

    corrected_vst <- limma::removeBatchEffect(
        vst_data,
        batch = metadata$library,
        design = design_matrix
    )

    pre_corrected <- list(vst = corrected_vst, metadata = metadata, design_matrix = design_matrix)

    scores <- score_pre_corrected_top_dose(config, pre_corrected, method = "gsva")

    output_dir <- file.path(config$output_directory, "GSVA")
    table_dir <- file.path(output_dir, "Tables")
    object_dir <- file.path(output_dir, "Objects")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        data.frame(pathway = rownames(scores), as.data.frame(scores)),
        file.path(table_dir, "GSVA_KEGG_scores_pre_corrected.csv"),
        row.names = FALSE
    )
    saveRDS(scores, file.path(object_dir, "gsva_kegg_scores_pre_corrected.rds"))

    message("GSVA pre-corrected (full dataset) scoring complete: ", nrow(scores), " pathways x ", ncol(scores), " samples.")

    list(scores = scores, metadata = metadata)

}

#===============================================================================
# ssGSEA, Pre-Corrected, Full Dataset (Every Dose, Every Compound)
#===============================================================================
#
# Same as run_gsva_pre_corrected_full() above, but scores with ssGSEA
# instead of GSVA -- this is the scope R/gsva_dose_response_fit.R's 4PL
# curve fitting needs for ssGSEA (every tested dose, not just each
# compound's top dose), mirroring the GSVA dose-response work so the
# two methods can be compared on equal footing.
#===============================================================================

run_ssgsea_pre_corrected_full <- function(config, metadata, exclude_pattern = config$exclude_groups_pattern) {

    message("ssGSEA: correcting VST expression first (full dataset), then scoring every dose for every compound...")

    dds_file <- file.path(config$output_directory, "DESeq2", "Objects", "dds_object.rds")

    if (!file.exists(dds_file)) {
        stop("DESeq2 dds object not found at ", dds_file, "; run DESeq2 first.")
    }

    dds <- readRDS(dds_file)

    vst_data <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = TRUE))

    rownames(metadata) <- metadata$sample
    metadata <- metadata[colnames(vst_data), , drop = FALSE]

    if (!is.null(exclude_pattern) && nzchar(exclude_pattern)) {

        excluded_groups <- unique(metadata$group[grepl(exclude_pattern, metadata$group)])

        if (length(excluded_groups) > 0) {
            message("Excluding groups matching '", exclude_pattern, "': ", paste(excluded_groups, collapse = ", "))
            metadata <- metadata[!metadata$group %in% excluded_groups, , drop = FALSE]
            vst_data <- vst_data[, rownames(metadata), drop = FALSE]
        }

    }

    if (!"library" %in% names(metadata) || length(unique(metadata$library)) < 2) {
        stop("run_ssgsea_pre_corrected_full() requires a metadata 'library' column with more than one level.")
    }

    metadata <- relevel_group(metadata, config$reference_group)

    design_matrix <- stats::model.matrix(~group, data = metadata)

    corrected_vst <- limma::removeBatchEffect(
        vst_data,
        batch = metadata$library,
        design = design_matrix
    )

    pre_corrected <- list(vst = corrected_vst, metadata = metadata, design_matrix = design_matrix)

    scores <- score_pre_corrected_top_dose(config, pre_corrected, method = "ssgsea")

    output_dir <- file.path(config$output_directory, "ssGSEA")
    table_dir <- file.path(output_dir, "Tables")
    object_dir <- file.path(output_dir, "Objects")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        data.frame(pathway = rownames(scores), as.data.frame(scores)),
        file.path(table_dir, "ssGSEA_KEGG_scores_pre_corrected_full.csv"),
        row.names = FALSE
    )
    saveRDS(scores, file.path(object_dir, "ssgsea_kegg_scores_pre_corrected_full.rds"))

    message("ssGSEA pre-corrected (full dataset) scoring complete: ", nrow(scores), " pathways x ", ncol(scores), " samples.")

    list(scores = scores, metadata = metadata)

}
