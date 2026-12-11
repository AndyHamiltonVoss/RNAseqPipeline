################################################################################
# RNAseqPipeline
#
# File: gsva_top_dose_comparison.R
#
# Description:
#   GSVA-score analog of R/ssgsea.R's run_ssgsea_batch_corrected_vs_control():
#   restricts the already-computed full-dataset GSVA KEGG scores
#   (GSVA/Objects/gsva_kegg_scores.rds, from run_gsva() in R/gsva.R) to each
#   compound's single highest tested dose plus Control, limma-batch-corrects
#   that subset (batch = library, design = ~ group, so the correction is fit
#   on exactly the same sample set being compared -- not reused from a
#   correction fit on the full 600-sample/95-group dataset), then fits ONE
#   limma model on the corrected subset and pulls every compound-vs-Control
#   contrast out of it.
#
#   Entry point: run_gsva_top_dose_batch_corrected_vs_control(config, metadata).
#
################################################################################

#===============================================================================
# Build a GSVA Volcano Plot (Top-Dose, Batch-Corrected)
#===============================================================================
#
# Same plot as build_gsva_volcano_plot()/save_gsva_volcano_figure() in
# R/gsva.R, duplicated (not reused) only so the title/filename reflect the
# top-dose/batch-corrected scope -- matching this codebase's
# one-function-per-view convention (see build_ssgsea_volcano_plot() in
# R/ssgsea.R for the same pattern on the ssGSEA side).
#===============================================================================

build_gsva_top_dose_volcano_plot <- function(result_df, group1, group2, alpha, label_pathways = NULL) {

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
                "GSVA KEGG Pathway Activity (Top Dose, Batch-Corrected): ",
                gsub("_", " ", group1), " vs. ", gsub("_", " ", group2)
            ),
            x = paste0("Difference in GSVA score (", group1, " − ", group2, ")"),
            y = expression(-log[10](p~value))
        ) +
        ggplot2::theme_bw()

}

save_gsva_top_dose_volcano_figure <- function(result_df, group1, group2, config, figure_dir, alpha = config$alpha, label_pathways = NULL) {

    if (!requireNamespace("ggrepel", quietly = TRUE)) {
        stop("Package 'ggrepel' is required for GSVA volcano plots.")
    }

    comparison_label <- paste0(group1, "_vs_", group2)

    volcano_plot <- build_gsva_top_dose_volcano_plot(result_df, group1, group2, alpha, label_pathways)

    if (isTRUE(config$save_png)) {

        ggplot2::ggsave(
            file.path(figure_dir, paste0("Volcano_GSVA_KEGG_top_dose_batch_corrected_", comparison_label, ".png")),
            plot = volcano_plot,
            width = config$figure_width,
            height = config$figure_height,
            dpi = config$figure_dpi
        )

    }

    if (isTRUE(config$save_pdf)) {

        ggplot2::ggsave(
            file.path(figure_dir, paste0("Volcano_GSVA_KEGG_top_dose_batch_corrected_", comparison_label, ".pdf")),
            plot = volcano_plot,
            width = config$figure_width,
            height = config$figure_height
        )

    }

    invisible(volcano_plot)

}

#===============================================================================
# Restrict GSVA Scores to Top Dose Per Compound + Control, Batch-Correct,
# Then Compare Every Ligand to Control
#===============================================================================

run_gsva_top_dose_batch_corrected_vs_control <- function(config, metadata) {

    message("Restricting GSVA scores to top dose per compound, batch-correcting, and comparing every ligand to Control...")

    if (!requireNamespace("limma", quietly = TRUE)) {
        stop("Package 'limma' is required.")
    }

    scores <- readRDS(file.path(config$output_directory, "GSVA", "Objects", "gsva_kegg_scores.rds"))

    rownames(metadata) <- metadata$sample
    metadata <- metadata[colnames(scores), , drop = FALSE]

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
        "Top-dose GSVA comparison: %d compounds at their highest tested dose + %s, %d samples total.",
        nrow(top_dose_table), config$reference_group, nrow(metadata)
    ))

    scores <- scores[, rownames(metadata), drop = FALSE]

    if (!"library" %in% names(metadata) || length(unique(metadata$library)) < 2) {
        stop("run_gsva_top_dose_batch_corrected_vs_control() requires a metadata 'library' column with more than one level.")
    }

    metadata <- relevel_group(metadata, config$reference_group)

    design_matrix <- stats::model.matrix(~group, data = metadata)

    corrected_scores <- limma::removeBatchEffect(
        scores,
        batch = metadata$library,
        design = design_matrix
    )

    output_dir <- file.path(config$output_directory, "GSVA")
    table_dir <- file.path(output_dir, "Tables")
    figure_dir <- file.path(output_dir, "Figures")
    object_dir <- file.path(output_dir, "Objects")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        data.frame(pathway = rownames(corrected_scores), as.data.frame(corrected_scores)),
        file.path(table_dir, "GSVA_KEGG_scores_top_dose_batch_corrected.csv"),
        row.names = FALSE
    )

    saveRDS(corrected_scores, file.path(object_dir, "gsva_kegg_scores_top_dose_batch_corrected.rds"))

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
        # of GSVA enrichment scores, not a log fold change of expression.
        colnames(res_df)[colnames(res_df) == "logFC"] <- "diff_score"

        save_csv(
            res_df,
            file.path(
                table_dir,
                paste0("GSVA_KEGG_top_dose_", contrast_label, "_vs_", config$reference_group, "_limma_batch_corrected.csv")
            ),
            row.names = FALSE
        )

        save_gsva_top_dose_volcano_figure(res_df, contrast_label, config$reference_group, config, figure_dir)

        n_sig <- sum(res_df$adj.P.Val < config$alpha, na.rm = TRUE)
        message(sprintf("%s vs %s: %d / %d pathways significant (padj < %.2f).", contrast_label, config$reference_group, n_sig, nrow(res_df), config$alpha))

        results_list[[coef_name]] <- res_df

    }

    message("Top-dose batch-corrected GSVA vs-Control comparison complete.")

    return(list(corrected_scores = corrected_scores, results = results_list, top_dose_table = top_dose_table))

}
