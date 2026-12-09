################################################################################
# RNAseqPipeline
#
# File: pathway_dose_dotplot.R
#
# Description:
#   Generic engine behind the per-pathway-source dose-response dot plots
#   (R/kegg_dose_dotplot.R, R/reactome_dose_dotplot.R,
#   R/go_bp_dose_dotplot.R): discovers every single-compound dose group
#   in a dataset, classifies up/down genes per group with a custom
#   cutoff, runs a caller-supplied "dense" ORA function (every tested
#   pathway returned, not just significant ones -- KEGG/Reactome/GO all
#   support this via pvalueCutoff = 1, qvalueCutoff = 1) and builds the
#   two shared dot plot layouts. The dense result is saved to disk for
#   reference, but the dot plots themselves are filtered to
#   p.adjust < alpha before ranking/plotting -- a pathway never
#   significant anywhere doesn't appear as a row, and a non-significant
#   cell for an otherwise-significant pathway is left blank. Co-treatment
#   (T007 combo) groups are excluded automatically, since
#   parse_dose_group() only matches a single compound+dose.
#
#   Two dot plot layouts, each split by direction (up/down), both sized
#   by FoldEnrichment (effect size) and colored by p.adjust (log10
#   scale, floored to avoid -Inf at padj == 0):
#     - run_pathway_all_drugs_top_dose_dotplot(): ONE dot plot, every
#       compound's own highest tested dose, pathway (y) x compound (x).
#     - run_pathway_per_drug_dose_dotplot(): one dot plot PER compound,
#       pathway (y) x dose (x), that compound's own dose series.
#
#   Orchestrator: run_pathway_dose_dotplots(config, source_label,
#   make_dense_ora, log2fc_cutoff = 1, alpha = 0.05, max_pathways = 40),
#   where make_dense_ora(dose_groups, config) returns a function(gene_list)
#   -> enrichResult-or-NULL, closing over whatever universe/ID-mapping
#   that pathway source needs (see the per-source files for examples).
#
################################################################################

#===============================================================================
# Discover Every Single-Compound Dose Group in a Dataset
#===============================================================================

discover_dose_groups <- function(output_directory, reference_group) {

    files <- list.files(
        file.path(output_directory, "DESeq2", "Tables"),
        pattern = paste0("^DESeq2_group_.*_vs_", reference_group, "_shrunk\\.csv$")
    )

    groups <- sub(
        paste0("^DESeq2_group_(.*)_vs_", reference_group, "_shrunk\\.csv$"),
        "\\1", files
    )

    parsed <- lapply(groups, parse_dose_group)

    keep <- vapply(parsed, Negate(is.null), logical(1))

    data.frame(
        group = groups[keep],
        compound = vapply(parsed[keep], function(x) x$compound, character(1)),
        dose_nM = vapply(parsed[keep], function(x) x$dose_nM, numeric(1)),
        stringsAsFactors = FALSE
    )

}

#===============================================================================
# Build the Long (Compound, Dose, Direction, Pathway) Dense ORA Table
#===============================================================================

build_pathway_dose_long_table <- function(
    config, log2fc_cutoff, alpha, table_dir, source_label, dense_ora_fn, dose_groups
) {

    message(sprintf(
        "Building dense %s dose-response table (%d compound/dose groups, LFC cutoff = %g, alpha = %g)...",
        source_label, nrow(dose_groups), log2fc_cutoff, alpha
    ))

    dense_dir <- file.path(table_dir, "dense")
    dir.create(dense_dir, recursive = TRUE, showWarnings = FALSE)

    rows <- list()

    for (i in seq_len(nrow(dose_groups))) {

        group <- dose_groups$group[i]
        compound <- dose_groups$compound[i]
        dose_nM <- dose_groups$dose_nM[i]

        deseq2_file <- file.path(
            config$output_directory, "DESeq2", "Tables",
            paste0("DESeq2_group_", group, "_vs_", config$reference_group, "_shrunk.csv")
        )

        results_table <- read.csv(deseq2_file)

        classified <- classify_genes(
            results_table, "gene", "log2FoldChange", "padj",
            alpha, log2fc_cutoff
        )

        for (direction in c("up", "down")) {

            gene_list <- classified[[direction]]

            message(sprintf(
                "  %s (%s, %s-regulated, %d genes)", group, direction, direction, length(gene_list)
            ))

            result <- dense_ora_fn(gene_list)

            if (is.null(result)) {
                next
            }

            result_df <- as.data.frame(result)

            if (nrow(result_df) == 0) {
                next
            }

            save_csv(
                result_df,
                file.path(dense_dir, sprintf("%s_%s_%s_dense.csv", source_label, group, direction)),
                row.names = FALSE
            )

            rows[[length(rows) + 1]] <- data.frame(
                compound = compound,
                dose_nM = dose_nM,
                group = group,
                direction = direction,
                Description = result_df$Description,
                Count = result_df$Count,
                p.adjust = result_df$p.adjust,
                FoldEnrichment = result_df$FoldEnrichment,
                stringsAsFactors = FALSE
            )

        }

    }

    long_table <- do.call(rbind, rows)

    save_csv(
        long_table,
        file.path(table_dir, sprintf("%s_dose_dotplot_long_table.csv", tolower(source_label))),
        row.names = FALSE
    )

    message(sprintf("Dense %s dose-response table complete.", source_label))

    return(long_table)

}

#===============================================================================
# Dot Plot: Pathway (y) x Compound (x), Every Compound's Top Dose
#===============================================================================

run_pathway_all_drugs_top_dose_dotplot <- function(
    long_table, dose_groups, source_label, direction_label, table_dir, figure_dir,
    max_pathways, figure_width, figure_height, figure_dpi, save_png, save_pdf
) {

    if (nrow(long_table) == 0) {
        warning("No ", tolower(direction_label), " pathways found; skipping the all-drugs top-dose dot plot.")
        return(NULL)
    }

    # Each compound's TRUE highest TESTED dose, from the full dose-group
    # discovery table -- not the highest dose that happened to return a
    # hit in long_table, which could understate a compound whose true
    # top dose had zero enriched pathways there.
    top_dose_by_compound <- stats::aggregate(dose_nM ~ compound, data = dose_groups, FUN = max)

    top_dose_table <- merge(long_table, top_dose_by_compound, by = c("compound", "dose_nM"))

    best_effect <- tapply(top_dose_table$FoldEnrichment, top_dose_table$Description, max)
    best_p <- tapply(top_dose_table$p.adjust, top_dose_table$Description, min)

    pathway_summary <- data.frame(
        Description = names(best_effect),
        best_effect = as.numeric(best_effect[names(best_effect)]),
        best_p = as.numeric(best_p[names(best_effect)]),
        stringsAsFactors = FALSE
    )

    pathway_summary <- pathway_summary[order(-pathway_summary$best_effect, pathway_summary$best_p), ]

    selected_pathways <- utils::head(pathway_summary$Description, max_pathways)

    dot_table <- top_dose_table[top_dose_table$Description %in% selected_pathways, ]

    compound_levels <- sort(unique(dot_table$compound))

    dot_table$compound <- factor(dot_table$compound, levels = compound_levels)

    # Top-to-bottom reading order = strongest-ranked pathway first;
    # ggplot's discrete y-axis plots the first factor level at the
    # bottom by default, so the level order is reversed here.
    dot_table$Description <- factor(dot_table$Description, levels = rev(selected_pathways))

    dot_table$p_adjust_display <- pmax(dot_table$p.adjust, 1e-10)

    n_pathways_shown <- length(selected_pathways)

    dot_plot <- ggplot2::ggplot(
        dot_table,
        ggplot2::aes(x = compound, y = Description, size = FoldEnrichment, color = p_adjust_display)
    ) +
        ggplot2::geom_point() +
        ggplot2::scale_color_gradient(low = "red", high = "blue", transform = "log10") +
        ggplot2::scale_size_continuous(range = c(2, 9)) +
        ggplot2::scale_x_discrete(drop = FALSE) +
        ggplot2::labs(
            title = sprintf("%s Pathway Enrichment Across Compounds\n(Top Dose, %s)", source_label, direction_label),
            subtitle = sprintf(
                "Each compound's own highest tested dose\nTop %d pathways shown, ranked by fold enrichment\nsize = effect size (fold enrichment), color = adjusted p-value",
                n_pathways_shown
            ),
            x = NULL, y = NULL, size = "Effect size\n(fold enrichment)", color = "Adjusted\np-value"
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
            plot.title = ggplot2::element_text(size = 15),
            plot.subtitle = ggplot2::element_text(size = 10),
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
            axis.text.y = ggplot2::element_text(size = 7),
            panel.grid.major = ggplot2::element_line(color = "grey92")
        )

    save_csv(
        dot_table[, c("compound", "dose_nM", "Description", "Count", "p.adjust", "FoldEnrichment")],
        file.path(table_dir, sprintf("%s_all_drugs_top_dose_dotplot_%s.csv", tolower(source_label), tolower(direction_label))),
        row.names = FALSE
    )

    plot_width <- max(figure_width, 2 + length(compound_levels) * 0.4)
    plot_height <- max(figure_height, 2 + n_pathways_shown * 0.22)

    if (isTRUE(save_png)) {
        ggplot2::ggsave(
            file.path(figure_dir, sprintf("%s_all_drugs_top_dose_dotplot_%s.png", source_label, tolower(direction_label))),
            plot = dot_plot, width = plot_width, height = plot_height, dpi = figure_dpi, limitsize = FALSE
        )
    }

    if (isTRUE(save_pdf)) {
        ggplot2::ggsave(
            file.path(figure_dir, sprintf("%s_all_drugs_top_dose_dotplot_%s.pdf", source_label, tolower(direction_label))),
            plot = dot_plot, width = plot_width, height = plot_height, limitsize = FALSE
        )
    }

    list(dot_table = dot_table, plot = dot_plot)

}

#===============================================================================
# Dot Plot: Pathway (y) x Dose (x), One Plot Per Compound
#===============================================================================

run_pathway_per_drug_dose_dotplot <- function(
    long_table, dose_groups, source_label, direction_label, table_dir, figure_dir,
    max_pathways, figure_width, figure_height, figure_dpi, save_png, save_pdf
) {

    if (nrow(long_table) == 0) {
        warning("No ", tolower(direction_label), " pathways found; skipping the per-drug dose dot plots.")
        return(invisible(NULL))
    }

    results <- list()

    for (compound in sort(unique(dose_groups$compound))) {

        compound_table <- long_table[long_table$compound == compound, ]

        # Every dose actually tested for this compound, from the full
        # dose-group discovery table -- not just the doses that happened
        # to return a hit -- so a dose with zero enriched pathways still
        # shows up as a visibly empty column (scale_x_discrete's
        # drop = FALSE below) instead of silently vanishing from the axis.
        dose_levels_nM <- sort(unique(dose_groups$dose_nM[dose_groups$compound == compound]))
        dose_labels <- format_dose_label(dose_levels_nM)

        top_dose_nM <- max(dose_levels_nM)

        top_dose_rows <- compound_table[compound_table$dose_nM == top_dose_nM, ]

        best_effect <- tapply(top_dose_rows$FoldEnrichment, top_dose_rows$Description, max)
        best_p <- tapply(top_dose_rows$p.adjust, top_dose_rows$Description, min)

        pathway_summary <- data.frame(
            Description = names(best_effect),
            best_effect = as.numeric(best_effect[names(best_effect)]),
            best_p = as.numeric(best_p[names(best_effect)]),
            stringsAsFactors = FALSE
        )

        pathway_summary <- pathway_summary[order(-pathway_summary$best_effect, pathway_summary$best_p), ]

        selected_pathways <- utils::head(pathway_summary$Description, max_pathways)

        if (length(selected_pathways) == 0) {
            next
        }

        dot_table <- compound_table[compound_table$Description %in% selected_pathways, ]

        dot_table$dose_label <- factor(
            format_dose_label(dot_table$dose_nM),
            levels = dose_labels
        )

        dot_table$Description <- factor(dot_table$Description, levels = rev(selected_pathways))

        dot_table$p_adjust_display <- pmax(dot_table$p.adjust, 1e-10)

        n_pathways_shown <- length(selected_pathways)

        dot_plot <- ggplot2::ggplot(
            dot_table,
            ggplot2::aes(x = dose_label, y = Description, size = FoldEnrichment, color = p_adjust_display)
        ) +
            ggplot2::geom_point() +
            ggplot2::scale_color_gradient(low = "red", high = "blue", transform = "log10") +
            ggplot2::scale_size_continuous(range = c(2, 9)) +
            ggplot2::scale_x_discrete(drop = FALSE) +
            ggplot2::labs(
                title = sprintf("%s %s Pathway Enrichment Across Dose\n(%s)", compound, source_label, direction_label),
                subtitle = sprintf(
                    "Top %d pathways shown, ranked by fold enrichment at the highest dose (%s)\nsize = effect size (fold enrichment), color = adjusted p-value",
                    n_pathways_shown, format_dose_label(top_dose_nM)
                ),
                x = NULL, y = NULL, size = "Effect size\n(fold enrichment)", color = "Adjusted\np-value"
            ) +
            ggplot2::theme_bw() +
            ggplot2::theme(
                plot.title = ggplot2::element_text(size = 15),
                plot.subtitle = ggplot2::element_text(size = 10),
                axis.text.x = ggplot2::element_text(size = 8),
                axis.text.y = ggplot2::element_text(size = 7),
                panel.grid.major = ggplot2::element_line(color = "grey92")
            )

        save_csv(
            dot_table[, c("compound", "dose_label", "dose_nM", "Description", "Count", "p.adjust", "FoldEnrichment")],
            file.path(table_dir, sprintf("%s_%s_dose_dotplot_%s.csv", tolower(source_label), compound, tolower(direction_label))),
            row.names = FALSE
        )

        plot_height <- max(figure_height, 2 + n_pathways_shown * 0.22)

        if (isTRUE(save_png)) {
            ggplot2::ggsave(
                file.path(figure_dir, sprintf("%s_%s_dose_dotplot_%s.png", source_label, compound, tolower(direction_label))),
                plot = dot_plot, width = figure_width, height = plot_height, dpi = figure_dpi, limitsize = FALSE
            )
        }

        if (isTRUE(save_pdf)) {
            ggplot2::ggsave(
                file.path(figure_dir, sprintf("%s_%s_dose_dotplot_%s.pdf", source_label, compound, tolower(direction_label))),
                plot = dot_plot, width = figure_width, height = plot_height, limitsize = FALSE
            )
        }

        results[[compound]] <- list(dot_table = dot_table, plot = dot_plot)

    }

    return(results)

}

#===============================================================================
# Run Both Dose-Response Dot Plot Layouts (Up/Down) for One Pathway Source
#===============================================================================

run_pathway_dose_dotplots <- function(
    config, source_label, make_dense_ora,
    log2fc_cutoff = 1, alpha = 0.05, max_pathways = 40,
    figure_width = 10, figure_height = 9, figure_dpi = 600
) {

    message(sprintf("Running %s dose-response dot plots...", source_label))

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    table_dir <- file.path(config$output_directory, paste0(source_label, "_dose_dotplot"), "Tables")
    figure_dir <- file.path(config$output_directory, paste0(source_label, "_dose_dotplot"), "Figures")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    dose_groups <- discover_dose_groups(config$output_directory, config$reference_group)

    dense_ora_fn <- make_dense_ora(dose_groups, config)

    long_table <- build_pathway_dose_long_table(
        config, log2fc_cutoff, alpha, table_dir, source_label, dense_ora_fn, dose_groups
    )

    save_png <- if (!is.null(config$save_png)) config$save_png else TRUE
    save_pdf <- if (!is.null(config$save_pdf)) config$save_pdf else TRUE

    all_drugs <- list()
    per_drug <- list()

    for (direction in c("up", "down")) {

        direction_label <- if (direction == "up") "Up-Regulated" else "Down-Regulated"

        # Dense results (every tested pathway) are kept in long_table/the
        # saved CSV for reference, but the dot plots themselves only show
        # cells that actually clear ORA significance.
        direction_table <- long_table[long_table$direction == direction & long_table$p.adjust < alpha, ]

        all_drugs[[direction]] <- run_pathway_all_drugs_top_dose_dotplot(
            direction_table, dose_groups, source_label, direction_label, table_dir, figure_dir,
            max_pathways, figure_width, figure_height, figure_dpi, save_png, save_pdf
        )

        per_drug[[direction]] <- run_pathway_per_drug_dose_dotplot(
            direction_table, dose_groups, source_label, direction_label, table_dir, figure_dir,
            max_pathways, figure_width, figure_height, figure_dpi, save_png, save_pdf
        )

    }

    message(sprintf("%s dose-response dot plots complete.", source_label))

    list(long_table = long_table, dose_groups = dose_groups, all_drugs = all_drugs, per_drug = per_drug)

}
