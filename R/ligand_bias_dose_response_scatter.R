################################################################################
# RNAseqPipeline
#
# File: ligand_bias_dose_response_scatter.R
#
# Description:
#   R/ligand_bias_scatter.R's scatter plot, adapted for
#   R/ligand_bias_dose_response.R's output: one compound's own top-dose
#   log2FoldChange on the x-axis, a lower dose's log2FoldChange on the
#   y-axis, for genes with a statistically significant dose-response
#   bias (padj_bias < alpha), faceted by test dose instead of by
#   compound, with a y = x reference line.
#
#   Entry point: run_ligand_bias_dose_response_scatter(config,
#   alpha = 0.05, reference_gene_symbol = "RPLP0", compound = "Rosi").
#
################################################################################

run_ligand_bias_dose_response_scatter <- function(
    config,
    alpha = 0.05,
    reference_gene_symbol = "RPLP0",
    compound = "Rosi",
    figure_width = 12,
    figure_height = 6,
    figure_dpi = 600
) {

    message("Building within-compound dose-response significant-bias LFC scatter plot...")

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    bias_dir <- file.path(config$output_directory, "bias")

    bias_table <- read.csv(
        file.path(bias_dir, sprintf("ligand_bias_dose_response_%s_gene_%s.csv", compound, reference_gene_symbol))
    )

    sig_table <- bias_table[!is.na(bias_table$padj_bias) & bias_table$padj_bias < alpha, ]

    if (nrow(sig_table) == 0) {
        message("No genes with significant dose-response bias at this alpha; nothing to plot.")
        return(invisible(NULL))
    }

    n_per_dose <- stats::setNames(
        vapply(unique(bias_table$test_dose_nM), function(d) sum(sig_table$test_dose_nM == d), integer(1)),
        unique(bias_table$test_dose_nM)
    )

    sig_table$dose_label <- sprintf(
        "%s (n = %d)", format_dose_label(sig_table$test_dose_nM), n_per_dose[as.character(sig_table$test_dose_nM)]
    )

    dose_order <- sort(unique(sig_table$test_dose_nM))
    label_order <- sprintf("%s (n = %d)", format_dose_label(dose_order), n_per_dose[as.character(dose_order)])
    sig_table$dose_label <- factor(sig_table$dose_label, levels = label_order)

    reference_dose_label <- format_dose_label(bias_table$reference_dose_nM[1])

    scatter_plot <- ggplot2::ggplot(
        sig_table,
        ggplot2::aes(x = reference_log2FoldChange, y = log2FoldChange)
    ) +
        ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
        ggplot2::geom_point(alpha = 0.4, size = 0.8, color = "#7570b3") +
        ggplot2::facet_wrap(~dose_label, scales = "free") +
        ggplot2::labs(
            title = sprintf(
                "%s: Genes with Significant Dose-Response Bias vs. Its Own Top Dose (padj_bias < %g)",
                compound, alpha
            ),
            subtitle = "Dashed line: y = x (no bias). Distance from the line is what the bias test detects.",
            x = sprintf("%s %s log2FoldChange", compound, reference_dose_label),
            y = sprintf("%s (test dose) log2FoldChange", compound)
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
            plot.title = ggplot2::element_text(size = 13),
            plot.subtitle = ggplot2::element_text(size = 10),
            strip.text = ggplot2::element_text(size = 9)
        )

    figure_dir <- file.path(bias_dir, "Figures")
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    filename_base <- sprintf("significant_bias_dose_response_scatter_%s_gene_%s", compound, reference_gene_symbol)

    if (isTRUE(config$save_png)) {
        ggplot2::ggsave(
            file.path(figure_dir, paste0(filename_base, ".png")),
            plot = scatter_plot, width = figure_width, height = figure_height, dpi = figure_dpi
        )
    }

    if (isTRUE(config$save_pdf)) {
        ggplot2::ggsave(
            file.path(figure_dir, paste0(filename_base, ".pdf")),
            plot = scatter_plot, width = figure_width, height = figure_height
        )
    }

    message("Within-compound dose-response significant-bias LFC scatter plot complete.")

    list(sig_table = sig_table, plot = scatter_plot)

}
