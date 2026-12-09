################################################################################
# RNAseqPipeline
#
# File: ligand_bias_scatter.R
#
# Description:
#   For every compound, a scatter plot of the genes with a
#   statistically significant ligand bias (R/ligand_bias.R's
#   padj_bias < alpha) -- reference ligand's (Rosi's) log2FoldChange on
#   the x-axis, the test compound's own log2FoldChange on the y-axis,
#   with a y = x reference line. A gene sitting on that line responds
#   identically to both ligands (zero bias); distance from it is what
#   the bias value/test is actually detecting. One combined figure,
#   faceted by compound (free axes, since compounds differ by orders
#   of magnitude in LFC range -- e.g. T007 vs. Dar/Eda/GW1929, which
#   have zero significant-bias genes and so render as empty panels).
#
#   Entry point: run_ligand_bias_scatter(config, alpha = 0.05,
#   reference_gene_symbol = "RPLP0", reference_ligand = "Rosi").
#
################################################################################

run_ligand_bias_scatter <- function(
    config,
    alpha = 0.05,
    reference_gene_symbol = "RPLP0",
    reference_ligand = "Rosi",
    figure_width = 14,
    figure_height = 11,
    figure_dpi = 600
) {

    message("Building per-compound significant-bias LFC scatter plot...")

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    bias_dir <- file.path(config$output_directory, "bias")

    bias_table <- read.csv(
        file.path(bias_dir, sprintf("ligand_bias_ref_%s_gene_%s.csv", reference_ligand, reference_gene_symbol))
    )

    sig_table <- bias_table[!is.na(bias_table$padj_bias) & bias_table$padj_bias < alpha, ]

    if (nrow(sig_table) == 0) {
        message("No genes with significant bias at this alpha; nothing to plot.")
        return(invisible(NULL))
    }

    n_per_compound <- stats::setNames(
        vapply(unique(bias_table$compound), function(cmpd) sum(sig_table$compound == cmpd), integer(1)),
        unique(bias_table$compound)
    )

    sig_table$compound_label <- sprintf(
        "%s (n = %d)", sig_table$compound, n_per_compound[sig_table$compound]
    )

    compound_order <- names(sort(n_per_compound, decreasing = TRUE))
    label_order <- sprintf("%s (n = %d)", compound_order, n_per_compound[compound_order])
    sig_table$compound_label <- factor(sig_table$compound_label, levels = label_order)

    scatter_plot <- ggplot2::ggplot(
        sig_table,
        ggplot2::aes(x = reference_log2FoldChange, y = log2FoldChange)
    ) +
        ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
        ggplot2::geom_point(alpha = 0.4, size = 0.8, color = "#d95f02") +
        ggplot2::facet_wrap(~compound_label, scales = "free") +
        ggplot2::labs(
            title = sprintf(
                "Genes with Significant Ligand Bias vs. %s (padj_bias < %g)",
                reference_ligand, alpha
            ),
            subtitle = "Dashed line: y = x (no bias). Distance from the line is what the bias test detects.",
            x = sprintf("%s log2FoldChange", reference_ligand),
            y = "Test ligand log2FoldChange"
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
            plot.title = ggplot2::element_text(size = 14),
            plot.subtitle = ggplot2::element_text(size = 10),
            strip.text = ggplot2::element_text(size = 8)
        )

    figure_dir <- file.path(bias_dir, "Figures")
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    filename_base <- sprintf("significant_bias_scatter_ref_%s_gene_%s", reference_ligand, reference_gene_symbol)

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

    message("Significant-bias LFC scatter plot complete.")

    list(sig_table = sig_table, plot = scatter_plot)

}
