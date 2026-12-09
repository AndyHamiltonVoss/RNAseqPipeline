################################################################################
# RNAseqPipeline
#
# File: pathway_gene_count_barplot.R
#
# Description:
#   Bar chart of how many genes were fed into the KEGG/Reactome/GO BP
#   dose-response ORA (R/pathway_dose_dotplot.R and its per-source
#   drivers) -- i.e. how many genes passed the same cutoff used there
#   (log2FoldChange > 1 for up / < -1 for down, padj < 0.05 by default),
#   per compound/dose group. One bar chart, faceted by compound, dose on
#   the x-axis (every tested dose, even ones with zero genes), up/down
#   gene count dodged bars on the y-axis.
#
#   Entry point: run_pathway_gene_count_barplot(config, log2fc_cutoff = 1,
#   alpha = 0.05).
#
################################################################################

run_pathway_gene_count_barplot <- function(
    config, log2fc_cutoff = 1, alpha = 0.05,
    figure_width = 14, figure_height = 10, figure_dpi = 600
) {

    message("Building pathway-analysis input gene count bar chart...")

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    dose_groups <- discover_dose_groups(config$output_directory, config$reference_group)

    rows <- list()

    for (i in seq_len(nrow(dose_groups))) {

        group <- dose_groups$group[i]

        deseq2_file <- file.path(
            config$output_directory, "DESeq2", "Tables",
            paste0("DESeq2_group_", group, "_vs_", config$reference_group, "_shrunk.csv")
        )

        results_table <- read.csv(deseq2_file)

        classified <- classify_genes(
            results_table, "gene", "log2FoldChange", "padj",
            alpha, log2fc_cutoff
        )

        rows[[length(rows) + 1]] <- data.frame(
            compound = dose_groups$compound[i],
            dose_nM = dose_groups$dose_nM[i],
            direction = c("up", "down"),
            n_genes = c(length(classified$up), length(classified$down)),
            stringsAsFactors = FALSE
        )

    }

    count_table <- do.call(rbind, rows)

    table_dir <- file.path(config$output_directory, "QC", "Pathway_analysis_gene_counts", "Tables")
    figure_dir <- file.path(config$output_directory, "QC", "Pathway_analysis_gene_counts", "Figures")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        count_table,
        file.path(table_dir, "pathway_analysis_gene_counts.csv"),
        row.names = FALSE
    )

    count_table$dose_label <- factor(
        format_dose_label(count_table$dose_nM),
        levels = format_dose_label(sort(unique(count_table$dose_nM)))
    )

    count_table$direction <- factor(count_table$direction, levels = c("up", "down"))

    count_plot <- ggplot2::ggplot(
        count_table,
        ggplot2::aes(x = dose_label, y = n_genes, fill = direction)
    ) +
        ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.7) +
        ggplot2::facet_wrap(~compound, scales = "free_x") +
        ggplot2::scale_fill_manual(values = c(up = "#d95f02", down = "#1b9e77")) +
        ggplot2::labs(
            title = "Genes Used in the Pathway Analysis (KEGG/Reactome/GO BP)",
            subtitle = sprintf(
                "Per compound/dose, log2FoldChange > %g (up) or < -%g (down), padj < %g",
                log2fc_cutoff, log2fc_cutoff, alpha
            ),
            x = NULL, y = "Number of genes", fill = "Direction"
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 7),
            strip.text = ggplot2::element_text(size = 8)
        )

    if (isTRUE(config$save_png)) {
        ggplot2::ggsave(
            file.path(figure_dir, "Pathway_analysis_gene_counts.png"),
            plot = count_plot, width = figure_width, height = figure_height, dpi = figure_dpi
        )
    }

    if (isTRUE(config$save_pdf)) {
        ggplot2::ggsave(
            file.path(figure_dir, "Pathway_analysis_gene_counts.pdf"),
            plot = count_plot, width = figure_width, height = figure_height
        )
    }

    message("Pathway-analysis input gene count bar chart complete.")

    list(count_table = count_table, plot = count_plot)

}
