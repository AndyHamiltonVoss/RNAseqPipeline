################################################################################
# RNAseqPipeline
#
# File: gene_filter_diagnostic.R
#
# Description:
#   Sanity check for the low-count gene filter (filter_low_counts() /
#   filter_low_counts_edger() / filter_low_counts_cpm() /
#   filter_low_counts_mean(), see R/io.R): compares each gene's mean raw
#   read count across ALL samples between the genes the filter kept and
#   the genes it eliminated. A well-behaved filter should show a clean
#   separation -- eliminated genes clustered at low mean counts, kept
#   genes substantially higher -- rather than large overlap, which would
#   suggest the filter is cutting through the middle of real signal.
#
################################################################################

#===============================================================================
# Run Gene Filter Diagnostic
#===============================================================================

run_gene_filter_diagnostic <- function(raw_counts, filtered_counts, config) {

    message("Running gene filter diagnostic (mean read count, kept vs. eliminated)...")

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    all_genes <- rownames(raw_counts)
    kept_genes <- rownames(filtered_counts)

    mean_count <- rowMeans(as.matrix(raw_counts))

    status_table <- data.frame(
        gene = all_genes,
        mean_count = as.numeric(mean_count[all_genes]),
        status = ifelse(all_genes %in% kept_genes, "Kept", "Eliminated"),
        stringsAsFactors = FALSE
    )

    summary_table <- do.call(rbind, lapply(c("Eliminated", "Kept"), function(s) {
        x <- status_table$mean_count[status_table$status == s]
        data.frame(
            status = s,
            n_genes = length(x),
            mean_of_means = mean(x),
            median_of_means = stats::median(x),
            min = min(x),
            max = max(x),
            stringsAsFactors = FALSE
        )
    }))

    output_dir <- file.path(config$output_directory, "QC", "Gene_filter_diagnostic")

    table_dir <- file.path(output_dir, "Tables")
    figure_dir <- file.path(output_dir, "Figures")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        status_table,
        file.path(table_dir, "gene_filter_mean_count_by_status.csv"),
        row.names = FALSE
    )

    save_csv(
        summary_table,
        file.path(table_dir, "gene_filter_mean_count_summary.csv"),
        row.names = FALSE
    )

    status_table$status <- factor(status_table$status, levels = c("Eliminated", "Kept"))

    filter_plot <- ggplot2::ggplot(
        status_table,
        ggplot2::aes(x = status, y = mean_count + 1, fill = status)
    ) +
        ggplot2::geom_violin(alpha = 0.6, trim = FALSE) +
        ggplot2::geom_boxplot(width = 0.15, outlier.size = 0.5, alpha = 0.8) +
        ggplot2::scale_y_log10() +
        ggplot2::scale_fill_manual(values = c(Eliminated = "#d95f02", Kept = "#1b9e77")) +
        ggplot2::labs(
            title = "Mean Read Count per Gene: Eliminated vs. Kept by the Gene Filter",
            subtitle = sprintf(
                "%d eliminated, %d kept (gene_filter_method = %s)",
                summary_table$n_genes[summary_table$status == "Eliminated"],
                summary_table$n_genes[summary_table$status == "Kept"],
                if (!is.null(config$gene_filter_method)) config$gene_filter_method else "flat (filter_low_counts)"
            ),
            x = NULL, y = "Mean read count across all samples + 1 (log10 scale)"
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(legend.position = "none")

    if (isTRUE(config$save_png)) {
        ggplot2::ggsave(
            file.path(figure_dir, "Gene_filter_mean_count_comparison.png"),
            plot = filter_plot,
            width = config$figure_width, height = config$figure_height, dpi = config$figure_dpi
        )
    }

    if (isTRUE(config$save_pdf)) {
        ggplot2::ggsave(
            file.path(figure_dir, "Gene_filter_mean_count_comparison.pdf"),
            plot = filter_plot,
            width = config$figure_width, height = config$figure_height
        )
    }

    message("Gene filter diagnostic complete.")

    return(
        list(
            status_table = status_table,
            summary_table = summary_table,
            plot = filter_plot
        )
    )

}
