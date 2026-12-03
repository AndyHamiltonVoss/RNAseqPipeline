################################################################################
# RNAseqPipeline
#
# File: compound_jaccard_rank_summary.R
#
# Description:
#   Summarizes R/gene_rank_overlap.R's already-saved, size-confound-free
#   compound x compound Jaccard matrix (fixed top-N genes per compound,
#   ranked by log2FoldChange, not significance-filtered -- so N is the
#   same for every compound regardless of how many genes it actually has
#   significant) into a per-compound ranking: each compound's mean
#   Jaccard overlap to every other compound. Low mean Jaccard means a
#   compound regulates a genuinely different set of genes from the rest,
#   independent of the gene-set-size artifact tested in
#   R/compound_jaccard_size_disparity.R. Reads already-saved CSVs from
#   disk rather than taking run_gene_rank_overlap()'s in-memory output,
#   so it can be rerun in seconds without rerunning that whole analysis --
#   the same pattern R/compound_jaccard_size_disparity.R uses.
#
################################################################################

#===============================================================================
# Run the Compound Jaccard Rank Summary (Up and Down Separately)
#===============================================================================

run_compound_jaccard_rank_summary <- function(config) {

    message("Running compound Jaccard rank summary (size-confound-free)...")

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    diagnostic_dir <- file.path(config$output_directory, "gene_diagnostic")

    #===========================================================================
    # Read the Already-Saved Fixed-N Jaccard Matrices
    #===========================================================================

    rep_n <- config$gene_rank_overlap_n

    read_matrix <- function(path) as.matrix(read.csv(path, row.names = 1, check.names = FALSE))

    up_matrix <- read_matrix(file.path(diagnostic_dir, sprintf("gene_rank_overlap_up_jaccard_n%d.csv", rep_n)))
    down_matrix <- read_matrix(file.path(diagnostic_dir, sprintf("gene_rank_overlap_down_jaccard_n%d.csv", rep_n)))

    stopifnot(identical(sort(rownames(up_matrix)), sort(rownames(down_matrix))))

    message(sprintf("Ranking %d compounds by mean Jaccard overlap at N=%d.", nrow(up_matrix), rep_n))

    #===========================================================================
    # Per-Compound Mean Jaccard to All Other Compounds
    #===========================================================================

    summarize_matrix <- function(m) {

        diag(m) <- NA
        row_means <- rowMeans(m, na.rm = TRUE)

        ranking <- data.frame(
            compound = names(row_means),
            mean_jaccard = as.numeric(row_means),
            stringsAsFactors = FALSE
        )

        ranking <- ranking[order(ranking$mean_jaccard), ]
        ranking$rank <- seq_len(nrow(ranking))
        rownames(ranking) <- NULL

        ranking

    }

    rank_summary_up <- summarize_matrix(up_matrix)
    rank_summary_down <- summarize_matrix(down_matrix)

    #===========================================================================
    # Save Tables
    #===========================================================================

    dir.create(diagnostic_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(rank_summary_up, file.path(diagnostic_dir, "compound_jaccard_rank_summary_up.csv"), row.names = FALSE)
    save_csv(rank_summary_down, file.path(diagnostic_dir, "compound_jaccard_rank_summary_down.csv"), row.names = FALSE)

    #===========================================================================
    # Bar Charts: Mean Jaccard Ranking, One Per Direction
    #===========================================================================

    make_rank_summary_plot <- function(ranking, direction_label) {

        ggplot2::ggplot(ranking, ggplot2::aes(x = reorder(compound, mean_jaccard), y = mean_jaccard)) +
            ggplot2::geom_col(fill = "steelblue") +
            ggplot2::geom_hline(yintercept = mean(ranking$mean_jaccard), linetype = "dashed", color = "grey30") +
            ggplot2::labs(
                title = sprintf("Compound Distinctiveness: Mean Jaccard Overlap to Other Compounds (Top %d Rank-Based Genes)", rep_n),
                subtitle = sprintf(
                    "Lower = more distinct from the other %d compounds; size-confound-free (fixed N=%d top-ranked %s genes, not significance-filtered); dashed line = overall mean",
                    nrow(ranking) - 1, rep_n, tolower(direction_label)
                ),
                x = "Compound", y = "Mean pairwise Jaccard (vs. other compounds)"
            ) +
            ggplot2::theme_bw() +
            ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

    }

    plot_up <- make_rank_summary_plot(rank_summary_up, "Up-Regulated")
    plot_down <- make_rank_summary_plot(rank_summary_down, "Down-Regulated")

    save_rank_summary_plot <- function(plot, basename) {

        if (isTRUE(config$save_png)) {
            ggplot2::ggsave(
                file.path(diagnostic_dir, paste0(basename, ".png")),
                plot = plot, width = config$figure_width, height = config$figure_height, dpi = config$figure_dpi
            )
        }

        if (isTRUE(config$save_pdf)) {
            ggplot2::ggsave(
                file.path(diagnostic_dir, paste0(basename, ".pdf")),
                plot = plot, width = config$figure_width, height = config$figure_height
            )
        }

    }

    save_rank_summary_plot(plot_up, "Compound_jaccard_rank_summary_up")
    save_rank_summary_plot(plot_down, "Compound_jaccard_rank_summary_down")

    message("Compound Jaccard rank summary complete.")

    list(
        rank_summary_up = rank_summary_up, rank_summary_down = rank_summary_down,
        plot_up = plot_up, plot_down = plot_down
    )

}
