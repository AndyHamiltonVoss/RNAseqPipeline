################################################################################
# RNAseqPipeline
#
# File: compound_jaccard_size_disparity.R
#
# Description:
#   Tests whether low pairwise Jaccard overlap between AMP0961 compounds
#   (R/compound_similarity.R) is explainable by gene-set-SIZE disparity
#   between the two compounds, rather than genuinely different biology --
#   a known Jaccard-index artifact (|A n B| / |A u B| is driven down when
#   |A| and |B| differ a lot, even if the smaller set is nearly a subset
#   of the larger one). Joins the already-saved top-dose DEG counts
#   (R/de_gene_heatmap.R) with the already-saved direction-split Jaccard
#   matrices (R/compound_similarity.R), per compound pair, separately for
#   up- and down-regulated gene sets. Reads already-saved CSVs from disk
#   rather than taking run_compound_similarity()'s in-memory output, so
#   it can be rerun in seconds without rerunning that whole analysis --
#   the same pattern R/gene_vs_pathway_correlation_comparison.R uses.
#
#   Also fits jaccard ~ size_ratio and ranks each compound by its mean
#   residual across all pairs it appears in, isolating which compounds
#   are more (or less) distinct from the rest than gene-set size alone
#   would predict.
#
################################################################################

#===============================================================================
# Run the Jaccard vs. Gene-Set-Size-Disparity Diagnostic (Up and Down
# Separately)
#===============================================================================

run_compound_jaccard_size_disparity <- function(config) {

    message("Running compound Jaccard vs. gene-set-size disparity diagnostic...")

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    if (!requireNamespace("ggrepel", quietly = TRUE)) {
        stop("Package 'ggrepel' is required.")
    }

    table_dir <- file.path(config$output_directory, "DESeq2", "Tables")
    figure_dir <- file.path(config$output_directory, "DESeq2", "Figures")

    #===========================================================================
    # Read the Already-Saved Jaccard Matrices and Top-Dose Gene Counts
    #===========================================================================

    read_matrix <- function(path) as.matrix(read.csv(path, row.names = 1, check.names = FALSE))

    jaccard_up <- read_matrix(file.path(table_dir, "compound_jaccard_up.csv"))
    jaccard_down <- read_matrix(file.path(table_dir, "compound_jaccard_down.csv"))

    dose_counts <- utils::read.csv(file.path(table_dir, "de_gene_counts_by_dose.csv"), stringsAsFactors = FALSE)

    # Same top-dose selection rule run_compound_similarity()/
    # run_gene_rank_overlap() already use, so these n_up/n_down values
    # match the exact gene sets the Jaccard matrices were built from.
    top_dose_counts <- do.call(
        rbind,
        lapply(split(dose_counts, dose_counts$compound), function(d) d[which.max(d$dose_nM), ])
    )

    rownames(top_dose_counts) <- top_dose_counts$compound

    compounds <- Reduce(intersect, list(rownames(jaccard_up), rownames(jaccard_down), top_dose_counts$compound))
    compounds <- sort(compounds)

    message(sprintf("Comparing %d compounds common to the Jaccard matrices and the DEG count table.", length(compounds)))

    #===========================================================================
    # Build the Long Pairwise Table, One Direction at a Time
    #===========================================================================

    pair_idx <- utils::combn(compounds, 2)

    build_disparity_table <- function(jaccard_matrix, count_col) {

        n_genes_a <- top_dose_counts[pair_idx[1, ], count_col]
        n_genes_b <- top_dose_counts[pair_idx[2, ], count_col]

        table <- data.frame(
            compound_a = pair_idx[1, ],
            compound_b = pair_idx[2, ],
            n_genes_a = n_genes_a,
            n_genes_b = n_genes_b,
            # Scale-invariant disparity metric, bounded [0, 1]: 1 = equal-
            # sized gene sets, -> 0 = highly disparate. Preferred over the
            # raw absolute difference |n_a - n_b|, which would treat a
            # 500-vs-1000-gene gap as 50x "worse" than a 10-vs-20-gene gap
            # purely from magnitude, even though both are the same
            # proportional disparity.
            size_ratio = pmin(n_genes_a, n_genes_b) / pmax(n_genes_a, n_genes_b),
            jaccard = mapply(function(a, b) jaccard_matrix[a, b], pair_idx[1, ], pair_idx[2, ]),
            stringsAsFactors = FALSE
        )

        table <- table[!is.na(table$jaccard) & !is.nan(table$size_ratio), ]

        # A single-column data.frame extraction (df[rows, col]) drops
        # row names, so attach them explicitly before which.max/min --
        # otherwise names() on the result is NULL and every pair falls
        # through to "neither".
        global_counts <- top_dose_counts[compounds, count_col]
        names(global_counts) <- compounds

        largest_compound <- names(which.max(global_counts))
        smallest_compound <- names(which.min(global_counts))

        table$extreme_compound <- ifelse(
            table$compound_a %in% c(largest_compound, smallest_compound) | table$compound_b %in% c(largest_compound, smallest_compound),
            ifelse(table$compound_a == largest_compound | table$compound_b == largest_compound, "largest", "smallest"),
            "neither"
        )

        table

    }

    disparity_up <- build_disparity_table(jaccard_up, "n_up")
    disparity_down <- build_disparity_table(jaccard_down, "n_down")

    #===========================================================================
    # Residual Ranking: Which Compounds Are More Distinct Than Size Alone
    # Predicts
    #===========================================================================
    #
    # Fits jaccard ~ size_ratio and ranks each compound by the average
    # residual across every pair it appears in. A consistently negative
    # mean residual means a compound sits below the size-disparity trend
    # line more often than not -- less similar to everyone else than its
    # gene-set size alone would predict, i.e. genuinely divergent biology
    # net of the size confound above.
    #===========================================================================

    compute_residual_ranking <- function(table) {

        fit <- stats::lm(jaccard ~ size_ratio, data = table)
        table$residual <- stats::residuals(fit)

        long <- rbind(
            data.frame(compound = table$compound_a, residual = table$residual, stringsAsFactors = FALSE),
            data.frame(compound = table$compound_b, residual = table$residual, stringsAsFactors = FALSE)
        )

        ranking <- stats::aggregate(residual ~ compound, data = long, FUN = mean)
        names(ranking)[names(ranking) == "residual"] <- "mean_residual"
        ranking <- ranking[order(ranking$mean_residual), ]
        rownames(ranking) <- NULL

        list(fit = fit, table_with_residual = table, ranking = ranking)

    }

    residual_up <- compute_residual_ranking(disparity_up)
    residual_down <- compute_residual_ranking(disparity_down)

    disparity_up <- residual_up$table_with_residual
    disparity_down <- residual_down$table_with_residual

    #===========================================================================
    # Correlation Between Size Disparity and Jaccard, Per Direction
    #===========================================================================

    pearson_up <- stats::cor.test(disparity_up$size_ratio, disparity_up$jaccard, method = "pearson")
    spearman_up <- stats::cor.test(disparity_up$size_ratio, disparity_up$jaccard, method = "spearman")

    pearson_down <- stats::cor.test(disparity_down$size_ratio, disparity_down$jaccard, method = "pearson")
    spearman_down <- stats::cor.test(disparity_down$size_ratio, disparity_down$jaccard, method = "spearman")

    #===========================================================================
    # Save Tables
    #===========================================================================

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(disparity_up, file.path(table_dir, "compound_jaccard_size_disparity_up.csv"), row.names = FALSE)
    save_csv(disparity_down, file.path(table_dir, "compound_jaccard_size_disparity_down.csv"), row.names = FALSE)

    save_csv(residual_up$ranking, file.path(table_dir, "compound_jaccard_residual_ranking_up.csv"), row.names = FALSE)
    save_csv(residual_down$ranking, file.path(table_dir, "compound_jaccard_residual_ranking_down.csv"), row.names = FALSE)

    #===========================================================================
    # Scatter Plots: Size Ratio vs. Jaccard, One Per Direction
    #===========================================================================

    make_disparity_plot <- function(table, pearson, spearman, direction_label, n_label = 5) {

        label_data <- table[order(table$size_ratio), ][seq_len(min(n_label, nrow(table))), ]
        label_data$pair_label <- paste(label_data$compound_a, label_data$compound_b, sep = " / ")

        ggplot2::ggplot(table, ggplot2::aes(x = size_ratio, y = jaccard)) +
            ggplot2::geom_smooth(method = "lm", color = "grey30", se = TRUE) +
            ggplot2::geom_point(ggplot2::aes(color = extreme_compound), alpha = 0.7) +
            ggrepel::geom_text_repel(
                data = label_data,
                ggplot2::aes(label = pair_label),
                size = 3, max.overlaps = Inf, segment.size = 0.3
            ) +
            ggplot2::scale_color_manual(values = c(largest = "#b2182b", smallest = "#2166ac", neither = "grey40")) +
            ggplot2::labs(
                title = sprintf("Jaccard Overlap vs. Gene-Set-Size Disparity (%s Genes, Top Dose)", direction_label),
                subtitle = sprintf(
                    "Pearson r = %.2f (p = %.3g); Spearman rho = %.2f (p = %.3g); n = %d compound pairs",
                    pearson$estimate, pearson$p.value, spearman$estimate, spearman$p.value, nrow(table)
                ),
                x = "Size ratio: min(n genes A, n genes B) / max(n genes A, n genes B)",
                y = sprintf("Jaccard overlap (%s genes)", tolower(direction_label)),
                color = sprintf("Has largest/smallest\n%s-gene compound", tolower(direction_label))
            ) +
            ggplot2::theme_bw()

    }

    plot_up <- make_disparity_plot(disparity_up, pearson_up, spearman_up, "Up-Regulated")
    plot_down <- make_disparity_plot(disparity_down, pearson_down, spearman_down, "Down-Regulated")

    #===========================================================================
    # Bar Charts: Residual Ranking, One Per Direction
    #===========================================================================

    make_residual_ranking_plot <- function(ranking, direction_label) {

        ggplot2::ggplot(ranking, ggplot2::aes(x = reorder(compound, mean_residual), y = mean_residual)) +
            ggplot2::geom_col(fill = "#b2182b") +
            ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
            ggplot2::labs(
                title = sprintf("Which Compounds Are More Distinct Than Gene-Set Size Alone Predicts (%s Genes)", direction_label),
                subtitle = "Mean residual from lm(jaccard ~ size_ratio), averaged across all pairs involving each compound; negative = genuinely more distinct biology beyond what set-size disparity explains",
                x = "Compound", y = "Mean Jaccard residual (observed - size-ratio-predicted)"
            ) +
            ggplot2::theme_bw() +
            ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

    }

    plot_residual_up <- make_residual_ranking_plot(residual_up$ranking, "Up-Regulated")
    plot_residual_down <- make_residual_ranking_plot(residual_down$ranking, "Down-Regulated")

    plot_width <- max(config$figure_width, 11)
    plot_height <- max(config$figure_height, 8)

    save_disparity_plot <- function(plot, basename) {

        if (isTRUE(config$save_png)) {
            ggplot2::ggsave(
                file.path(figure_dir, paste0(basename, ".png")),
                plot = plot, width = plot_width, height = plot_height, dpi = config$figure_dpi
            )
        }

        if (isTRUE(config$save_pdf)) {
            ggplot2::ggsave(
                file.path(figure_dir, paste0(basename, ".pdf")),
                plot = plot, width = plot_width, height = plot_height
            )
        }

    }

    save_disparity_plot(plot_up, "Compound_jaccard_size_disparity_up")
    save_disparity_plot(plot_down, "Compound_jaccard_size_disparity_down")

    save_disparity_plot(plot_residual_up, "Compound_jaccard_residual_ranking_up")
    save_disparity_plot(plot_residual_down, "Compound_jaccard_residual_ranking_down")

    message("Compound Jaccard vs. gene-set-size disparity diagnostic complete.")

    list(
        disparity_up = disparity_up, disparity_down = disparity_down,
        pearson_up = pearson_up, spearman_up = spearman_up,
        pearson_down = pearson_down, spearman_down = spearman_down,
        plot_up = plot_up, plot_down = plot_down,
        residual_fit_up = residual_up$fit, residual_ranking_up = residual_up$ranking, plot_residual_up = plot_residual_up,
        residual_fit_down = residual_down$fit, residual_ranking_down = residual_down$ranking, plot_residual_down = plot_residual_down
    )

}
