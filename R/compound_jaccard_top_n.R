################################################################################
# RNAseqPipeline
#
# File: compound_jaccard_top_n.R
#
# Description:
#   All-compound pairwise Jaccard similarity (R/compound_similarity.R's
#   jaccard_up_matrix counterpart), but built from
#   R/top_n_significant_gene_sets.R's selection instead of
#   classify_genes(): among genes with padj < alpha at each compound's
#   own highest tested dose, rank by log2FoldChange and keep the top N
#   (default 500) upregulated genes. Every compound's set is identical
#   in size (unless it simply doesn't have N significant upregulated
#   genes), which R/compound_jaccard_size_disparity.R already showed
#   drives a large share of the raw significance-based Jaccard matrix's
#   variation.
#
#   Entry point: run_compound_jaccard_top_n(config, top_n = 500,
#   alpha = 0.05).
#
################################################################################

run_compound_jaccard_top_n <- function(
    config,
    top_n = 500,
    alpha = 0.05,
    min_base_mean = 10
) {

    message(sprintf("Running top-%d-by-LFC significant-gene Jaccard similarity...", top_n))

    if (!requireNamespace("pheatmap", quietly = TRUE)) {
        stop("Package 'pheatmap' is required.")
    }

    table_dir <- file.path(config$output_directory, "DESeq2", "Tables")
    figure_dir <- file.path(config$output_directory, "DESeq2", "Figures")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    gene_sets_built <- build_top_n_significant_gene_sets(
        config, top_n = top_n, alpha = alpha, min_base_mean = min_base_mean
    )

    per_compound <- gene_sets_built$per_compound
    compounds <- sort(names(per_compound))

    message(sprintf("Comparing %d compounds at their highest tested dose.", length(compounds)))

    jaccard_up_matrix <- matrix(
        NA_real_,
        nrow = length(compounds), ncol = length(compounds),
        dimnames = list(compounds, compounds)
    )

    for (i in compounds) {
        for (j in compounds) {

            up_union <- length(union(per_compound[[i]]$up, per_compound[[j]]$up))

            jaccard_up_matrix[i, j] <- if (up_union == 0) {
                NA_real_
            } else {
                length(intersect(per_compound[[i]]$up, per_compound[[j]]$up)) / up_union
            }

        }
    }

    save_csv(
        jaccard_up_matrix,
        file.path(table_dir, sprintf("compound_jaccard_top%d_up.csv", top_n))
    )

    heatmap_height <- max(config$figure_height, length(compounds) * 0.5)
    heatmap_width <- heatmap_height + 2

    heatmap_title <- sprintf(
        "Compound Similarity: Jaccard Overlap of Top %d Upregulated Genes by LFC (padj < %g, Top Dose)",
        top_n, alpha
    )

    if (isTRUE(config$save_png)) {
        pheatmap::pheatmap(
            jaccard_up_matrix,
            cluster_rows = isTRUE(config$cluster_rows),
            cluster_cols = isTRUE(config$cluster_columns),
            display_numbers = TRUE,
            number_format = "%.2f",
            main = heatmap_title,
            filename = file.path(figure_dir, sprintf("Compound_jaccard_top%d_up_heatmap.png", top_n)),
            width = heatmap_width,
            height = heatmap_height,
            res = config$figure_dpi
        )
    }

    if (isTRUE(config$save_pdf)) {
        pheatmap::pheatmap(
            jaccard_up_matrix,
            cluster_rows = isTRUE(config$cluster_rows),
            cluster_cols = isTRUE(config$cluster_columns),
            display_numbers = TRUE,
            number_format = "%.2f",
            main = heatmap_title,
            filename = file.path(figure_dir, sprintf("Compound_jaccard_top%d_up_heatmap.pdf", top_n)),
            width = heatmap_width,
            height = heatmap_height
        )
    }

    message("Top-N-by-LFC significant-gene Jaccard similarity complete.")

    list(jaccard_up_matrix = jaccard_up_matrix, per_compound = per_compound)

}
