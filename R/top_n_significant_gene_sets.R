################################################################################
# RNAseqPipeline
#
# File: top_n_significant_gene_sets.R
#
# Description:
#   Shared helper: for every compound's own highest tested dose, take
#   genes with padj < alpha, rank by log2FoldChange, and keep the top N
#   (default 500) -- descending (most positive) for "up", ascending
#   (most negative) for "down". Used by both R/ligand_group_venn_top_n.R
#   (within-group Venn diagrams) and R/compound_jaccard_top_n.R
#   (all-compound pairwise Jaccard), so the gene-selection rule can't
#   drift between the two.
#
#   Entry point: build_top_n_significant_gene_sets(config, top_n = 500,
#   alpha = 0.05, min_base_mean = 10).
#
################################################################################

build_top_n_significant_gene_sets <- function(
    config,
    top_n = 500,
    alpha = 0.05,
    min_base_mean = 10
) {

    table_dir <- file.path(config$output_directory, "DESeq2", "Tables")

    dose_groups <- discover_dose_groups(config$output_directory, config$reference_group)

    top_dose_table <- do.call(
        rbind,
        lapply(split(dose_groups, dose_groups$compound), function(d) {
            d[which.max(d$dose_nM), ]
        })
    )

    per_compound <- stats::setNames(
        lapply(top_dose_table$compound, function(cmpd) {

            group <- top_dose_table$group[top_dose_table$compound == cmpd]

            results <- read.csv(
                file.path(
                    table_dir,
                    paste0("DESeq2_group_", group, "_vs_", config$reference_group, "_shrunk.csv")
                )
            )

            sig <- results[!is.na(results$padj) & results$padj < alpha, ]

            up_ranked <- sig[sig$log2FoldChange > 0, ]
            up_ranked <- up_ranked[order(-up_ranked$log2FoldChange), ]

            down_ranked <- sig[sig$log2FoldChange < 0, ]
            down_ranked <- down_ranked[order(down_ranked$log2FoldChange), ]

            base_mean <- stats::setNames(results$baseMean, results$gene)
            lfc <- stats::setNames(results$log2FoldChange, results$gene)

            up <- head(up_ranked$gene, top_n)
            down <- head(down_ranked$gene, top_n)

            up <- up[base_mean[up] >= min_base_mean]
            down <- down[base_mean[down] >= min_base_mean]

            list(up = up, down = down, base_mean = base_mean, lfc = lfc)

        }),
        top_dose_table$compound
    )

    list(per_compound = per_compound, top_dose_table = top_dose_table)

}
