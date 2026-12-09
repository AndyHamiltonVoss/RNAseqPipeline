################################################################################
# RNAseqPipeline
#
# File: kegg_ora_top_n.R
#
# Description:
#   KEGG ORA (R/pathway_dose_dotplot.R's "all drugs, top dose" dot plot
#   layout only -- there's no dose axis here, since each compound
#   contributes exactly one gene set) using
#   R/top_n_significant_gene_sets.R's selection instead of
#   classify_genes(): among genes with padj < alpha at each compound's
#   own highest tested dose, rank by log2FoldChange and keep the top N
#   (default 500) upregulated genes. Same dense-then-significant-filter
#   design and KEGG universe/ID-mapping as R/kegg_dose_dotplot.R (source
#   that file first for make_kegg_dense_ora()).
#
#   Entry point: run_kegg_ora_top_n(config, top_n = 500, alpha = 0.05,
#   max_pathways = 40).
#
################################################################################

run_kegg_ora_top_n <- function(
    config, top_n = 500, alpha = 0.05, max_pathways = 40,
    figure_width = 10, figure_height = 9, figure_dpi = 600
) {

    message(sprintf("Running KEGG ORA on the top-%d-by-LFC significant upregulated genes...", top_n))

    if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
        stop("Package 'clusterProfiler' is required.")
    }

    table_dir <- file.path(config$output_directory, "KEGG_ORA_top_n", "Tables")
    figure_dir <- file.path(config$output_directory, "KEGG_ORA_top_n", "Figures")
    dense_dir <- file.path(table_dir, "dense")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(dense_dir, recursive = TRUE, showWarnings = FALSE)

    dose_groups <- discover_dose_groups(config$output_directory, config$reference_group)

    gene_sets_built <- build_top_n_significant_gene_sets(config, top_n = top_n, alpha = alpha)

    per_compound <- gene_sets_built$per_compound
    top_dose_table <- gene_sets_built$top_dose_table

    dense_ora_fn <- make_kegg_dense_ora(dose_groups, config)

    rows <- list()

    for (compound in names(per_compound)) {

        gene_list <- per_compound[[compound]]$up

        message(sprintf("  %s (up-regulated, %d genes)", compound, length(gene_list)))

        result <- dense_ora_fn(gene_list)

        if (is.null(result)) next

        result_df <- as.data.frame(result)

        if (nrow(result_df) == 0) next

        save_csv(
            result_df,
            file.path(dense_dir, sprintf("KEGG_top%d_%s_up_dense.csv", top_n, compound)),
            row.names = FALSE
        )

        result_df$compound <- compound
        result_df$dose_nM <- top_dose_table$dose_nM[top_dose_table$compound == compound]

        rows[[length(rows) + 1]] <- result_df

    }

    long_table <- do.call(rbind, rows)

    save_csv(
        long_table,
        file.path(table_dir, sprintf("kegg_top%d_up_long_table.csv", top_n)),
        row.names = FALSE
    )

    sig_table <- long_table[long_table$p.adjust < alpha, ]

    all_drugs <- run_pathway_all_drugs_top_dose_dotplot(
        sig_table, dose_groups, source_label = "KEGG",
        direction_label = sprintf("Up-Regulated_Top%d_by_LFC", top_n),
        table_dir = table_dir, figure_dir = figure_dir,
        max_pathways = max_pathways,
        figure_width = figure_width, figure_height = figure_height, figure_dpi = figure_dpi,
        save_png = isTRUE(config$save_png), save_pdf = isTRUE(config$save_pdf)
    )

    message("KEGG ORA on top-N-by-LFC significant genes complete.")

    list(long_table = long_table, all_drugs = all_drugs)

}
