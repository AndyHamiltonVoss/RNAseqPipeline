################################################################################
# RNAseqPipeline
#
# File: ligand_bias_external.R
#
# Description:
#   Same per-gene ligand bias calculation as R/ligand_bias.R, adapted for
#   the reprocessed published dataset (Rayl et al. 2024, via
#   R/external_comparison.R's run_published_reprocessing()). Two
#   structural differences from the main AMP0786/AMP0961 datasets rule
#   out reusing run_ligand_bias() directly:
#     - Single dose per compound (gw1929/mrl24/rosi, each one
#       concentration vs. dmso) -- no dose series, so no
#       discover_dose_groups()/top-dose selection is needed or possible
#       (parse_dose_group() would return NULL for all three, since
#       there's no dose suffix to parse).
#     - DESeq2's "gene" column is already a gene SYMBOL in this dataset
#       (e.g. "RPLP0" directly), not an ENSEMBL ID -- no bitr() mapping
#       step needed for the reference gene.
#
#     s(g) = log10(2) * (log2FC_ref_ligand(g) - log2FC_test_ligand(g))
#     bias(g) = (s(g) - s(r)) / sqrt(2)
#
#   with the same error propagation as R/ligand_bias.R (four independent
#   log2FC terms, each carrying coefficient magnitude log10(2)/sqrt(2)),
#   and the same per-compound BH adjustment of p_value -> padj_bias.
#
#   Entry point: run_ligand_bias_external(config,
#   reference_gene_symbol = "RPLP0", reference_ligand = "rosi").
#
################################################################################

run_ligand_bias_external <- function(
    config,
    reference_gene_symbol = "RPLP0",
    reference_ligand = "rosi"
) {

    message(sprintf(
        "Computing per-gene ligand bias on the external (Rayl et al. 2024) dataset (reference ligand = %s, reference gene = %s)...",
        reference_ligand, reference_gene_symbol
    ))

    table_dir <- file.path(config$output_directory, "External_DESeq2", "DESeq2", "Tables")

    shrunk_files <- list.files(table_dir, pattern = "^DESeq2_group_.*_shrunk\\.csv$")

    compounds <- sub("^DESeq2_group_(.*)_vs_.*_shrunk\\.csv$", "\\1", shrunk_files)

    if (!(reference_ligand %in% compounds)) {
        stop("Reference ligand '", reference_ligand, "' not found among: ", paste(compounds, collapse = ", "))
    }

    read_results <- function(compound) {
        file <- shrunk_files[compounds == compound]
        read.csv(file.path(table_dir, file))
    }

    reference_results <- read_results(reference_ligand)

    lfc_reference_ligand <- stats::setNames(reference_results$log2FoldChange, reference_results$gene)
    padj_reference_ligand <- stats::setNames(reference_results$padj, reference_results$gene)
    lfcse_reference_ligand <- stats::setNames(reference_results$lfcSE, reference_results$gene)

    if (!(reference_gene_symbol %in% names(lfc_reference_ligand))) {
        stop(
            "Reference gene '", reference_gene_symbol,
            "' not found in the reference ligand's DESeq2 results."
        )
    }

    test_ligands <- setdiff(compounds, reference_ligand)

    log10_2 <- log10(2)

    bias_rows <- lapply(test_ligands, function(compound) {

        test_results <- read_results(compound)

        lfc_test_ligand <- stats::setNames(test_results$log2FoldChange, test_results$gene)
        lfcse_test_ligand <- stats::setNames(test_results$lfcSE, test_results$gene)

        s_reference_gene <- log10_2 * (
            lfc_reference_ligand[reference_gene_symbol] - lfc_test_ligand[reference_gene_symbol]
        )

        common_genes <- intersect(names(lfc_reference_ligand), test_results$gene)

        s_gene <- log10_2 * (
            lfc_reference_ligand[common_genes] - lfc_test_ligand[common_genes]
        )

        bias <- (s_gene - s_reference_gene) / sqrt(2)

        gene_lfcse <- test_results$lfcSE[match(common_genes, test_results$gene)]
        reference_gene_lfcse <- lfcse_reference_ligand[common_genes]
        reference_gene_lfcse_test_ligand <- unname(lfcse_test_ligand[reference_gene_symbol])
        reference_gene_lfcse_reference_ligand <- unname(lfcse_reference_ligand[reference_gene_symbol])

        bias_se <- (log10_2 / sqrt(2)) * sqrt(
            gene_lfcse^2 + reference_gene_lfcse^2 +
                reference_gene_lfcse_test_ligand^2 + reference_gene_lfcse_reference_ligand^2
        )

        z_score <- bias / bias_se

        p_value <- 2 * stats::pnorm(-abs(z_score))

        data.frame(
            gene = common_genes,
            compound = compound,
            baseMean = test_results$baseMean[match(common_genes, test_results$gene)],
            log2FoldChange = test_results$log2FoldChange[match(common_genes, test_results$gene)],
            lfcSE = gene_lfcse,
            padj = test_results$padj[match(common_genes, test_results$gene)],
            reference_log2FoldChange = lfc_reference_ligand[common_genes],
            reference_lfcSE = reference_gene_lfcse,
            reference_padj = padj_reference_ligand[common_genes],
            reference_gene_lfcSE_test_ligand = reference_gene_lfcse_test_ligand,
            reference_gene_lfcSE_reference_ligand = reference_gene_lfcse_reference_ligand,
            bias = as.numeric(bias),
            bias_SE = as.numeric(bias_se),
            z_score = as.numeric(z_score),
            p_value = as.numeric(p_value),
            stringsAsFactors = FALSE
        )

    })

    bias_table <- do.call(rbind, bias_rows)
    rownames(bias_table) <- NULL

    bias_table$padj_bias <- stats::ave(
        bias_table$p_value, bias_table$compound,
        FUN = function(p) stats::p.adjust(p, method = "BH")
    )

    bias_dir <- file.path(config$output_directory, "External_DESeq2", "bias")
    dir.create(bias_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        bias_table,
        file.path(
            bias_dir,
            sprintf("ligand_bias_ref_%s_gene_%s.csv", reference_ligand, reference_gene_symbol)
        ),
        row.names = FALSE
    )

    message("Per-gene ligand bias (external dataset) complete.")

    list(bias_table = bias_table, reference_ligand = reference_ligand, test_ligands = test_ligands)

}
