################################################################################
# RNAseqPipeline
#
# File: ligand_bias_dose_response.R
#
# Description:
#   Same per-gene ligand bias calculation as R/ligand_bias.R, but within
#   a single compound's own dose series instead of across compounds: the
#   compound's own highest tested dose is the reference "ligand", and
#   its own lower doses are the test "ligands". This is the natural
#   control for the across-compound bias analysis -- a lower dose of
#   the SAME ligand is strictly a potency/occupancy difference, not a
#   different signaling mechanism, so it should show much smaller (or
#   no) bias relative to its own top dose than a genuinely biased
#   ligand (e.g. T007, MRL24) shows relative to Rosi's top dose.
#
#     s(g) = log10(2) * (log2FC_top_dose(g) - log2FC_test_dose(g))
#     bias(g) = (s(g) - s(r)) / sqrt(2)
#
#   with the same error propagation and per-dose BH adjustment as
#   R/ligand_bias.R.
#
#   Entry point: run_ligand_bias_dose_response(config,
#   reference_gene_symbol = "RPLP0", compound = "Rosi").
#
################################################################################

run_ligand_bias_dose_response <- function(
    config,
    reference_gene_symbol = "RPLP0",
    compound = "Rosi"
) {

    message(sprintf(
        "Computing per-gene ligand bias across %s's own dose series (reference = top dose, gene = %s)...",
        compound, reference_gene_symbol
    ))

    if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
        stop("Package 'clusterProfiler' is required.")
    }

    table_dir <- file.path(config$output_directory, "DESeq2", "Tables")

    org_pkg <- get_organism_db(config$organism)
    org_db <- get(org_pkg, envir = asNamespace(org_pkg))

    mapping <- suppressMessages(
        clusterProfiler::bitr(
            reference_gene_symbol, fromType = "SYMBOL", toType = "ENSEMBL", OrgDb = org_db
        )
    )

    if (nrow(mapping) == 0) {
        stop("Could not map reference gene symbol '", reference_gene_symbol, "' to an ENSEMBL ID.")
    }

    reference_gene_id <- mapping$ENSEMBL[1]

    dose_groups <- discover_dose_groups(config$output_directory, config$reference_group)

    compound_doses <- dose_groups[dose_groups$compound == compound, ]

    if (nrow(compound_doses) < 2) {
        stop("Need at least 2 doses for '", compound, "'; found ", nrow(compound_doses), ".")
    }

    compound_doses <- compound_doses[order(-compound_doses$dose_nM), ]

    reference_dose_row <- compound_doses[1, ]
    test_dose_rows <- compound_doses[-1, ]

    read_results <- function(group) {
        read.csv(
            file.path(table_dir, paste0("DESeq2_group_", group, "_vs_", config$reference_group, "_shrunk.csv"))
        )
    }

    reference_results <- read_results(reference_dose_row$group)

    lfc_reference_dose <- stats::setNames(reference_results$log2FoldChange, reference_results$gene)
    padj_reference_dose <- stats::setNames(reference_results$padj, reference_results$gene)
    lfcse_reference_dose <- stats::setNames(reference_results$lfcSE, reference_results$gene)

    if (!(reference_gene_id %in% names(lfc_reference_dose))) {
        stop(
            "Reference gene '", reference_gene_symbol, "' (", reference_gene_id,
            ") not found in the top-dose DESeq2 results."
        )
    }

    log10_2 <- log10(2)

    bias_rows <- lapply(seq_len(nrow(test_dose_rows)), function(i) {

        test_dose_nM <- test_dose_rows$dose_nM[i]
        test_group <- test_dose_rows$group[i]

        test_results <- read_results(test_group)

        lfc_test_dose <- stats::setNames(test_results$log2FoldChange, test_results$gene)
        lfcse_test_dose <- stats::setNames(test_results$lfcSE, test_results$gene)

        s_reference_gene <- log10_2 * (
            lfc_reference_dose[reference_gene_id] - lfc_test_dose[reference_gene_id]
        )

        common_genes <- intersect(names(lfc_reference_dose), test_results$gene)

        s_gene <- log10_2 * (
            lfc_reference_dose[common_genes] - lfc_test_dose[common_genes]
        )

        bias <- (s_gene - s_reference_gene) / sqrt(2)

        gene_lfcse <- test_results$lfcSE[match(common_genes, test_results$gene)]
        reference_gene_lfcse <- lfcse_reference_dose[common_genes]
        reference_gene_lfcse_test_dose <- unname(lfcse_test_dose[reference_gene_id])
        reference_gene_lfcse_reference_dose <- unname(lfcse_reference_dose[reference_gene_id])

        bias_se <- (log10_2 / sqrt(2)) * sqrt(
            gene_lfcse^2 + reference_gene_lfcse^2 +
                reference_gene_lfcse_test_dose^2 + reference_gene_lfcse_reference_dose^2
        )

        z_score <- bias / bias_se

        p_value <- 2 * stats::pnorm(-abs(z_score))

        data.frame(
            gene = common_genes,
            compound = compound,
            test_dose_nM = test_dose_nM,
            reference_dose_nM = reference_dose_row$dose_nM,
            baseMean = test_results$baseMean[match(common_genes, test_results$gene)],
            log2FoldChange = test_results$log2FoldChange[match(common_genes, test_results$gene)],
            lfcSE = gene_lfcse,
            padj = test_results$padj[match(common_genes, test_results$gene)],
            reference_log2FoldChange = lfc_reference_dose[common_genes],
            reference_lfcSE = reference_gene_lfcse,
            reference_padj = padj_reference_dose[common_genes],
            reference_gene_lfcSE_test_dose = reference_gene_lfcse_test_dose,
            reference_gene_lfcSE_reference_dose = reference_gene_lfcse_reference_dose,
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
        bias_table$p_value, bias_table$test_dose_nM,
        FUN = function(p) stats::p.adjust(p, method = "BH")
    )

    bias_dir <- file.path(config$output_directory, "bias")
    dir.create(bias_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        bias_table,
        file.path(
            bias_dir,
            sprintf("ligand_bias_dose_response_%s_gene_%s.csv", compound, reference_gene_symbol)
        ),
        row.names = FALSE
    )

    message("Per-gene within-compound dose-response ligand bias complete.")

    list(
        bias_table = bias_table,
        reference_gene_id = reference_gene_id,
        compound = compound,
        reference_dose_row = reference_dose_row,
        test_dose_rows = test_dose_rows
    )

}
