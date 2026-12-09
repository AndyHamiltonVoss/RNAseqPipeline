################################################################################
# RNAseqPipeline
#
# File: ligand_bias.R
#
# Description:
#   Per-gene ligand bias relative to a reference ligand (default: Rosi)
#   and a stable reference gene (default: RPLP0), at each compound's own
#   highest tested dose. For a test gene g and reference gene r, with
#   log2FoldChange values taken from each compound's own top-dose DESeq2
#   contrast (vs. the shared control):
#
#     s(g) = log10(2^log2FC_ref_ligand(g) / 2^log2FC_test_ligand(g))
#          = log10(2) * (log2FC_ref_ligand(g) - log2FC_test_ligand(g))
#
#     bias(g) = (s(g) - s(r)) / sqrt(2)
#
#   s(r) (computed on the reference gene) corrects out any systematic
#   offset between the reference-ligand and test-ligand conditions --
#   the same role a housekeeping gene plays in the classic qPCR
#   delta-delta-Ct method -- and the sqrt(2) rescales the combined
#   difference back to single-measurement variance. The reference
#   ligand itself is excluded from the output (bias is trivially 0
#   there, since test ligand == reference ligand).
#
#   Output is long-format (one row per gene x test-ligand pair) so the
#   bias value stays next to the DESeq2 stats it was built from:
#   baseMean/log2FoldChange/padj for the test ligand itself, plus the
#   reference ligand's own log2FoldChange/padj for the same gene (its
#   baseMean is identical across every contrast from one dds fit, so
#   it's reported once in the return list instead of repeated per row).
#
#   Entry point: run_ligand_bias(config, reference_gene_symbol = "RPLP0",
#   reference_ligand = "Rosi").
#
################################################################################

run_ligand_bias <- function(
    config,
    reference_gene_symbol = "RPLP0",
    reference_ligand = "Rosi"
) {

    message(sprintf(
        "Computing per-gene ligand bias (reference ligand = %s, reference gene = %s)...",
        reference_ligand, reference_gene_symbol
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

    top_dose_table <- do.call(
        rbind,
        lapply(split(dose_groups, dose_groups$compound), function(d) {
            d[which.max(d$dose_nM), ]
        })
    )

    if (!(reference_ligand %in% top_dose_table$compound)) {
        stop("Reference ligand '", reference_ligand, "' not found among discovered top-dose contrasts.")
    }

    read_results <- function(compound) {
        group <- top_dose_table$group[top_dose_table$compound == compound]
        read.csv(
            file.path(table_dir, paste0("DESeq2_group_", group, "_vs_", config$reference_group, "_shrunk.csv"))
        )
    }

    reference_results <- read_results(reference_ligand)

    lfc_reference_ligand <- stats::setNames(reference_results$log2FoldChange, reference_results$gene)
    padj_reference_ligand <- stats::setNames(reference_results$padj, reference_results$gene)
    lfcse_reference_ligand <- stats::setNames(reference_results$lfcSE, reference_results$gene)

    if (!(reference_gene_id %in% names(lfc_reference_ligand))) {
        stop(
            "Reference gene '", reference_gene_symbol, "' (", reference_gene_id,
            ") not found in the reference ligand's DESeq2 results."
        )
    }

    test_ligands <- setdiff(top_dose_table$compound, reference_ligand)

    log10_2 <- log10(2)

    s_reference_gene_lookup <- stats::setNames(numeric(length(test_ligands)), test_ligands)

    bias_rows <- lapply(test_ligands, function(compound) {

        test_results <- read_results(compound)

        lfc_test_ligand <- stats::setNames(test_results$log2FoldChange, test_results$gene)
        lfcse_test_ligand <- stats::setNames(test_results$lfcSE, test_results$gene)

        s_reference_gene <- log10_2 * (
            lfc_reference_ligand[reference_gene_id] - lfc_test_ligand[reference_gene_id]
        )

        s_reference_gene_lookup[compound] <<- s_reference_gene

        common_genes <- intersect(names(lfc_reference_ligand), test_results$gene)

        s_gene <- log10_2 * (
            lfc_reference_ligand[common_genes] - lfc_test_ligand[common_genes]
        )

        bias <- (s_gene - s_reference_gene) / sqrt(2)

        gene_lfcse <- test_results$lfcSE[match(common_genes, test_results$gene)]
        reference_gene_lfcse <- lfcse_reference_ligand[common_genes]
        reference_gene_lfcse_test_ligand <- unname(lfcse_test_ligand[reference_gene_id])
        reference_gene_lfcse_reference_ligand <- unname(lfcse_reference_ligand[reference_gene_id])

        # Error propagation, assuming the four underlying log2FoldChange
        # estimates (test ligand/gene, reference ligand/gene, test
        # ligand/reference-gene, reference ligand/reference-gene) are
        # independent: st and sr are each log10(2) times a difference of
        # two log2FC estimates, and bias is (st - sr)/sqrt(2), so
        # variances add straight through.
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

    bias_dir <- file.path(config$output_directory, "bias")
    dir.create(bias_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        bias_table,
        file.path(
            bias_dir,
            sprintf("ligand_bias_ref_%s_gene_%s.csv", reference_ligand, reference_gene_symbol)
        ),
        row.names = FALSE
    )

    message("Per-gene ligand bias complete.")

    list(
        bias_table = bias_table,
        reference_gene_id = reference_gene_id,
        reference_ligand = reference_ligand,
        s_reference_gene = s_reference_gene_lookup,
        top_dose_table = top_dose_table
    )

}
