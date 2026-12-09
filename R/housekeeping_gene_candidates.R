################################################################################
# RNAseqPipeline
#
# File: housekeeping_gene_candidates.R
#
# Description:
#   Mean and standard deviation of DESeq2-normalized counts, across every
#   sample in the dataset, for a literature-suggested set of candidate
#   reference/housekeeping genes (default: PPIA, RPLP0, TBP, IPO8).
#   Symbols are mapped to ENSEMBL via org.Hs.eg.db (clusterProfiler::bitr),
#   then looked up directly in DESeq2_normalized_counts.csv -- no
#   contrast- or dose-specific filtering, since a reference gene's
#   stability has to hold across the whole experiment, not one
#   comparison. Coefficient of variation (sd / mean) is reported
#   alongside, since a low CV at a usable expression level is the
#   practical bar for a qPCR/normalization reference.
#
#   Entry point: run_housekeeping_gene_candidates(config,
#   symbols = c("PPIA", "RPLP0", "TBP", "IPO8")).
#
################################################################################

run_housekeeping_gene_candidates <- function(
    config,
    symbols = c("PPIA", "RPLP0", "TBP", "IPO8")
) {

    message("Checking candidate housekeeping genes against normalized counts...")

    if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
        stop("Package 'clusterProfiler' is required.")
    }

    org_pkg <- get_organism_db(config$organism)
    org_db <- get(org_pkg, envir = asNamespace(org_pkg))

    mapping <- suppressMessages(
        clusterProfiler::bitr(symbols, fromType = "SYMBOL", toType = "ENSEMBL", OrgDb = org_db)
    )

    unmapped <- setdiff(symbols, mapping$SYMBOL)

    if (length(unmapped) > 0) {
        warning("Could not map symbol(s) to ENSEMBL: ", paste(unmapped, collapse = ", "))
    }

    counts <- read.csv(
        file.path(config$output_directory, "DESeq2", "Tables", "DESeq2_normalized_counts.csv"),
        row.names = 1, check.names = FALSE
    )

    mapping$in_dataset <- mapping$ENSEMBL %in% rownames(counts)

    summary_table <- data.frame(
        symbol = mapping$SYMBOL,
        ensembl_id = mapping$ENSEMBL,
        in_dataset = mapping$in_dataset,
        mean_count = vapply(mapping$ENSEMBL, function(g) {
            if (g %in% rownames(counts)) mean(as.numeric(counts[g, ])) else NA_real_
        }, numeric(1)),
        sd_count = vapply(mapping$ENSEMBL, function(g) {
            if (g %in% rownames(counts)) stats::sd(as.numeric(counts[g, ])) else NA_real_
        }, numeric(1)),
        n_samples = ncol(counts),
        stringsAsFactors = FALSE
    )

    summary_table$cv <- summary_table$sd_count / summary_table$mean_count

    summary_table <- summary_table[order(summary_table$cv), ]

    table_dir <- file.path(config$output_directory, "QC", "Housekeeping_genes", "Tables")
    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        summary_table,
        file.path(table_dir, "housekeeping_gene_candidates.csv"),
        row.names = FALSE
    )

    message("Candidate housekeeping gene check complete.")

    summary_table

}
