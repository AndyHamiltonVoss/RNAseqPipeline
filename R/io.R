################################################################################
# RNAseqPipeline
#
# File: io.R
#
# Description:
#   Functions for reading and validating count matrices.
#
################################################################################

#===============================================================================
# Read Count Matrix
#===============================================================================

read_counts <- function(counts_file) {

    assert_file_exists(counts_file)

    message("Reading count matrix...")

    if (length(counts_file) > 1) {

        tables <- lapply(
            counts_file,
            data.table::fread,
            data.table = FALSE
        )

        gene_ids <- tables[[1]][[1]]

        matches_gene_ids <- vapply(
            tables,
            function(x) identical(x[[1]], gene_ids),
            logical(1)
        )

        if (!all(matches_gene_ids)) {
            stop(
                "Gene ID column differs across count files; cannot merge:\n",
                paste(counts_file[!matches_gene_ids], collapse = "\n")
            )
        }

        sample_tables <- lapply(tables, function(x) x[, -1, drop = FALSE])

        counts <- do.call(cbind, sample_tables)

        rownames(counts) <- gene_ids

        library_map <- rep(
            sub("\\..*$", "", basename(counts_file)),
            times = vapply(sample_tables, ncol, integer(1))
        )

        names(library_map) <- colnames(counts)

        attr(counts, "library_map") <- library_map

    } else {

        counts <- data.table::fread(
            counts_file,
            data.table = FALSE
        )

        if (ncol(counts) < 2) {
            stop("Count matrix must contain at least one sample column.")
        }

        rownames(counts) <- counts[[1]]

        counts <- counts[, -1, drop = FALSE]

    }

    return(counts)

}

#===============================================================================
# Validate Count Matrix
#===============================================================================

validate_counts <- function(counts) {

    message("Validating count matrix...")

    if (any(is.na(counts))) {

        stop("Count matrix contains missing values.")

    }

    if (any(duplicated(rownames(counts)))) {

        duplicated_genes <- unique(
            rownames(counts)[duplicated(rownames(counts))]
        )

        stop(
            paste(
                "Duplicated gene IDs detected:\n",
                paste(head(duplicated_genes, 20),
                      collapse = "\n")
            )
        )

    }

    if (any(duplicated(colnames(counts)))) {

        stop("Duplicated sample names detected.")

    }

    if (any(counts < 0)) {

        stop("Negative counts detected.")

    }

    if (!all(vapply(counts, is.numeric, logical(1)))) {

        stop("Count matrix contains non-numeric values.")

    }

    invisible(TRUE)

}

#===============================================================================
# Filter Low Count Genes
#===============================================================================

filter_low_counts <- function(
    counts,
    minimum_counts = 10,
    minimum_samples = 2
) {

    keep <- rowSums(counts >= minimum_counts) >= minimum_samples

    filtered <- counts[keep, ]

    message(
        sprintf(
            "Filtered %d low-count genes.",
            sum(!keep)
        )
    )

    return(filtered)

}

#===============================================================================
# Filter Low Count Genes via edgeR::filterByExpr() (Design-Aware)
#===============================================================================
#
# Unlike filter_low_counts()'s flat "raw count >= X in >= Y samples"
# rule, filterByExpr() adapts its threshold to library size (CPM-based,
# not raw counts) and to the design: a gene only needs to clear the bar
# in ONE group's worth of samples (by default, the smallest group in
# `design`/`group`), not uniformly across the whole dataset. This keeps
# genes that are near-silent in one group but consistently well-
# expressed in another (exactly the kind of gene -- near-zero baseMean
# overall, but a clean, reproducible per-group signal -- that still
# passed a flat baseMean-based filter but then showed only weak apeglm
# shrinkage, since it's genuinely low-confidence as an OVERALL
# expression level despite being a confident per-group one); the point
# of switching to this filter is to drop genes that fail that bar in
# EVERY group, which a global baseMean threshold doesn't target.
#===============================================================================

filter_low_counts_edger <- function(counts, design_matrix) {

    if (!requireNamespace("edgeR", quietly = TRUE)) {
        stop("Package 'edgeR' is required.")
    }

    keep <- edgeR::filterByExpr(as.matrix(counts), design = design_matrix)

    filtered <- counts[keep, , drop = FALSE]

    message(
        sprintf(
            "Filtered %d low-count genes (edgeR::filterByExpr, design-aware).",
            sum(!keep)
        )
    )

    return(filtered)

}

#===============================================================================
# Get Sample Names
#===============================================================================

get_sample_names <- function(counts) {

    return(colnames(counts))

}
