################################################################################
# RNAseqPipeline
#
# File: compare_exp_filterexpr.R
#
# Description:
#   A compare_exp-local edgeR::filterByExpr() gene filter, used by
#   get_compare_exp_sources() (R/compare_exp_rosi_ora.R, ORA) and
#   get_compare_exp_gsea_sources() (R/compare_exp_gsea.R, GSEA) to
#   restrict each AMP0786/AMP0961 source's gene universe before
#   selecting/ranking genes for that contrast.
#
#   Deliberately does NOT touch the main pipeline's own DESeq2 output
#   (results/AMP0786/DESeq2/, results/AMP0961/DESeq2/) or rerun DESeq2 --
#   those "_raw.csv"/"_shrunk.csv" files, and every other analysis this
#   project has built on top of them, stay exactly as they are. This
#   filter only narrows which of THOSE already-computed genes compare_exp
#   itself goes on to use, applied per (source, dose) contrast rather
#   than once across the whole dataset: filterByExpr's design-aware
#   logic needs a `design`/`group`, and the two groups actually being
#   compared for a given compare_exp contrast (that dose vs. its own
#   DMSO/Control) are the only ones that should decide whether a gene
#   belongs in ITS gene universe -- not whether the gene also clears the
#   bar in some other dose this compound happens to also have.
#
#   The external published-paper source has no raw counts available (see
#   R/compare_exp_gsea.R's header on apply_ashr_shrinkage() needing the
#   same workaround for shrinkage) and is therefore left unfiltered --
#   filterByExpr needs integer-like raw counts, not the normalized count
#   table that's all the external sheet provides.
#
#   AMP0786's one raw-count file and AMP0961's ten are large enough that
#   re-reading them for every dose, across every compare_exp function
#   that calls get_compare_exp_sources()/get_compare_exp_gsea_sources()
#   (there are several, each rebuilding sources from scratch), would be
#   real, repeated I/O cost. get_amp0786_raw_counts_cached()/
#   get_amp0961_raw_counts_cached() memoize the raw counts + metadata in
#   a package-level environment, so each is only read once per R
#   session no matter how many times it's needed.
#
################################################################################

.compare_exp_filterexpr_cache <- new.env(parent = emptyenv())

#===============================================================================
# Memoized Raw Counts + Metadata Loaders
#===============================================================================

get_amp0786_raw_counts_cached <- function(
    counts_file = "/mnt/d/DRUGseq/preliminary/AMP0786_results/AMP0786/counts.umi/counts/SP_L270526AV1_01.umi.counts.sampleIDs.txt",
    metadata_file = "results/AMP0786/Metadata/sample_metadata.csv"
) {

    if (is.null(.compare_exp_filterexpr_cache$amp0786)) {

        counts <- read_counts(counts_file)
        metadata <- read.csv(metadata_file, stringsAsFactors = FALSE)

        .compare_exp_filterexpr_cache$amp0786 <- list(counts = counts, metadata = metadata)

    }

    .compare_exp_filterexpr_cache$amp0786

}

get_amp0961_raw_counts_cached <- function(
    counts_file = file.path(
        "/mnt/d/DRUGseq/experiment/AMP0961_results/AMP0961/counts.umi/counts",
        c(
            "SP_AV1_01_LIB00006625.umi.counts.sampleIDs.txt",
            "SP_AV2_01_LIB00006626.umi.counts.sampleIDs.txt",
            "SP_AV3_01_LIB00006627.umi.counts.sampleIDs.txt",
            "SP_AV4_01_LIB00006628.umi.counts.sampleIDs.txt",
            "SP_AV5_01_LIB00006629.umi.counts.sampleIDs.txt",
            "SP_AV6_01_LIB00006630.umi.counts.sampleIDs.txt",
            "SP_AV7_01_LIB00006631.umi.counts.sampleIDs.txt",
            "SP_AV8_01_LIB00006632.umi.counts.sampleIDs.txt",
            "SP_AV9_01_LIB00006633.umi.counts.sampleIDs.txt",
            "SP_AV10_01_LIB00006634.umi.counts.sampleIDs.txt"
        )
    ),
    metadata_file = "results/AMP0961/Metadata/sample_metadata.csv"
) {

    if (is.null(.compare_exp_filterexpr_cache$amp0961)) {

        counts <- read_counts(counts_file)
        metadata <- read.csv(metadata_file, stringsAsFactors = FALSE)

        .compare_exp_filterexpr_cache$amp0961 <- list(counts = counts, metadata = metadata)

    }

    .compare_exp_filterexpr_cache$amp0961

}

#===============================================================================
# filterByExpr-Passing Gene IDs for One (reference_group, dose_group)
# Contrast
#===============================================================================

get_filterexpr_passing_genes <- function(raw_data, reference_group, dose_group) {

    if (!requireNamespace("edgeR", quietly = TRUE)) {
        stop("Package 'edgeR' is required.")
    }

    keep_samples <- raw_data$metadata$group %in% c(reference_group, dose_group)

    sample_ids <- raw_data$metadata$sample[keep_samples]
    sub_counts <- raw_data$counts[, sample_ids, drop = FALSE]
    sub_group <- factor(raw_data$metadata$group[keep_samples], levels = c(reference_group, dose_group))

    design <- stats::model.matrix(~ sub_group)

    keep_genes <- edgeR::filterByExpr(as.matrix(sub_counts), design = design)

    rownames(sub_counts)[keep_genes]

}

#===============================================================================
# Restrict a compare_exp Source's results_table to the filterByExpr
# Gene Set for Its Own (reference_group, dose_group) Contrast
#===============================================================================

restrict_source_to_filterexpr <- function(results_table, gene_col, raw_data, reference_group, dose_group) {

    passing_genes <- get_filterexpr_passing_genes(raw_data, reference_group, dose_group)

    n_before <- nrow(results_table)

    filtered <- results_table[results_table[[gene_col]] %in% passing_genes, ]

    message(sprintf(
        "  filterByExpr (%s vs %s): kept %d / %d genes.",
        dose_group, reference_group, nrow(filtered), n_before
    ))

    filtered

}
