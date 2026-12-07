################################################################################
# RNAseqPipeline
#
# File: DGE_pipeline.R
#
# Description:
#   Main driver script for the RNAseqPipeline.
################################################################################

rm(list = ls())
graphics.off()

#===============================================================================
# Source configuration and functions
#===============================================================================

config_path <- commandArgs(trailingOnly = TRUE)[1]

if (is.na(config_path)) {
    config_path <- "config.R"
}

source(config_path)

source("R/helpers.R")
source("R/io.R")
source("R/metadata.R")
source("R/qc.R")
source("R/saturation.R")
source("R/ercc_qc.R")
source("R/umap.R")
source("R/deseq2.R")
source("R/library_effect_diagnostic.R")
source("R/control_plate_correlation.R")
source("R/edger.R")
source("R/limma.R")
source("R/dose_response.R")
source("R/ercc_dose_heatmap.R")
source("R/de_gene_heatmap.R")
source("R/compound_similarity.R")
source("R/compound_jaccard_size_disparity.R")
source("R/compound_unique_from_min.R")
source("R/venn_diagrams.R")
source("R/compound_venn.R")
source("R/ligand_group_venn.R")
source("R/t007_curated_comparison.R")
source("R/dose_concordance.R")
source("R/enrichment.R")
source("R/enrichment_compound_correlation.R")
source("R/gsea.R")
source("R/gsea_compound_correlation.R")
source("R/gsea_pathway_dose_response.R")
source("R/pathway_specificity_comparison.R")
source("R/gsva.R")
source("R/geneset_direction_mix.R")
source("R/maya.R")
source("R/gsva_compound_correlation.R")
source("R/pathway_downregulation_skew.R")
source("R/gene_expression_skew.R")
source("R/gene_rank_overlap.R")
source("R/compound_jaccard_rank_summary.R")
source("R/gene_vs_pathway_correlation_comparison.R")
source("R/pathway_consensus_correlation.R")
source("R/logging.R")

#===============================================================================
# Validate configuration
#===============================================================================

validate_config(config)

#===============================================================================
# Check packages
#===============================================================================

check_required_packages(c(
    "data.table",
    "DESeq2"
))

#===============================================================================
# Set up project
#===============================================================================

start_time <- Sys.time()

set.seed(config$random_seed)

create_output_directories(config$output_directory)

logfile <- create_logger(config$output_directory)

#===============================================================================
# Read and validate counts
#===============================================================================

counts <- read_counts(config$counts_file)

validate_counts(counts)

#===============================================================================
# Create and validate metadata
#===============================================================================
#
# Metadata depends only on sample (column) names, which gene filtering never
# changes, so it is created from the raw counts before filtering.
#===============================================================================

if (!is.null(config$metadata_file)) {

    metadata <- load_metadata(
        metadata_file = config$metadata_file,
        counts = counts
    )

} else {

    metadata <- create_metadata(
        counts = counts,
        replicate_pattern = config$replicate_pattern
    )

}

validate_metadata(
    metadata = metadata,
    minimum_replicates = config$minimum_samples
)

save_metadata(
    metadata = metadata,
    output_directory = config$output_directory
)

#===============================================================================
# Run Gene Detection Saturation Curve
#===============================================================================
#
# Loads its own non-deduplicated read counts and QC-depth data (config$
# saturation_reads_file / saturation_qc_file) independently of the main
# counts object -- UMI-deduplicated counts discard the duplicate structure
# needed to ask "how many genes would be detected at a given raw read depth".
#===============================================================================

if (isTRUE(config$run_saturation_curve)) {

    saturation_results <- run_saturation_curve(
        metadata = metadata,
        config = config
    )

}

#===============================================================================
# Run ERCC Spike-In %CV by Plate
#===============================================================================
#
# Runs on raw, unfiltered counts so no legitimate low-abundance ERCC probe is
# dropped by the gene-level count filter before being summed.
#===============================================================================

if (isTRUE(config$run_ercc_cv)) {

    ercc_results <- run_ercc_cv(
        counts = counts,
        metadata = metadata,
        config = config
    )

}

#===============================================================================
# Run nUMI/nERCC Ratio Heatmap by Drug x Dose
#===============================================================================

if (isTRUE(config$run_ercc_dose_heatmap)) {

    ercc_dose_heatmap_results <- run_ercc_umi_ratio_heatmap(
        counts = counts,
        metadata = metadata,
        config = config
    )

}

#===============================================================================
# Filter low-count genes
#===============================================================================
#
# gene_filter_method opts into an alternative to the default flat-
# threshold filter_low_counts(): "filterByExpr" for edgeR::filterByExpr()
# (design-aware, see R/io.R), "cpm" for filter_low_counts_cpm()
# (>= gene_filter_min_cpm CPM in >= gene_filter_min_fraction of ALL
# samples, ignoring design -- see R/io.R), or "mean_count" for
# filter_low_counts_mean() (mean raw read count >= gene_filter_min_mean_count
# across ALL samples -- see R/io.R). Left unset, every existing config
# keeps its current behavior unchanged.
#===============================================================================

if (identical(config$gene_filter_method, "filterByExpr")) {

    design_formula <- adjust_design_formula_for_library(config$design_formula, metadata)

    design_matrix <- stats::model.matrix(stats::as.formula(design_formula), data = metadata)

    counts <- filter_low_counts_edger(
        counts = counts,
        design_matrix = design_matrix
    )

} else if (identical(config$gene_filter_method, "cpm")) {

    counts <- filter_low_counts_cpm(
        counts = counts,
        min_cpm = if (!is.null(config$gene_filter_min_cpm)) config$gene_filter_min_cpm else 1,
        min_fraction = if (!is.null(config$gene_filter_min_fraction)) config$gene_filter_min_fraction else 0.5
    )

} else if (identical(config$gene_filter_method, "mean_count")) {

    counts <- filter_low_counts_mean(
        counts = counts,
        min_mean_count = if (!is.null(config$gene_filter_min_mean_count)) config$gene_filter_min_mean_count else 10
    )

} else {

    counts <- filter_low_counts(
        counts = counts,
        minimum_counts = config$minimum_counts,
        minimum_samples = config$minimum_samples
    )

}

#===============================================================================
# Run QC / PCA
#===============================================================================

if (isTRUE(config$run_qc)) {

    qc_results <- run_qc(
        counts = counts,
        metadata = metadata,
        config = config
    )

}

#===============================================================================
# Run UMAP
#===============================================================================

if (isTRUE(config$run_umap)) {

    umap_results <- run_umap(
        counts = counts,
        metadata = metadata,
        config = config
    )

}

#===============================================================================
# Run UMAP on limma Batch-Corrected Expression
#===============================================================================

if (isTRUE(config$run_umap_batch_corrected)) {

    umap_batch_corrected_results <- run_umap_batch_corrected(
        counts = counts,
        metadata = metadata,
        config = config
    )

}

#===============================================================================
# Run UMAP on Each Compound's Top Tested Dose + Control
#===============================================================================

if (isTRUE(config$run_umap_top_dose)) {

    umap_top_dose_results <- run_umap_top_dose(
        counts = counts,
        metadata = metadata,
        config = config
    )

    umap_top_dose_by_library_results <- run_umap_top_dose_by_library(
        counts = counts,
        metadata = metadata,
        config = config
    )

}

#===============================================================================
# Run DESeq2
#===============================================================================

if (isTRUE(config$run_deseq2)) {

    deseq2_results <- run_deseq2(
        counts = counts,
        metadata = metadata,
        config = config
    )

}

#===============================================================================
# Run Inter-Plate Control-Well Correlation
#===============================================================================

if (isTRUE(config$run_deseq2) && isTRUE(config$run_control_plate_correlation)) {

    control_plate_correlation_results <- run_control_plate_correlation(
        normalized_counts = deseq2_results$normalized_counts,
        metadata = metadata,
        config = config
    )

}

#===============================================================================
# Run Library/Plate-Effect Diagnostic
#===============================================================================
#
# See R/library_effect_diagnostic.R header: quantifies how much of each
# compound's apparent vs-Control signal overlaps with a "pure plate
# effect" estimated from Control-only, library-vs-library DESeq2
# contrasts (Control is the only group spread across all 10 libraries).
# Needs run_deseq2()'s per-compound CSVs already written to disk.
#===============================================================================

if (isTRUE(config$run_deseq2) && isTRUE(config$run_library_effect_diagnostic)) {

    library_effect_results <- run_library_effect_diagnostic(
        counts = counts,
        metadata = metadata,
        config = config
    )

    control_library_pca_results <- run_control_library_pca(
        counts = counts,
        metadata = metadata,
        config = config
    )

}

#===============================================================================
# Run DE Gene Count Heatmap by Drug x Dose
#===============================================================================

if (isTRUE(config$run_deseq2) && isTRUE(config$run_de_gene_heatmap)) {

    de_gene_heatmap_results <- run_de_gene_heatmap(
        config = config
    )

}

#===============================================================================
# Run Compound-vs-Compound Gene Similarity
#===============================================================================

if (isTRUE(config$run_deseq2) && isTRUE(config$run_compound_similarity)) {

    compound_similarity_results <- run_compound_similarity(
        config = config
    )

}

#===============================================================================
# Run Compound Jaccard vs. Gene-Set-Size Disparity Diagnostic
#===============================================================================
#
# See R/compound_jaccard_size_disparity.R header: tests whether low
# pairwise Jaccard overlap is explainable by gene-set-size disparity
# between the two compounds, rather than genuinely different biology.
# Reads compound_similarity's and de_gene_heatmap's already-saved CSVs
# from disk, so both of those must have already run.
#===============================================================================

if (
    isTRUE(config$run_deseq2) && isTRUE(config$run_de_gene_heatmap) &&
    isTRUE(config$run_compound_similarity) &&
    isTRUE(config$run_compound_jaccard_size_disparity)
) {

    compound_jaccard_size_disparity_results <- run_compound_jaccard_size_disparity(
        config = config
    )

}

#===============================================================================
# Run Compound Unique-Genes-Relative-to-Smaller-Set Diagnostic
#===============================================================================
#
# See R/compound_unique_from_min.R header: for every compound pair, how
# many genes in the SMALLER significant gene set are not shared with the
# larger one -- a low value means the smaller set is nearly a subset of
# the larger one (size-artifact signature); a high value means even the
# smaller set is mostly distinct, regardless of size.
#===============================================================================

if (isTRUE(config$run_deseq2) && isTRUE(config$run_compound_unique_from_min)) {

    compound_unique_from_min_results <- run_compound_unique_from_min(
        config = config
    )

}

#===============================================================================
# Run Gene Expression Skew Diagnostic
#===============================================================================

if (isTRUE(config$run_deseq2) && isTRUE(config$run_gene_expression_skew)) {

    gene_expression_skew_results <- run_gene_expression_skew(
        config = config
    )

}

#===============================================================================
# Run Gene Rank Overlap Diagnostic
#===============================================================================
#
# See R/gene_rank_overlap.R header: cross-compound Jaccard overlap of
# top-N ranked up/down genes, swept across N (threshold-agnostic,
# extends compound_similarity.R's significance-based "up-Jaccard >>
# down-Jaccard" finding).
#===============================================================================

if (isTRUE(config$run_deseq2) && isTRUE(config$run_gene_rank_overlap)) {

    gene_rank_overlap_results <- run_gene_rank_overlap(
        config = config
    )

}

#===============================================================================
# Run Compound Jaccard Rank Summary
#===============================================================================
#
# See R/compound_jaccard_rank_summary.R header: summarizes
# gene_rank_overlap's already-saved N-fixed Jaccard matrix into a
# per-compound mean-Jaccard-to-others ranking. Reads gene_rank_overlap's
# already-saved CSVs from disk, so that must have already run.
#===============================================================================

if (
    isTRUE(config$run_deseq2) && isTRUE(config$run_gene_rank_overlap) &&
    isTRUE(config$run_compound_jaccard_rank_summary)
) {

    compound_jaccard_rank_summary_results <- run_compound_jaccard_rank_summary(
        config = config
    )

}

#===============================================================================
# Run Ligand-Group Venn Diagrams
#===============================================================================

if (isTRUE(config$run_deseq2) && isTRUE(config$run_ligand_group_venn)) {

    ligand_group_venn_results <- run_ligand_group_venn(
        config = config
    )

}

#===============================================================================
# Run T007-Curated Upregulated Gene Comparison
#===============================================================================

if (isTRUE(config$run_deseq2) && isTRUE(config$run_t007_curated_comparison)) {

    t007_curated_results <- run_t007_curated_comparison(
        config = config
    )

}

#===============================================================================
# Run GSVA (KEGG gene sets)
#===============================================================================

if (isTRUE(config$run_gsva)) {

    gsva_results <- run_gsva(
        config = config,
        metadata = metadata
    )

}

#===============================================================================
# Run Compound-vs-Compound GSVA Pathway Correlation
#===============================================================================

if (isTRUE(config$run_gsva) && isTRUE(config$run_gsva_compound_correlation)) {

    gsva_compound_correlation_results <- run_gsva_compound_correlation(
        config = config
    )

}

#===============================================================================
# Run Pathway Down-Regulation Skew Diagnostic
#===============================================================================

if (isTRUE(config$run_gsva) && isTRUE(config$run_pathway_downregulation_skew)) {

    pathway_downregulation_skew_results <- run_pathway_downregulation_skew(
        config = config
    )

}

#===============================================================================
# Run Gene Set Direction Mix Diagnostic (KEGG)
#===============================================================================
#
# See R/geneset_direction_mix.R header: for each compound, checks how
# many KEGG pathways contain BOTH significant up- and down-regulated
# member genes at once ("Mixed"), and what that internal split looks
# like -- a further, independent reason to treat pathway-level
# directionality calls cautiously when a pathway turns out to be mostly
# internally split rather than coherently one-directional.
#===============================================================================

if (isTRUE(config$run_deseq2) && isTRUE(config$run_geneset_direction_mix)) {

    geneset_direction_mix_results <- run_geneset_direction_mix(
        config = config
    )

}

#===============================================================================
# Run Gene-Level vs. Pathway-Level Compound Similarity Comparison
#===============================================================================

if (
    isTRUE(config$run_deseq2) && isTRUE(config$run_compound_similarity) &&
    isTRUE(config$run_gsva) && isTRUE(config$run_gsva_compound_correlation) &&
    isTRUE(config$run_gene_vs_pathway_comparison)
) {

    gene_vs_pathway_comparison_results <- run_gene_vs_pathway_comparison(
        config = config
    )

}

#===============================================================================
# Run MAYA (Multi-Modal Pathway Activity, KEGG Gene Sets)
#===============================================================================
#
# EXPERIMENTAL: MAYA was designed and validated for single-cell RNA-seq;
# applying it to bulk samples is a methodological stretch, not a validated
# use case. See R/maya.R header for details.
#===============================================================================

if (isTRUE(config$run_maya)) {

    maya_results <- run_maya(
        counts = counts,
        metadata = metadata,
        config = config
    )

}

#===============================================================================
# Run GO / KEGG enrichment
#===============================================================================

if (isTRUE(config$run_go) || isTRUE(config$run_kegg)) {

    enrichment_results <- run_enrichment(
        config = config,
        metadata = metadata
    )

}

#===============================================================================
# Run Compound-vs-Compound GO / KEGG Enrichment Correlation
#===============================================================================

if (
    (isTRUE(config$run_go) || isTRUE(config$run_kegg)) &&
    isTRUE(config$run_enrichment_compound_correlation)
) {

    enrichment_compound_correlation_results <- run_enrichment_compound_correlation(
        config = config
    )

}

#===============================================================================
# Run GO / KEGG GSEA
#===============================================================================

if (isTRUE(config$run_gsea)) {

    gsea_results <- run_gsea(
        config = config,
        metadata = metadata,
        rank_by = "stat"
    )

}

#===============================================================================
# Run GO / KEGG GSEA, Ranked by Shrunken log2FoldChange
#===============================================================================
#
# See R/gsea.R header: reads "_shrunk.csv" DESeq2 tables (output in a
# separate GSEA_LFC/ directory, not mixed with the stat-ranked GSEA/
# results), which a fresh run only regenerates when config$lfc_shrinkage
# = TRUE.
#===============================================================================

if (isTRUE(config$run_gsea_lfc)) {

    gsea_lfc_results <- run_gsea(
        config = config,
        metadata = metadata,
        rank_by = "log2FoldChange"
    )

}

#===============================================================================
# Run Compound-vs-Compound GSEA Pathway Correlation
#===============================================================================

if (isTRUE(config$run_gsea) && isTRUE(config$run_gsea_compound_correlation)) {

    gsea_compound_correlation_results <- run_gsea_compound_correlation(
        config = config,
        gsea_dir = "GSEA"
    )

}

#===============================================================================
# Run Compound-vs-Compound GSEA Pathway Correlation, Ranked by Shrunken
# log2FoldChange
#===============================================================================

if (isTRUE(config$run_gsea_lfc) && isTRUE(config$run_gsea_lfc_compound_correlation)) {

    gsea_lfc_compound_correlation_results <- run_gsea_compound_correlation(
        config = config,
        gsea_dir = "GSEA_LFC"
    )

}

#===============================================================================
# Run GSEA Pathway Dose-Response (Bidirectional Pathways)
#===============================================================================
#
# For pathways where different compounds NES in opposite directions, plots
# NES vs. dose per compound to check whether the direction is
# dose-dependent. Reads GSEA_LFC (significant-only, so low doses can show
# gaps where a pathway wasn't yet significant) -- re-point gsea_dir at
# "GSEA_LFC_Dense" once a full all-dose dense GSEA run exists, with no
# code change needed (see R/gsea_pathway_dose_response.R header).
#===============================================================================

if (isTRUE(config$run_gsea_lfc) && isTRUE(config$run_gsea_pathway_dose_response)) {

    gsea_pathway_dose_response_results <- run_gsea_pathway_dose_response_all(
        config = config,
        gsea_dir = "GSEA_LFC"
    )

}

#===============================================================================
# Run Compound-vs-Compound GSEA Pathway Correlation, Dense (All Tested
# Pathways, Not Just Significant) -- Statistically Sound NES Correlation
#===============================================================================
#
# See R/gsea.R header: config$run_gsea_dense makes run_gsea() also write a
# dense per-group table (every tested pathway, not just p.adjust < alpha)
# to a sibling GSEA_Dense/ or GSEA_LFC_Dense/ directory. Pointed there
# instead of GSEA/GSEA_LFC, the NES Pearson correlation below is computed
# over every compound's full pathway profile (apples-to-apples, like
# R/gsva_compound_correlation.R), not just each pair's shared significant
# terms -- see R/gsea_compound_correlation.R header for the distortion
# this avoids.
#===============================================================================

if (
    isTRUE(config$run_gsea) && isTRUE(config$run_gsea_dense) &&
    isTRUE(config$run_gsea_dense_compound_correlation)
) {

    gsea_dense_compound_correlation_results <- run_gsea_compound_correlation(
        config = config,
        gsea_dir = "GSEA_Dense"
    )

}

if (
    isTRUE(config$run_gsea_lfc) && isTRUE(config$run_gsea_dense) &&
    isTRUE(config$run_gsea_lfc_dense_compound_correlation)
) {

    gsea_lfc_dense_compound_correlation_results <- run_gsea_compound_correlation(
        config = config,
        gsea_dir = "GSEA_LFC_Dense"
    )

}

#===============================================================================
# Run Cross-Method (GSVA + GSEA + ORA) Pathway-Level Compound-Similarity
# Consensus
#===============================================================================
#
# Reads already-written Jaccard CSVs from the GSVA / GSEA / enrichment
# compound-correlation modules above; GSVA's KEGG-only files are picked up
# automatically if present but are not required -- R/pathway_consensus_correlation.R
# degrades gracefully via file.exists() checks when a method's file is
# missing (always true for GSVA + GO, which has no GSVA gene sets).
#===============================================================================

if (
    isTRUE(config$run_gsea) && isTRUE(config$run_gsea_compound_correlation) &&
    (isTRUE(config$run_go) || isTRUE(config$run_kegg)) &&
    isTRUE(config$run_enrichment_compound_correlation) &&
    isTRUE(config$run_pathway_consensus_correlation)
) {

    pathway_consensus_correlation_results <- run_pathway_consensus_correlation(
        config = config
    )

}

#===============================================================================
# Run Pathway Specificity Comparison (Up vs. Down)
#===============================================================================

if (
    isTRUE(config$run_go) && isTRUE(config$run_kegg) &&
    isTRUE(config$run_pathway_specificity_comparison)
) {

    pathway_specificity_results <- run_pathway_specificity_comparison(
        config = config
    )

}

#===============================================================================
# Run edgeR
#===============================================================================

if (isTRUE(config$run_edger)) {

    edger_results <- run_edger(
        counts = counts,
        metadata = metadata,
        config = config
    )

}

#===============================================================================
# Run limma-voom
#===============================================================================

if (isTRUE(config$run_limma)) {

    limma_results <- run_limma(
        counts = counts,
        metadata = metadata,
        config = config
    )

}

#===============================================================================
# Run dose-response comparison
#===============================================================================

if (isTRUE(config$compare_methods)) {

    dose_response_results <- run_dose_response(
        config = config,
        metadata = metadata
    )

}

#===============================================================================
# Run Venn diagram comparison
#===============================================================================

if (isTRUE(config$compare_methods)) {

    venn_results <- run_venn_diagrams(
        config = config,
        metadata = metadata
    )

}

#===============================================================================
# Save session information
#===============================================================================

write_session_info(config$output_directory)

finish_logger(
    logfile = logfile,
    start_time = start_time,
    verbose = config$verbose
)
