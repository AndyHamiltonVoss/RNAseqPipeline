################################################################################
# RNAseqPipeline
#
# File: config_AMP0961.R
#
# Description:
#   Configuration for the AMP0961 BRB-seq compound screen (600 samples, 10
#   libraries/plates, ~20 compounds + Control). Run via:
#
#       Rscript DGE_pipeline.R config_AMP0961.R
#
#   run_qc, run_saturation_curve, run_umap, and run_deseq2 (library-adjusted,
#   ~ library + group) are enabled. edgeR/limma/compare_methods/GO/KEGG/GSVA
#   assume the AMP0786-style two-compound dose-response design
#   (dose_response_compounds, core_gene_set_subsets, etc.) and have not been
#   adapted to AMP0961's much larger compound panel yet, so they stay
#   disabled here pending that work.
#
################################################################################

#===============================================================================
# PROJECT SETTINGS
#===============================================================================

config <- list(

    #---------------------------------------------------------------------------
    # General Information
    #---------------------------------------------------------------------------

    project_name = "AMP0961",

    experiment_description =
        "BRB-seq compound screen (~20 compounds + Control, 10 libraries x 60 samples)",

    organism = "human",      # Options: "human", "mouse"

    random_seed = 1234,

    threads = 8,


    #---------------------------------------------------------------------------
    # Input Files
    #---------------------------------------------------------------------------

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

    metadata_file = NULL,

    annotation_file = NULL,


    #---------------------------------------------------------------------------
    # Output
    #---------------------------------------------------------------------------

    output_directory = "results/AMP0961",

    overwrite_output = FALSE,

    save_workspace = TRUE,

    save_r_objects = TRUE,


    #---------------------------------------------------------------------------
    # Experimental Design
    #---------------------------------------------------------------------------

    reference_group = "Control",

    design_formula = "~ group",

    replicate_pattern = "_rep-?[0-9]+$",


    #---------------------------------------------------------------------------
    # Gene Filtering
    #---------------------------------------------------------------------------

    minimum_counts = 10,

    minimum_samples = 2,

    remove_low_count_genes = TRUE,


    #---------------------------------------------------------------------------
    # Differential Expression
    #---------------------------------------------------------------------------

    alpha = 0.05,

    log2fc_cutoff = 1,

    # apeglm shrinkage is disabled here: it has to account for the full
    # ~104-column design matrix (10 library + 95 group coefficients) per
    # gene per contrast, which projected to >23 hours across all 94
    # contrasts on this machine. Raw (unshrunken) Wald-test log2FC/p-values
    # are used instead -- significance calls are unaffected, only LFC
    # magnitude stability for low-count genes is lost.
    lfc_shrinkage = FALSE,

    shrinkage_method = "apeglm",


    #---------------------------------------------------------------------------
    # Pipeline Modules
    #---------------------------------------------------------------------------

    run_qc = TRUE,

    run_saturation_curve = TRUE,

    run_ercc_cv = TRUE,

    run_ercc_dose_heatmap = TRUE,

    run_de_gene_heatmap = TRUE,

    run_compound_similarity = TRUE,

    # See R/compound_jaccard_size_disparity.R header: tests whether low
    # pairwise Jaccard overlap is explainable by gene-set-size disparity
    # between the two compounds, rather than genuinely different
    # biology.
    run_compound_jaccard_size_disparity = TRUE,

    # See R/compound_unique_from_min.R header: for every compound pair,
    # how many genes in the smaller significant gene set are not shared
    # with the larger one -- complements the size-disparity diagnostic
    # above with a heatmap view.
    run_compound_unique_from_min = TRUE,

    run_gene_expression_skew = TRUE,

    # See R/gene_rank_overlap.R header: cross-compound Jaccard overlap of
    # top-N ranked up/down genes, swept across N.
    run_gene_rank_overlap = TRUE,

    # See R/compound_jaccard_rank_summary.R header: per-compound mean
    # Jaccard (vs. all other compounds) at the N-fixed, size-confound-
    # free overlap -- which specific compounds are most/least distinct.
    run_compound_jaccard_rank_summary = TRUE,

    run_ligand_group_venn = TRUE,

    run_t007_curated_comparison = TRUE,

    run_control_plate_correlation = TRUE,

    # See R/library_effect_diagnostic.R header: quantifies how much of
    # each compound's apparent vs-Control signal overlaps with a "pure
    # plate effect" estimated from Control-only library-vs-library
    # contrasts.
    run_library_effect_diagnostic = TRUE,

    run_umap = TRUE,

    run_umap_top_dose = TRUE,

    run_deseq2 = TRUE,

    run_limma = FALSE,

    run_edger = FALSE,

    compare_methods = FALSE,

    run_go = TRUE,

    run_kegg = TRUE,

    run_enrichment_compound_correlation = TRUE,

    run_gsea = TRUE,

    # See R/gsea.R header: this reads "_shrunk.csv" DESeq2 tables, which
    # exist here as leftovers from an earlier offline apeglm batch (this
    # config has lfc_shrinkage = FALSE, so a fresh run does not regenerate
    # them -- rerunning from scratch would need that batch repeated first).
    run_gsea_lfc = TRUE,

    run_gsea_compound_correlation = TRUE,

    run_gsea_lfc_compound_correlation = TRUE,

    # See R/gsea_pathway_dose_response.R header: plots NES vs. dose per
    # compound for the pathways with the strongest cross-compound sign
    # split at top dose, to check whether the split is dose-dependent.
    run_gsea_pathway_dose_response = TRUE,

    # See R/gsea.R header: writes every tested GO/KEGG pathway (not just
    # significant ones) to a sibling GSEA_Dense/GSEA_LFC_Dense directory,
    # at no extra compute cost (confirmed empirically -- pvalueCutoff is a
    # post-hoc filter on an already-fully-computed fgsea result). Feeds a
    # statistically sound NES correlation below, instead of one computed
    # only over each compound pair's shared significant terms.
    run_gsea_dense = TRUE,

    run_gsea_dense_compound_correlation = TRUE,

    run_gsea_lfc_dense_compound_correlation = TRUE,

    # See R/gsea_compound_correlation.R header: for pathways two compounds
    # both call significant, checks whether the same core_enrichment genes
    # are actually driving it, not just whether the pathway ID matches.
    run_gsea_leading_edge_correlation = TRUE,

    run_pathway_specificity_comparison = TRUE,

    run_gsva = TRUE,

    run_maya = TRUE,

    run_maya_differential = TRUE,

    run_gsva_compound_correlation = TRUE,

    run_pathway_downregulation_skew = TRUE,

    # See R/geneset_direction_mix.R header: how many KEGG pathways
    # contain both significant up- and down-regulated member genes at
    # once, per compound, and what that internal split looks like.
    run_geneset_direction_mix = TRUE,

    run_gene_vs_pathway_comparison = TRUE,

    # See R/pathway_consensus_correlation.R header: combines the Jaccard
    # outputs of GSVA + GSEA + ORA (GSVA KEGG-only) into one consensus
    # compound-similarity view plus a method-agreement diagnostic.
    run_pathway_consensus_correlation = TRUE,


    #---------------------------------------------------------------------------
    # GO / KEGG Enrichment
    #---------------------------------------------------------------------------

    go_ontology = "BP",

    go_kegg_log2fc_cutoff = 0.5,

    exclude_groups_pattern = "T007",


    #---------------------------------------------------------------------------
    # GSEA (Gene Set Enrichment Analysis)
    #---------------------------------------------------------------------------

    gsea_min_gene_set_size = 10,

    gsea_max_gene_set_size = 500,

    # Number of most-variable (by NES across compounds) pathways to show
    # in the pathway x compound NES heatmap.
    gsea_nes_heatmap_top_pathways = 30,

    # Number of pathways with the strongest cross-compound NES sign split
    # (max(NES) * min(NES) most negative) to plot NES-vs-dose for.
    gsea_bidirectional_top_pathways = 20,

    # Number of pathways with the "cleanest" dose-response divergence
    # (compounds clustered at a similar NES at their lowest dose, split
    # into clearly up/down groups by their top dose) to plot.
    gsea_divergence_top_pathways = 20,


    #---------------------------------------------------------------------------
    # Pathway Consensus (Cross-Method Compound-Similarity Agreement)
    #---------------------------------------------------------------------------

    # A compound-pair cell needs at least this many methods' Jaccard
    # values present to compute a consensus/agreement value there,
    # otherwise NA. GO pairs max out at 2 (GSEA + ORA, no GSVA).
    pathway_consensus_min_methods = 2,


    #---------------------------------------------------------------------------
    # Gene Rank Overlap (Cross-Compound Top-N Up/Down Gene Consistency)
    #---------------------------------------------------------------------------

    # Representative N for the single compound x compound Jaccard heatmap.
    gene_rank_overlap_n = 500,

    # Range of N swept for the threshold-agnostic mean-Jaccard-vs-N plot;
    # 2976 = 25% of the ~11905-gene universe (top quartile).
    gene_rank_overlap_n_sweep = c(50, 100, 250, 500, 1000, 2000, 2976),


    #---------------------------------------------------------------------------
    # GSVA (Gene Set Variation Analysis)
    #---------------------------------------------------------------------------

    gsva_min_gene_set_size = 10,

    gsva_max_gene_set_size = 500,

    gsva_kcdf = "Gaussian",

    gsva_heatmap_top_pathways = 30,

    gsva_pairwise_comparisons = list(),


    #---------------------------------------------------------------------------
    # MAYA (Pathway Activity, EXPERIMENTAL on bulk data -- see R/maya.R)
    #---------------------------------------------------------------------------

    maya_heatmap_top_modes = 30,


    #---------------------------------------------------------------------------
    # Method Comparison / Dose-Response
    #---------------------------------------------------------------------------

    dose_response_compounds = character(0),

    core_gene_set_subsets = list(),

    # Starting points, not a final answer -- edit/replace freely. Each entry
    # is 2-5 compound codes for a Venn diagram (R/ligand_group_venn.R),
    # seeded from this session's Jaccard/LFC-correlation clustering
    # (results/AMP0961/DESeq2/Tables/compound_jaccard_similarity.csv,
    # compound_lfc_correlation.csv).
    venn_compound_groups = list(
        full_agonists = c("GW1929", "Dar", "Rosi", "Eda"),
        av_series = c("AV1", "AV2", "AV3", "AV4"),
        mid_potency = c("13ac", "3g", "1L", "INT131", "DS6930"),
        outlier_contrast = c("T007", "SR1664")
    ),

    # Groups still listed above (so they keep their own per-group Venn) but
    # excluded from the cross-group "core signature" comparison
    # (Venn_group_consensus_*/Venn_group_union_*) -- outlier_contrast was
    # deliberately a divergence sanity check, not a real pharmacological
    # cluster, so it just adds empty regions/clutter to that comparison.
    venn_cross_group_exclude = c("outlier_contrast"),

    # Co-treatment suffix appended to a compound's own top-dose group name
    # (e.g. "GW1929_100nM" -> "GW1929_100nM_T007_100nM") for
    # R/t007_curated_comparison.R. SR1664, SR16832, and T007 itself have no
    # such contrast and are excluded from that analysis.
    t007_co_treatment_suffix = "T007_100nM",


    #---------------------------------------------------------------------------
    # Figure Options
    #---------------------------------------------------------------------------

    save_pdf = TRUE,

    save_png = TRUE,

    figure_width = 8,

    figure_height = 6,

    figure_dpi = 600,


    #---------------------------------------------------------------------------
    # PCA Options
    #---------------------------------------------------------------------------

    pca_top_variable_genes = 500,

    pca_center = TRUE,

    pca_scale = TRUE,


    #---------------------------------------------------------------------------
    # UMAP Options
    #---------------------------------------------------------------------------

    umap_n_neighbors = 15,

    umap_min_dist = 0.1,

    umap_max_legend_groups = 30,


    #---------------------------------------------------------------------------
    # Heatmap Options
    #---------------------------------------------------------------------------

    heatmap_top_genes = 50,

    cluster_rows = TRUE,

    cluster_columns = TRUE,


    #---------------------------------------------------------------------------
    # Gene Detection Saturation Curve
    #---------------------------------------------------------------------------
    #
    # Uses non-deduplicated READ counts (counts.read/, not counts.umi/) against
    # the true total sequencing depth from the provider's per-sample QC table,
    # not the main counts_file above. One path per library, same order as
    # counts_file.
    #---------------------------------------------------------------------------

    saturation_reads_file = file.path(
        "/mnt/d/DRUGseq/experiment/AMP0961_results/AMP0961/counts.read/counts",
        c(
            "SP_AV1_01_LIB00006625.read.counts.sampleIDs.txt",
            "SP_AV2_01_LIB00006626.read.counts.sampleIDs.txt",
            "SP_AV3_01_LIB00006627.read.counts.sampleIDs.txt",
            "SP_AV4_01_LIB00006628.read.counts.sampleIDs.txt",
            "SP_AV5_01_LIB00006629.read.counts.sampleIDs.txt",
            "SP_AV6_01_LIB00006630.read.counts.sampleIDs.txt",
            "SP_AV7_01_LIB00006631.read.counts.sampleIDs.txt",
            "SP_AV8_01_LIB00006632.read.counts.sampleIDs.txt",
            "SP_AV9_01_LIB00006633.read.counts.sampleIDs.txt",
            "SP_AV10_01_LIB00006634.read.counts.sampleIDs.txt"
        )
    ),

    saturation_qc_file = file.path(
        "/mnt/d/DRUGseq/experiment/AMP0961_results/AMP0961/qc",
        c(
            "SP_AV1_01_LIB00006625_matrix.alignment.by.sample.txt",
            "SP_AV2_01_LIB00006626_matrix.alignment.by.sample.txt",
            "SP_AV3_01_LIB00006627_matrix.alignment.by.sample.txt",
            "SP_AV4_01_LIB00006628_matrix.alignment.by.sample.txt",
            "SP_AV5_01_LIB00006629_matrix.alignment.by.sample.txt",
            "SP_AV6_01_LIB00006630_matrix.alignment.by.sample.txt",
            "SP_AV7_01_LIB00006631_matrix.alignment.by.sample.txt",
            "SP_AV8_01_LIB00006632_matrix.alignment.by.sample.txt",
            "SP_AV9_01_LIB00006633_matrix.alignment.by.sample.txt",
            "SP_AV10_01_LIB00006634_matrix.alignment.by.sample.txt"
        )
    ),

    saturation_gene_prefix = "ENSG",

    saturation_step = 100000,


    #---------------------------------------------------------------------------
    # ERCC Spike-In QC
    #---------------------------------------------------------------------------

    # Spike-in row ID prefix in counts_file (the main, UMI-deduplicated matrix).
    ercc_prefix = "ERCC",


    #---------------------------------------------------------------------------
    # Logging
    #---------------------------------------------------------------------------

    verbose = TRUE,

    log_to_file = TRUE

)

################################################################################
# End of configuration
################################################################################
