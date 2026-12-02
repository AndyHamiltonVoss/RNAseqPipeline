################################################################################
# RNAseqPipeline
#
# File: config_AMP0786_AMP0961.R
#
# Description:
#   Combined AMP0786/AMP0961 MRL24/Rosi analysis: DESeq2 + GO/KEGG ORA +
#   GSEA on the merged raw dataset built by
#   R/prepare_amp0786_amp0961_combined_data.R
#   (results/AMP0786_AMP0961/combined_raw_counts.txt,
#   results/AMP0786_AMP0961/combined_metadata.csv), restricted to the one
#   dose per compound shared by nominal concentration between the two
#   experiments (MRL24_100nM, Rosi_1000nM; shared_doses_only = TRUE,
#   that file's default), plus only the AMP0961 libraries that contain
#   one of those doses (library-matched controls). design_formula =
#   "~ library + group" adjusts for both the between-experiment batch
#   effect and AMP0961's within-experiment library-to-library variation
#   in one joint fit (confirmed full rank, 6 of 6 columns, by the
#   data-prep script itself).
#
#   metadata$group has 3 levels (Control/MRL24_100nM/Rosi_1000nM), and
#   EVERY level -- not just Control -- pools both experiments' samples
#   into one DESeq2 coefficient, with "library" as the only term
#   absorbing the AMP0786-vs-AMP0961 technical difference (see
#   R/prepare_amp0786_amp0961_combined_data.R's header for the
#   no-drug-x-experiment-interaction assumption this implies). DESeq2
#   therefore produces exactly 2 contrasts (MRL24_100nM vs. Control,
#   Rosi_1000nM vs. Control), each pooling 12 drug samples (6 AMP0786 +
#   6 AMP0961) against 18 pooled Control samples, from one joint fit
#   (shared dispersion estimation across all 42 samples).
#   `group_by_experiment` is kept in the metadata (unused by this
#   config) for anyone who wants the old per-experiment contrasts
#   instead.
#
#   Only run_deseq2, run_go, run_kegg, run_gsea, and run_gsea_lfc are
#   enabled -- every other module (QC, saturation curve, compound
#   similarity, GSVA, etc.) assumes a full single-experiment dataset and
#   isn't meaningful here, same reasoning as config_both.R. UMAP is
#   deliberately left off too, unlike config_both.R: a purpose-built pair
#   (raw vs. limma-batch-corrected, colored by compound+dose, shaped by
#   experiment) already exists via R/amp0786_amp0961_batch_umap.R.
#
#   Run via:
#       Rscript DGE_pipeline.R config_AMP0786_AMP0961.R
#
################################################################################

#===============================================================================
# PROJECT SETTINGS
#===============================================================================

config <- list(

    #---------------------------------------------------------------------------
    # General Information
    #---------------------------------------------------------------------------

    project_name = "AMP0786_AMP0961_combined",

    experiment_description =
        "Combined MRL24/Rosi analysis across every pure dose in AMP0786 and AMP0961, batch-corrected for experiment/library",

    organism = "human",

    random_seed = 1234,

    threads = 8,


    #---------------------------------------------------------------------------
    # Input Files
    #---------------------------------------------------------------------------

    counts_file = "results/AMP0786_AMP0961/combined_raw_counts.txt",

    metadata_file = "results/AMP0786_AMP0961/combined_metadata.csv",

    annotation_file = NULL,


    #---------------------------------------------------------------------------
    # Output
    #---------------------------------------------------------------------------

    output_directory = "results/AMP0786_AMP0961",

    overwrite_output = FALSE,

    save_workspace = TRUE,

    save_r_objects = TRUE,


    #---------------------------------------------------------------------------
    # Experimental Design
    #---------------------------------------------------------------------------

    reference_group = "Control",

    design_formula = "~ library + group",

    # Unused when metadata_file is set (load_metadata() reads "replicate"
    # directly instead of parsing it from sample names), kept for
    # completeness only.
    replicate_pattern = "_rep-?[0-9]+$",


    #---------------------------------------------------------------------------
    # Gene Filtering
    #---------------------------------------------------------------------------

    # Design-aware (edgeR::filterByExpr(), see DGE_pipeline.R/R/io.R)
    # instead of the pipeline's default flat "raw count >=
    # minimum_counts in >= minimum_samples" rule -- a gene only needs to
    # clear a library-size-adjusted (CPM) bar in ONE group (Control/
    # MRL24_100nM/Rosi_1000nM), not uniformly across all 42 samples.
    # Reconsidered against a flat CPM rule and a flat mean-reads rule on
    # the actual data (see R/compare_exp_gene_filter.R's header for the
    # comparison); filterByExpr was the original choice and is back as
    # the default here.
    gene_filter_method = "filterByExpr",

    # Unused while gene_filter_method = "filterByExpr" is set, kept for
    # anyone who switches to the "cpm" alternative.
    gene_filter_min_cpm = 1,

    gene_filter_min_fraction = 0.5,

    # Unused while gene_filter_method = "filterByExpr" is set, kept for
    # anyone who switches back to the default flat-threshold filter.
    minimum_counts = 10,

    minimum_samples = 2,

    remove_low_count_genes = TRUE,


    #---------------------------------------------------------------------------
    # Differential Expression
    #---------------------------------------------------------------------------

    alpha = 0.05,

    log2fc_cutoff = 1,

    # Required for both run_enrichment() (ORA) and run_gsea(rank_by =
    # "log2FoldChange") -- both read "_shrunk.csv" DESeq2 tables (see
    # R/enrichment.R/R/gsea.R headers). Design here is modest (21
    # coefficients: intercept + 4 library + 16 group), nowhere near
    # AMP0961's own ~104-column full screen that made shrinkage
    # infeasible there, so apeglm is cheap and enabled.
    lfc_shrinkage = TRUE,

    shrinkage_method = "apeglm",


    #---------------------------------------------------------------------------
    # Pipeline Modules
    #---------------------------------------------------------------------------

    run_qc = FALSE,

    run_saturation_curve = FALSE,

    run_ercc_cv = FALSE,

    run_ercc_dose_heatmap = FALSE,

    run_de_gene_heatmap = FALSE,

    run_compound_similarity = FALSE,

    run_ligand_group_venn = FALSE,

    run_t007_curated_comparison = FALSE,

    run_control_plate_correlation = FALSE,

    run_library_effect_diagnostic = FALSE,

    # A purpose-built raw-vs-batch-corrected UMAP pair already exists
    # (R/amp0786_amp0961_batch_umap.R, results/AMP0786_AMP0961/UMAP/) --
    # see this file's header.
    run_umap = FALSE,

    run_umap_batch_corrected = FALSE,

    run_umap_top_dose = FALSE,

    run_deseq2 = TRUE,

    run_limma = FALSE,

    run_edger = FALSE,

    compare_methods = FALSE,

    run_go = TRUE,

    run_kegg = TRUE,

    run_enrichment_compound_correlation = FALSE,

    run_gsea = TRUE,

    run_gsea_lfc = TRUE,

    run_gsea_compound_correlation = FALSE,

    run_gsea_lfc_compound_correlation = FALSE,

    # Needed so run_compare_exp_gsea_kegg_dotplot()'s "Pooled" column
    # has a dense (every tested pathway) source to read when
    # require_significant = FALSE.
    run_gsea_dense = TRUE,

    run_gsea_dense_compound_correlation = FALSE,

    run_gsea_lfc_dense_compound_correlation = FALSE,

    run_gsea_leading_edge_correlation = FALSE,

    run_gsva = FALSE,

    run_maya = FALSE,

    run_maya_differential = FALSE,

    run_gsva_compound_correlation = FALSE,

    run_pathway_downregulation_skew = FALSE,

    run_gene_expression_skew = FALSE,

    run_pathway_specificity_comparison = FALSE,

    run_gene_vs_pathway_comparison = FALSE,

    run_pathway_consensus_correlation = FALSE,

    pathway_consensus_min_methods = 2,


    #---------------------------------------------------------------------------
    # GO / KEGG Enrichment
    #---------------------------------------------------------------------------

    go_ontology = "BP",

    go_kegg_log2fc_cutoff = 0.5,

    # No combo/co-treatment groups exist in this combined dataset to
    # begin with (R/prepare_amp0786_amp0961_combined_data.R only keeps
    # pure MRL24/Rosi doses), so there is nothing to exclude.
    exclude_groups_pattern = "",


    #---------------------------------------------------------------------------
    # GSEA (Gene Set Enrichment Analysis)
    #---------------------------------------------------------------------------

    gsea_min_gene_set_size = 10,

    gsea_max_gene_set_size = 500,


    #---------------------------------------------------------------------------
    # Method Comparison / Dose-Response
    #---------------------------------------------------------------------------

    dose_response_compounds = character(0),

    venn_compound_groups = list(),

    venn_cross_group_exclude = character(0),

    t007_co_treatment_suffix = "",

    core_gene_set_subsets = list(),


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
    # ERCC Spike-In QC
    #---------------------------------------------------------------------------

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
