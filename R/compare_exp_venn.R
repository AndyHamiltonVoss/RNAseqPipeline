################################################################################
# RNAseqPipeline
#
# File: compare_exp_venn.R
#
# Description:
#   Per-compound, 3-way Venn diagram of DEGs (|log2FoldChange| >=
#   log2fc_cutoff & padj < alpha, both directions combined) across
#   AMP0786, AMP0961, and the AMP0786_AMP0961 Pooled analysis for one
#   compound, AT the one dose shared by nominal concentration between
#   AMP0786 and AMP0961 (the same dose
#   R/prepare_amp0786_amp0961_combined_data.R's shared_doses_only
#   restriction and results/AMP0786_AMP0961/ use), so the three sets are
#   directly comparable (no dose confound). The external published-paper
#   source is deliberately excluded (per request) -- it has no raw
#   counts available (see R/compare_exp_gene_filter.R's header for the
#   same caveat elsewhere in this module).
#
#   Reuses build_method_venn() (R/venn_diagrams.R,
#   VennDiagram::venn.diagram()-based, generic over any 3 named gene
#   sets) and venn_regions_n() (R/compound_venn.R, generic over any N)
#   the same way run_dose_series_venn() reuses its own 4-way builder for
#   a dose series -- this is the same shape of comparison, just 3
#   SOURCES instead of 4 DOSES. Gene selection reuses classify_genes()
#   (R/dose_response.R).
#
#   AMP0786/AMP0961/Pooled are all ENSEMBL-keyed already (no SYMBOL
#   bridging needed without the external source), but still mapped to
#   ENTREZID (clusterProfiler::bitr()) for consistency with the rest of
#   this module's cross-source gene-level comparisons. All three read
#   their already-apeglm-shrunk "_shrunk.csv" files.
#
################################################################################

#===============================================================================
# DEG Set (Both Directions, ENTREZID) for One Compare-Exp Source
#===============================================================================

get_compare_exp_deg_entrez_set <- function(results_table, gene_col, from_type, org_db, alpha, log2fc_cutoff) {

    classified <- classify_genes(results_table, gene_col, "log2FoldChange", "padj", alpha, log2fc_cutoff)

    deg_genes <- union(classified$up, classified$down)

    if (length(deg_genes) == 0) {
        return(character(0))
    }

    id_map <- suppressMessages(
        clusterProfiler::bitr(deg_genes, fromType = from_type, toType = "ENTREZID", OrgDb = org_db)
    )

    unique(id_map$ENTREZID)

}

#===============================================================================
# Four-Way DEG Venn for One Compound, at Its AMP0786/AMP0961-Shared Dose
#===============================================================================

run_compare_exp_dge_venn <- function(
    compound = "Rosi",
    # The dose shared (same nominal concentration) between AMP0786 and
    # AMP0961 for this compound -- "1000nM" for Rosi, "100nM" for MRL24
    # -- see this file's header.
    shared_dose,
    amp0786_dir = "results/AMP0786/DESeq2/Tables",
    amp0961_dir = "results/AMP0961/DESeq2/Tables",
    amp0786_amp0961_dir = "results/AMP0786_AMP0961",
    log2fc_cutoff = 2,
    alpha = 0.05,
    output_dir = file.path("results/compare_exp", compound, "Venn"),
    figure_width = 8,
    figure_height = 8,
    figure_dpi = 600,
    save_png = TRUE,
    save_pdf = TRUE
) {

    message(sprintf("Running %s DEG Venn (|log2FC| >= %g, padj < %g) across sources...", compound, log2fc_cutoff, alpha))

    if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
        stop("Package 'clusterProfiler' is required.")
    }

    if (!requireNamespace("VennDiagram", quietly = TRUE)) {
        stop("Package 'VennDiagram' is required.")
    }

    org_pkg <- get_organism_db("human")
    org_db <- get(org_pkg, envir = asNamespace(org_pkg))

    pooled_group <- paste0(compound, "_", shared_dose)

    # No raw counts available for the external published-paper source
    # (see R/compare_exp_gene_filter.R's header for the same caveat
    # elsewhere), and it was dropped from this Venn per request -- just
    # the 3 internal sources, all ENSEMBL-keyed already.
    source_specs <- list(
        list(
            label = "AMP0786", from_type = "ENSEMBL",
            file = file.path(amp0786_dir, sprintf("DESeq2_group_%s_%s_vs_DMSO_shrunk.csv", compound, shared_dose))
        ),
        list(
            label = "AMP0961", from_type = "ENSEMBL",
            file = file.path(amp0961_dir, sprintf("DESeq2_group_%s_%s_vs_Control_shrunk.csv", compound, shared_dose))
        ),
        list(
            label = "Pooled", from_type = "ENSEMBL",
            file = file.path(amp0786_amp0961_dir, "DESeq2", "Tables", sprintf("DESeq2_group_%s_vs_Control_shrunk.csv", pooled_group))
        )
    )

    gene_sets <- list()

    for (spec in source_specs) {

        results_table <- if (!is.null(spec$results_table)) {
            spec$results_table
        } else {
            if (!file.exists(spec$file)) {
                warning("Missing DESeq2 file for ", spec$label, ", skipping: ", spec$file)
                next
            }
            utils::read.csv(spec$file)
        }

        gene_sets[[spec$label]] <- get_compare_exp_deg_entrez_set(
            results_table, "gene", spec$from_type, org_db, alpha, log2fc_cutoff
        )

        message(sprintf("  %s: %d DEGs", spec$label, length(gene_sets[[spec$label]])))

    }

    if (length(gene_sets) != 3) {
        stop("Expected all 3 sources (AMP0786/AMP0961/Pooled) for ", compound, "; got ", length(gene_sets))
    }

    title <- sprintf(
        "%s DEGs (|log2FC| >= %g, padj < %g)\nAcross Sources at %s",
        compound, log2fc_cutoff, alpha, shared_dose
    )

    venn_grob <- build_method_venn(gene_sets, title)

    table_dir <- file.path(output_dir, "Tables")
    figure_dir <- file.path(output_dir, "Figures")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    filename_base <- sprintf("Venn_%s_sources_%s", tolower(compound), shared_dose)

    fake_config <- list(save_png = save_png, save_pdf = save_pdf, figure_dpi = figure_dpi)

    save_venn_plot(
        venn_grob, filename_base, figure_dir, fake_config,
        width = figure_width, height = figure_height + 1.2
    )

    overlap_summary <- venn_regions_n(gene_sets)

    all_genes <- Reduce(union, gene_sets)

    gene_membership <- data.frame(entrez = all_genes, stringsAsFactors = FALSE)

    for (label in names(gene_sets)) {
        gene_membership[[label]] <- gene_membership$entrez %in% gene_sets[[label]]
    }

    save_csv(
        overlap_summary,
        file.path(table_dir, paste0(filename_base, "_overlap_counts.csv")),
        row.names = FALSE
    )

    save_csv(
        gene_membership,
        file.path(table_dir, paste0(filename_base, "_gene_membership.csv")),
        row.names = FALSE
    )

    message(sprintf("%s DEG Venn complete.", compound))

    list(gene_sets = gene_sets, overlap_summary = overlap_summary, gene_membership = gene_membership)

}

#===============================================================================
# Two-Way Venn: Rosi vs. MRL24 DEGs, Within One Source
#===============================================================================
#
# The other direction from run_compare_exp_dge_venn() above (which holds
# the compound fixed and compares sources) -- this holds the SOURCE
# fixed (AMP0786, AMP0961, or the AMP0786_AMP0961 Pooled analysis) and
# compares the two compounds' own DEG sets within it, each at that
# source's own dose for that compound (Rosi_1000nM, MRL24_100nM --
# these differ between compounds by design, not a confound here, since
# the comparison is across compounds within one source, not across
# sources). Reuses build_two_way_venn()/save_two_way_venn_plot()
# (R/compound_venn.R) directly.
#===============================================================================

run_rosi_vs_mrl24_venn <- function(
    source_label,
    # Either supply a pre-loaded results_table directly (needed for
    # External, which has no "_shrunk.csv" file to read -- its table
    # has to be built via apply_ashr_shrinkage() first, see
    # run_compare_exp_dge_venn()) or a file path to read; exactly one
    # of rosi_file/rosi_results (and mrl24_file/mrl24_results) per call.
    rosi_file = NULL,
    mrl24_file = NULL,
    rosi_results = NULL,
    mrl24_results = NULL,
    rosi_from_type = "ENSEMBL",
    mrl24_from_type = "ENSEMBL",
    rosi_dose_label,
    mrl24_dose_label,
    log2fc_cutoff = 1,
    alpha = 0.05,
    output_dir = "results/compare_exp/Rosi_vs_MRL24/Venn",
    figure_width = 7,
    figure_height = 6,
    figure_dpi = 600,
    save_png = TRUE,
    save_pdf = TRUE
) {

    message(sprintf("Running Rosi vs. MRL24 DEG Venn for %s...", source_label))

    if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
        stop("Package 'clusterProfiler' is required.")
    }

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    org_pkg <- get_organism_db("human")
    org_db <- get(org_pkg, envir = asNamespace(org_pkg))

    if (is.null(rosi_results)) {
        rosi_results <- utils::read.csv(rosi_file)
    }

    if (is.null(mrl24_results)) {
        mrl24_results <- utils::read.csv(mrl24_file)
    }

    rosi_genes <- get_compare_exp_deg_entrez_set(rosi_results, "gene", rosi_from_type, org_db, alpha, log2fc_cutoff)
    mrl24_genes <- get_compare_exp_deg_entrez_set(mrl24_results, "gene", mrl24_from_type, org_db, alpha, log2fc_cutoff)

    message(sprintf("  Rosi (%s): %d DEGs", rosi_dose_label, length(rosi_genes)))
    message(sprintf("  MRL24 (%s): %d DEGs", mrl24_dose_label, length(mrl24_genes)))

    gene_sets <- list(Rosi = rosi_genes, MRL24 = mrl24_genes)

    title <- sprintf(
        "%s: Rosi (%s) vs. MRL24 (%s) DEGs\n(|log2FC| >= %g, padj < %g)",
        source_label, rosi_dose_label, mrl24_dose_label, log2fc_cutoff, alpha
    )

    venn_plot <- build_two_way_venn(gene_sets, title)

    table_dir <- file.path(output_dir, "Tables")
    figure_dir <- file.path(output_dir, "Figures")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    filename_base <- sprintf("Venn_rosi_vs_mrl24_%s", source_label)

    fake_config <- list(save_png = save_png, save_pdf = save_pdf, figure_dpi = figure_dpi)

    save_two_way_venn_plot(
        venn_plot, filename_base, figure_dir, fake_config,
        width = figure_width, height = figure_height
    )

    overlap_summary <- data.frame(
        region = c("Rosi only", "MRL24 only", "Rosi & MRL24"),
        n_genes = c(
            length(setdiff(rosi_genes, mrl24_genes)),
            length(setdiff(mrl24_genes, rosi_genes)),
            length(intersect(rosi_genes, mrl24_genes))
        ),
        stringsAsFactors = FALSE
    )

    all_genes <- union(rosi_genes, mrl24_genes)

    gene_membership <- data.frame(
        entrez = all_genes,
        Rosi = all_genes %in% rosi_genes,
        MRL24 = all_genes %in% mrl24_genes,
        stringsAsFactors = FALSE
    )

    save_csv(
        overlap_summary,
        file.path(table_dir, paste0(filename_base, "_overlap_counts.csv")),
        row.names = FALSE
    )

    save_csv(
        gene_membership,
        file.path(table_dir, paste0(filename_base, "_gene_membership.csv")),
        row.names = FALSE
    )

    message(sprintf("%s Rosi vs. MRL24 DEG Venn complete.", source_label))

    list(gene_sets = gene_sets, overlap_summary = overlap_summary, gene_membership = gene_membership)

}

#===============================================================================
# All Three Rosi vs. MRL24 Venns (AMP0786, AMP0961, Pooled)
#===============================================================================

run_compare_exp_rosi_vs_mrl24_venn_all <- function(
    rosi_dose = "1000nM",
    mrl24_dose = "100nM",
    amp0786_dir = "results/AMP0786/DESeq2/Tables",
    amp0961_dir = "results/AMP0961/DESeq2/Tables",
    amp0786_amp0961_dir = "results/AMP0786_AMP0961/DESeq2/Tables",
    log2fc_cutoff = 1,
    alpha = 0.05
) {

    specs <- list(
        AMP0786 = list(
            rosi_file = file.path(amp0786_dir, sprintf("DESeq2_group_Rosi_%s_vs_DMSO_shrunk.csv", rosi_dose)),
            mrl24_file = file.path(amp0786_dir, sprintf("DESeq2_group_MRL24_%s_vs_DMSO_shrunk.csv", mrl24_dose))
        ),
        AMP0961 = list(
            rosi_file = file.path(amp0961_dir, sprintf("DESeq2_group_Rosi_%s_vs_Control_shrunk.csv", rosi_dose)),
            mrl24_file = file.path(amp0961_dir, sprintf("DESeq2_group_MRL24_%s_vs_Control_shrunk.csv", mrl24_dose))
        ),
        Pooled = list(
            rosi_file = file.path(amp0786_amp0961_dir, sprintf("DESeq2_group_Rosi_%s_vs_Control_shrunk.csv", rosi_dose)),
            mrl24_file = file.path(amp0786_amp0961_dir, sprintf("DESeq2_group_MRL24_%s_vs_Control_shrunk.csv", mrl24_dose))
        )
    )

    results <- list()

    for (label in names(specs)) {

        spec <- specs[[label]]

        results[[label]] <- run_rosi_vs_mrl24_venn(
            source_label = label,
            rosi_file = spec$rosi_file,
            mrl24_file = spec$mrl24_file,
            rosi_dose_label = rosi_dose,
            mrl24_dose_label = mrl24_dose,
            log2fc_cutoff = log2fc_cutoff,
            alpha = alpha
        )

    }

    results

}

#===============================================================================
# Three-Way (Across-Source) Venns of the MRL24-Unique, Rosi-Unique, and
# Shared Gene Regions From run_compare_exp_rosi_vs_mrl24_venn_all()
#===============================================================================
#
# Takes that function's per-source Rosi/MRL24 gene sets and splits each
# source into its own MRL24-only / Rosi-only / shared(both) region --
# the same three regions run_rosi_vs_mrl24_venn() already plots per
# source -- then builds ONE 3-way Venn PER REGION TYPE across the three
# sources (AMP0786, AMP0961, Pooled): is the same set of MRL24-specific
# genes found in all three sources, and likewise for Rosi-specific
# genes and for the genes the two compounds share? Reuses
# build_method_venn()/venn_regions_n() (R/venn_diagrams.R,
# R/compound_venn.R) exactly as run_compare_exp_dge_venn() does for its
# own 3-way, across-source Venn.
#===============================================================================

run_mrl24_rosi_region_venn_across_sources <- function(
    rosi_vs_mrl24_results,
    # Included in both the filename and the plot title, so a different
    # source set (e.g. External/AMP0786/AMP0961 instead of the default
    # AMP0786/AMP0961/Pooled) writes to its own files rather than
    # overwriting an earlier run's.
    comparison_label = "across_sources",
    comparison_title = "Across Sources",
    log2fc_cutoff = 1,
    alpha = 0.05,
    output_dir = "results/compare_exp/Rosi_vs_MRL24/Venn",
    figure_width = 8,
    figure_height = 9.2,
    figure_dpi = 600,
    save_png = TRUE,
    save_pdf = TRUE
) {

    message(sprintf("Running %s Venns for MRL24-unique/Rosi-unique/shared regions...", comparison_title))

    if (!requireNamespace("VennDiagram", quietly = TRUE)) {
        stop("Package 'VennDiagram' is required.")
    }

    source_labels <- names(rosi_vs_mrl24_results)

    mrl24_unique_sets <- list()
    rosi_unique_sets <- list()
    shared_sets <- list()

    for (label in source_labels) {

        gene_sets <- rosi_vs_mrl24_results[[label]]$gene_sets

        mrl24_unique_sets[[label]] <- setdiff(gene_sets$MRL24, gene_sets$Rosi)
        rosi_unique_sets[[label]] <- setdiff(gene_sets$Rosi, gene_sets$MRL24)
        shared_sets[[label]] <- intersect(gene_sets$Rosi, gene_sets$MRL24)

    }

    region_specs <- list(
        list(label = "mrl24_unique", title_label = "MRL24-Unique (Not Shared With Rosi)", gene_sets = mrl24_unique_sets),
        list(label = "rosi_unique", title_label = "Rosi-Unique (Not Shared With MRL24)", gene_sets = rosi_unique_sets),
        list(label = "rosi_mrl24_shared", title_label = "Shared Between Rosi and MRL24", gene_sets = shared_sets)
    )

    table_dir <- file.path(output_dir, "Tables")
    figure_dir <- file.path(output_dir, "Figures")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    fake_config <- list(save_png = save_png, save_pdf = save_pdf, figure_dpi = figure_dpi)

    results <- list()

    for (spec in region_specs) {

        message(sprintf("  %s:", spec$title_label))
        for (label in names(spec$gene_sets)) {
            message(sprintf("    %s: %d genes", label, length(spec$gene_sets[[label]])))
        }

        title <- sprintf(
            "%s\n%s (|log2FC| >= %g, padj < %g)",
            spec$title_label, comparison_title, log2fc_cutoff, alpha
        )

        venn_grob <- build_method_venn(spec$gene_sets, title)

        filename_base <- sprintf("Venn_%s_%s", spec$label, comparison_label)

        save_venn_plot(
            venn_grob, filename_base, figure_dir, fake_config,
            width = figure_width, height = figure_height
        )

        overlap_summary <- venn_regions_n(spec$gene_sets)

        all_genes <- Reduce(union, spec$gene_sets)

        gene_membership <- data.frame(entrez = all_genes, stringsAsFactors = FALSE)

        for (label in names(spec$gene_sets)) {
            gene_membership[[label]] <- gene_membership$entrez %in% spec$gene_sets[[label]]
        }

        save_csv(
            overlap_summary,
            file.path(table_dir, paste0(filename_base, "_overlap_counts.csv")),
            row.names = FALSE
        )

        save_csv(
            gene_membership,
            file.path(table_dir, paste0(filename_base, "_gene_membership.csv")),
            row.names = FALSE
        )

        results[[spec$label]] <- list(
            gene_sets = spec$gene_sets,
            overlap_summary = overlap_summary,
            gene_membership = gene_membership
        )

    }

    message("Across-source MRL24/Rosi region Venns complete.")

    results

}
