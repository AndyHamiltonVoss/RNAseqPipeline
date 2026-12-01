################################################################################
# RNAseqPipeline
#
# File: prepare_amp0786_amp0961_combined_data.R
#
# Description:
#   Data-preparation step (not a DESeq2 run): builds one combined raw
#   count matrix and metadata table spanning both AMP0786 (pilot, single
#   library, reference group "DMSO") and AMP0961 (10-library screen,
#   reference group "Control"), restricted to MRL24 and Rosi.
#
#   shared_doses_only = TRUE (the default): keep only the dose(s) tested
#   at the exact same nominal concentration in BOTH experiments for a
#   given compound -- currently MRL24_100nM and Rosi_1000nM, found by
#   intersecting each experiment's own pure-dose (compound, dose_nM)
#   pairs rather than hardcoding those two names, so this stays correct
#   if either experiment's dose series changes. This is the same pair of
#   contrasts the older, separate R/prepare_combined_experiment_data.R /
#   results/compare_both/ reproducibility check already uses, but built
#   by this file's own code and output to results/AMP0786_AMP0961/
#   instead.
#
#   shared_doses_only = FALSE: keep EVERY pure (non-combo) dose each
#   experiment tested for these two compounds (this file's original
#   behavior). Either way, only the AMP0961 libraries that actually
#   contain one of the kept doses are used for library-matched controls.
#
#   "group" pools EVERY level across BOTH experiments -- Control
#   (AMP0786's DMSO relabeled, plus AMP0961's library-matched Control
#   samples) and each drug/dose ("MRL24_100nM"/"Rosi_1000nM" each
#   combine both experiments' samples into one level) -- so a downstream
#   "~ library + group" fit pools each drug's AMP0786 and AMP0961
#   samples into ONE DESeq2 coefficient per drug, vs. the one shared
#   Control baseline, with "library" as the only term absorbing the
#   AMP0786-vs-AMP0961 technical difference. This means the fitted drug
#   effect assumes AMP0786 and AMP0961 share the same underlying effect
#   once "library" is adjusted for (no drug x experiment interaction
#   term) -- a deliberate choice, not an oversight; `group_by_experiment`
#   below is kept for anyone who wants to check that assumption.
#
#   Pooling Control across experiments (rather than leaving it
#   experiment-specific, as an early version of
#   R/prepare_combined_experiment_data.R also had to learn the hard way)
#   is what keeps "~ library + group" full rank: AMP0786's single
#   library would otherwise become a perfect linear function of its own
#   (all-AMP0786) group levels. Now that every group is pooled (not just
#   Control), this is checked empirically below for whatever dose
#   selection is in play, not just assumed to still hold.
#
#   `group_by_experiment` (same as `group` used to be: Control/
#   MRL24_<dose>_AMP0786/MRL24_<dose>_AMP0961/...) and `original_group`
#   (pre-Control-unification, i.e. DMSO vs. Control) are both kept for
#   traceability. `unified_group` is kept too, identical to `group` --
#   this file's own prior documentation and this session's discussion
#   already refer to the pooled label by that name.
#
################################################################################

#===============================================================================
# Build Combined Raw Count Matrix and Metadata (All MRL24/Rosi Doses)
#===============================================================================

build_amp0786_amp0961_combined_dataset <- function(shared_doses_only = TRUE) {

    message(sprintf(
        "Building combined AMP0786/AMP0961 raw dataset (%s)...",
        if (shared_doses_only) "shared doses only" else "all MRL24/Rosi doses"
    ))

    output_dir <- "results/AMP0786_AMP0961"
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    target_compounds <- c("MRL24", "Rosi")

    # (group name) -> (compound, dose_nM) for every PURE target-compound
    # dose group in a vector of group names (combo/co-treatment groups
    # and other compounds parse to NULL or a non-target compound and are
    # dropped).
    parse_pure_target_doses <- function(group_names) {

        unique_groups <- unique(group_names)

        parsed <- lapply(unique_groups, parse_dose_group)

        keep <- !vapply(parsed, is.null, logical(1)) &
            vapply(parsed, function(p) !is.null(p) && p$compound %in% target_compounds, logical(1))

        data.frame(
            group = unique_groups[keep],
            compound = vapply(parsed[keep], `[[`, character(1), "compound"),
            dose_nM = vapply(parsed[keep], `[[`, numeric(1), "dose_nM"),
            stringsAsFactors = FALSE
        )

    }

    amp0786_raw_metadata <- read.csv("results/AMP0786/Metadata/sample_metadata.csv", stringsAsFactors = FALSE)
    amp0961_raw_metadata <- read.csv("results/AMP0961/Metadata/sample_metadata.csv", stringsAsFactors = FALSE)

    amp0786_dose_table <- parse_pure_target_doses(amp0786_raw_metadata$group)
    amp0961_dose_table <- parse_pure_target_doses(amp0961_raw_metadata$group)

    if (shared_doses_only) {

        shared_pairs <- merge(
            amp0786_dose_table[, c("compound", "dose_nM")],
            amp0961_dose_table[, c("compound", "dose_nM")]
        )

        message(sprintf(
            "Doses shared (same nominal concentration) between AMP0786 and AMP0961: %s",
            paste(sprintf("%s_%gnM", shared_pairs$compound, shared_pairs$dose_nM), collapse = ", ")
        ))

        amp0786_dose_table <- merge(amp0786_dose_table, shared_pairs)
        amp0961_dose_table <- merge(amp0961_dose_table, shared_pairs)

    }

    amp0786_target_groups <- amp0786_dose_table$group
    amp0961_target_groups <- amp0961_dose_table$group

    #===========================================================================
    # AMP0786: Kept MRL24/Rosi Doses + DMSO (One Library, So Controls
    # Need No Library Filtering)
    #===========================================================================

    amp0786_metadata <- amp0786_raw_metadata[
        amp0786_raw_metadata$group == "DMSO" | amp0786_raw_metadata$group %in% amp0786_target_groups,
    ]

    amp0786_metadata$library <- "SP_L270526AV1_01"
    amp0786_metadata$experiment <- "AMP0786"
    amp0786_metadata$original_group <- amp0786_metadata$group
    amp0786_metadata$unified_group <- amp0786_metadata$group
    amp0786_metadata$unified_group[amp0786_metadata$unified_group == "DMSO"] <- "Control"
    amp0786_metadata$group_by_experiment <- ifelse(
        amp0786_metadata$unified_group == "Control",
        "Control",
        paste0(amp0786_metadata$unified_group, "_", amp0786_metadata$experiment)
    )
    amp0786_metadata$group <- amp0786_metadata$unified_group
    amp0786_metadata$original_sample_id <- amp0786_metadata$sample
    amp0786_metadata$sample <- paste0("AMP0786__", amp0786_metadata$original_sample_id)

    #===========================================================================
    # AMP0961: Kept MRL24/Rosi Doses + Only Library-Matched Controls
    #===========================================================================

    is_target_dose_row <- amp0961_raw_metadata$group %in% amp0961_target_groups

    drug_libraries <- unique(amp0961_raw_metadata$library[is_target_dose_row])

    message(sprintf(
        "AMP0961 libraries containing a kept MRL24/Rosi dose: %s",
        paste(sort(drug_libraries), collapse = ", ")
    ))

    amp0961_keep <- is_target_dose_row |
        (amp0961_raw_metadata$group == "Control" & amp0961_raw_metadata$library %in% drug_libraries)

    amp0961_metadata <- amp0961_raw_metadata[amp0961_keep, ]

    amp0961_metadata$experiment <- "AMP0961"
    amp0961_metadata$original_group <- amp0961_metadata$group
    amp0961_metadata$unified_group <- amp0961_metadata$group
    amp0961_metadata$group_by_experiment <- ifelse(
        amp0961_metadata$unified_group == "Control",
        "Control",
        paste0(amp0961_metadata$unified_group, "_", amp0961_metadata$experiment)
    )
    amp0961_metadata$group <- amp0961_metadata$unified_group
    amp0961_metadata$original_sample_id <- amp0961_metadata$sample
    amp0961_metadata$sample <- paste0("AMP0961__", amp0961_metadata$original_sample_id)

    #===========================================================================
    # Combine Metadata
    #===========================================================================

    metadata_columns <- c("sample", "original_sample_id", "group", "unified_group", "group_by_experiment", "original_group", "replicate", "library", "experiment")

    combined_metadata <- rbind(
        amp0786_metadata[, metadata_columns],
        amp0961_metadata[, metadata_columns]
    )

    message(sprintf(
        "Combined metadata: %d samples (%d AMP0786, %d AMP0961).",
        nrow(combined_metadata), sum(combined_metadata$experiment == "AMP0786"), sum(combined_metadata$experiment == "AMP0961")
    ))

    message("group (pooled -- what DESeq2 will actually use) x experiment:")
    print(table(combined_metadata$group, combined_metadata$experiment))

    message("group_by_experiment (for traceability only) x experiment:")
    print(table(combined_metadata$group_by_experiment, combined_metadata$experiment))

    print(table(combined_metadata$library, combined_metadata$experiment))

    #===========================================================================
    # Confirm the "~ library + group" Design Is Full Rank, Now That
    # "group" Pools Every Level (Not Just Control) Across Experiments
    #===========================================================================

    design_matrix <- stats::model.matrix(
        ~ library + group,
        data = within(combined_metadata, { library <- factor(library); group <- factor(group) })
    )

    design_rank <- qr(design_matrix)$rank

    message(sprintf(
        "~ library + group design matrix: %d columns, rank %d (%s).",
        ncol(design_matrix), design_rank,
        if (design_rank == ncol(design_matrix)) "full rank" else "RANK-DEFICIENT"
    ))

    if (design_rank != ncol(design_matrix)) {
        warning("~ library + group is rank-deficient for this combined dataset -- a downstream DESeq2 fit on this design will fail or drop columns.")
    }

    #===========================================================================
    # Load and Subset Raw Counts
    #===========================================================================

    amp0786_counts_file <- "/mnt/d/DRUGseq/preliminary/AMP0786_results/AMP0786/counts.umi/counts/SP_L270526AV1_01.umi.counts.sampleIDs.txt"

    amp0961_counts_file <- file.path(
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
    )

    amp0786_counts <- read_counts(amp0786_counts_file)
    amp0961_counts <- read_counts(amp0961_counts_file)

    amp0786_counts <- amp0786_counts[, amp0786_metadata$original_sample_id, drop = FALSE]
    amp0961_counts <- amp0961_counts[, amp0961_metadata$original_sample_id, drop = FALSE]

    shared_genes <- intersect(rownames(amp0786_counts), rownames(amp0961_counts))

    message(sprintf(
        "Gene ID overlap: %d shared / %d AMP0786 / %d AMP0961 (%.1f%% of the smaller set).",
        length(shared_genes), nrow(amp0786_counts), nrow(amp0961_counts),
        100 * length(shared_genes) / min(nrow(amp0786_counts), nrow(amp0961_counts))
    ))

    amp0786_counts <- amp0786_counts[shared_genes, , drop = FALSE]
    amp0961_counts <- amp0961_counts[shared_genes, , drop = FALSE]

    colnames(amp0786_counts) <- paste0("AMP0786__", colnames(amp0786_counts))
    colnames(amp0961_counts) <- paste0("AMP0961__", colnames(amp0961_counts))

    combined_counts <- cbind(amp0786_counts, amp0961_counts)
    combined_counts <- combined_counts[, combined_metadata$sample, drop = FALSE]

    #===========================================================================
    # Save Outputs
    #===========================================================================

    write.csv(combined_metadata, file.path(output_dir, "combined_metadata.csv"), row.names = FALSE)

    combined_counts_out <- data.frame(Gene_id = rownames(combined_counts), combined_counts, check.names = FALSE)

    utils::write.table(
        combined_counts_out,
        file.path(output_dir, "combined_raw_counts.txt"),
        sep = "\t", row.names = FALSE, quote = FALSE
    )

    message("Combined dataset written to results/AMP0786_AMP0961/.")

    return(
        list(
            metadata = combined_metadata,
            counts = combined_counts
        )
    )

}
