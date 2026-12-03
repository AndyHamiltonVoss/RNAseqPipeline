################################################################################
# RNAseqPipeline
#
# File: compound_unique_from_min.R
#
# Description:
#   Drug x drug heatmap of how many genes in the SMALLER of a compound
#   pair's significant gene sets are not also significant in the larger
#   one: unique_from_min = min(|A|, |B|) - |A n B|. Complements the
#   Jaccard heatmaps in R/compound_similarity.R -- a low value means the
#   smaller set is nearly a SUBSET of the larger one (same genes, just
#   fewer of them, consistent with the size-disparity artifact tested in
#   R/compound_jaccard_size_disparity.R); a high value (close to the
#   smaller set's own total size) means even the smaller set's genes are
#   mostly NOT shared, i.e. genuinely different biology regardless of
#   size. Reads the same per-compound top-dose DESeq2 shrunk tables and
#   uses the same classify_genes()/parse_dose_group() significance logic
#   as R/compound_similarity.R, since no file on disk persists the raw
#   per-compound significant gene ID lists themselves.
#
################################################################################

#===============================================================================
# Run the Compound Unique-Genes-Relative-to-the-Smaller-Set Diagnostic
#===============================================================================

run_compound_unique_from_min <- function(config) {

    message("Running compound unique-genes-relative-to-smaller-set diagnostic...")

    if (!requireNamespace("pheatmap", quietly = TRUE)) {
        stop("Package 'pheatmap' is required.")
    }

    table_dir <- file.path(config$output_directory, "DESeq2", "Tables")
    figure_dir <- file.path(config$output_directory, "DESeq2", "Figures")

    #===========================================================================
    # Identify Each Compound's Top-Dose Contrast (same logic as
    # R/compound_similarity.R)
    #===========================================================================

    shrunk_files <- list.files(
        table_dir,
        pattern = "^DESeq2_group_.*_shrunk\\.csv$"
    )

    group_names <- sub(
        paste0("_vs_", config$reference_group, "_shrunk\\.csv$"), "",
        sub("^DESeq2_group_", "", shrunk_files)
    )

    parsed <- lapply(group_names, parse_dose_group)
    keep <- !vapply(parsed, is.null, logical(1))

    dose_table <- data.frame(
        group = group_names[keep],
        compound = vapply(parsed[keep], `[[`, character(1), "compound"),
        dose_nM = vapply(parsed[keep], `[[`, numeric(1), "dose_nM")
    )

    top_dose_table <- do.call(
        rbind,
        lapply(split(dose_table, dose_table$compound), function(d) d[which.max(d$dose_nM), ])
    )

    compounds <- sort(top_dose_table$compound)

    message(sprintf("Comparing %d compounds at their highest tested dose.", length(compounds)))

    #===========================================================================
    # Classify Significant Up/Down Genes Per Compound
    #===========================================================================

    per_compound <- lapply(compounds, function(cmpd) {

        group <- top_dose_table$group[top_dose_table$compound == cmpd]

        results <- read.csv(
            file.path(
                table_dir,
                paste0("DESeq2_group_", group, "_vs_", config$reference_group, "_shrunk.csv")
            )
        )

        classify_genes(
            results, "gene", "log2FoldChange", "padj",
            config$alpha, config$log2fc_cutoff
        )

    })

    names(per_compound) <- compounds

    #===========================================================================
    # Unique-From-Min Matrix: min(|A|, |B|) - |A n B|, One Per Direction
    #===========================================================================

    build_unique_matrix <- function(direction) {

        m <- matrix(
            NA_real_,
            nrow = length(compounds), ncol = length(compounds),
            dimnames = list(compounds, compounds)
        )

        for (i in compounds) {
            for (j in compounds) {

                set_i <- per_compound[[i]][[direction]]
                set_j <- per_compound[[j]][[direction]]

                n_min <- min(length(set_i), length(set_j))
                shared <- length(intersect(set_i, set_j))

                m[i, j] <- n_min - shared

            }
        }

        m

    }

    unique_up_matrix <- build_unique_matrix("up")
    unique_down_matrix <- build_unique_matrix("down")

    #===========================================================================
    # Save Tables
    #===========================================================================

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(unique_up_matrix, file.path(table_dir, "compound_unique_from_min_up.csv"))
    save_csv(unique_down_matrix, file.path(table_dir, "compound_unique_from_min_down.csv"))

    #===========================================================================
    # Save Heatmaps
    #===========================================================================

    heatmap_height <- max(config$figure_height, length(compounds) * 0.5)
    heatmap_width <- heatmap_height + 2

    save_unique_heatmap <- function(matrix, direction_label, basename) {

        if (isTRUE(config$save_png)) {
            pheatmap::pheatmap(
                matrix,
                cluster_rows = isTRUE(config$cluster_rows),
                cluster_cols = isTRUE(config$cluster_columns),
                display_numbers = TRUE,
                number_format = "%.0f",
                main = sprintf("Compound Similarity: Unique %s Genes in the Smaller Set (Top Dose)", direction_label),
                filename = file.path(figure_dir, paste0(basename, ".png")),
                width = heatmap_width,
                height = heatmap_height,
                res = config$figure_dpi
            )
        }

        if (isTRUE(config$save_pdf)) {
            pheatmap::pheatmap(
                matrix,
                cluster_rows = isTRUE(config$cluster_rows),
                cluster_cols = isTRUE(config$cluster_columns),
                display_numbers = TRUE,
                number_format = "%.0f",
                main = sprintf("Compound Similarity: Unique %s Genes in the Smaller Set (Top Dose)", direction_label),
                filename = file.path(figure_dir, paste0(basename, ".pdf")),
                width = heatmap_width,
                height = heatmap_height
            )
        }

    }

    save_unique_heatmap(unique_up_matrix, "Upregulated", "Compound_unique_from_min_up_heatmap")
    save_unique_heatmap(unique_down_matrix, "Downregulated", "Compound_unique_from_min_down_heatmap")

    message("Compound unique-genes-relative-to-smaller-set diagnostic complete.")

    list(
        unique_up_matrix = unique_up_matrix,
        unique_down_matrix = unique_down_matrix
    )

}
