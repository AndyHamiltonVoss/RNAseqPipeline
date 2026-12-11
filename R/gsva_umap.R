################################################################################
# RNAseqPipeline
#
# File: gsva_umap.R
#
# Description:
#   Sample-level UMAP on the GSVA pathway-score matrix (not VST gene
#   expression): every KEGG pathway that passed the gene-set-size
#   filter in run_gsva() is used directly as the UMAP input (unlike
#   R/umap.R's top-variable-gene subset -- the pathway matrix is
#   already a small, interpretable feature space, so no further
#   reduction is applied). Colored by compound, shaped by library --
#   same aesthetic convention as run_umap_top_dose_by_library() in
#   R/umap.R -- so library/plate batch structure in pathway-activity
#   space can be visually checked against compound identity.
#
#   Entry point: run_gsva_umap(config).
#
################################################################################

run_gsva_umap <- function(config) {

    message("Running UMAP on GSVA pathway scores...")

    if (!requireNamespace("uwot", quietly = TRUE)) {
        stop("Package 'uwot' is required.")
    }

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    gsva_scores <- readRDS(file.path(config$output_directory, "GSVA", "Objects", "gsva_kegg_scores.rds"))

    metadata <- read.csv(
        file.path(config$output_directory, "Metadata", "sample_metadata.csv"),
        stringsAsFactors = FALSE
    )
    rownames(metadata) <- metadata$sample

    metadata <- metadata[colnames(gsva_scores), , drop = FALSE]

    n_samples <- ncol(gsva_scores)

    n_neighbors <- min(config$umap_n_neighbors, n_samples - 1)

    set.seed(config$random_seed)

    embedding <- uwot::umap(
        t(gsva_scores),
        n_neighbors = n_neighbors,
        min_dist = config$umap_min_dist,
        n_components = 2
    )

    scores <- data.frame(
        sample = colnames(gsva_scores),
        UMAP1 = embedding[, 1],
        UMAP2 = embedding[, 2]
    )

    scores <- merge(scores, metadata, by = "sample")

    # "Control" and T007 co-treatment combo groups ("<compound>_<dose>_T007_<dose>")
    # don't match parse_dose_group()'s "<compound>_<dose>" regex directly, so
    # the combo suffix is stripped first -- otherwise each combo group falls
    # back to its own literal group name (one compound label per dose/combo
    # instead of one per compound), blowing up the color legend.
    scores$compound <- vapply(
        scores$group,
        function(g) {
            g <- as.character(g)
            base_group <- sub(paste0("_", config$t007_co_treatment_suffix, "$"), "", g)
            parsed_group <- parse_dose_group(base_group)
            if (is.null(parsed_group)) g else parsed_group$compound
        },
        character(1)
    )

    output_dir <- file.path(config$output_directory, "GSVA", "UMAP")

    table_dir <- file.path(output_dir, "Tables")
    figure_dir <- file.path(output_dir, "Figures")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        scores,
        file.path(table_dir, "gsva_umap_coordinates.csv"),
        row.names = FALSE
    )

    compounds <- sort(unique(scores$compound))

    base_colors <- c(Rosi = "#1b9e77", Control = "grey40")

    unmatched_compounds <- setdiff(compounds, names(base_colors))

    extra_palette <- grDevices::colorRampPalette(
        c("#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#1f78b4", "#33a02c", "#e31a1c")
    )(length(unmatched_compounds))

    compound_colors <- c(base_colors, stats::setNames(extra_palette, unmatched_compounds))
    compound_colors <- compound_colors[compounds]

    libraries <- sort(unique(scores$library))

    # ggplot2's default shape scale only supports 6 distinct values before
    # recycling (with a warning); up to 10 libraries can appear here.
    shape_palette <- c(16, 17, 15, 18, 3, 4, 8, 0, 1, 2, 5, 6)
    library_shapes <- stats::setNames(shape_palette[seq_along(libraries)], libraries)

    n_compounds <- length(compounds)

    umap_plot <- ggplot2::ggplot(
        scores,
        ggplot2::aes(x = UMAP1, y = UMAP2, color = compound, shape = library)
    ) +
        ggplot2::geom_point(size = 2.5, alpha = 0.85) +
        ggplot2::scale_color_manual(values = compound_colors) +
        ggplot2::scale_shape_manual(values = library_shapes) +
        ggplot2::labs(
            title = "UMAP of GSVA KEGG Pathway Scores",
            x = "UMAP1",
            y = "UMAP2",
            color = "Compound",
            shape = "Library"
        ) +
        ggplot2::theme_bw()

    # A color legend with too many entries pushes the plot panel itself off
    # the canvas, so it is dropped above a compound-count threshold rather
    # than rendering an unreadable (or invisible) plot -- the shape legend
    # (library/batch) is kept either way, since that's the point of this plot.
    if (n_compounds > config$umap_max_legend_groups) {

        message(sprintf(
            "%d compounds exceeds umap_max_legend_groups (%d); color legend suppressed.",
            n_compounds, config$umap_max_legend_groups
        ))

        umap_plot <- umap_plot + ggplot2::guides(color = "none")

    }

    legend_width <- config$figure_width + 3

    if (isTRUE(config$save_png)) {

        ggplot2::ggsave(
            file.path(figure_dir, "GSVA_UMAP_plot.png"),
            plot = umap_plot,
            width = legend_width,
            height = config$figure_height,
            dpi = config$figure_dpi
        )

    }

    if (isTRUE(config$save_pdf)) {

        ggplot2::ggsave(
            file.path(figure_dir, "GSVA_UMAP_plot.pdf"),
            plot = umap_plot,
            width = legend_width,
            height = config$figure_height
        )

    }

    message("GSVA UMAP complete.")

    return(list(scores = scores, plot = umap_plot))

}

#===============================================================================
# Run UMAP on limma::removeBatchEffect-Corrected GSVA Pathway Scores
#===============================================================================
#
# Same GSVA-score-matrix UMAP as run_gsva_umap(), but with
# limma::removeBatchEffect() applied to the score matrix first -- batch =
# metadata$library, design = model.matrix(~ group) so the group effect is
# protected rather than regressed out along with the library effect. Same
# correction strategy as run_umap_batch_corrected() in R/umap.R, applied to
# pathway scores instead of VST gene expression, to check whether the
# library-dominated clustering seen in run_gsva_umap() is a batch artifact
# that correction resolves, or whether it persists.
#===============================================================================

run_gsva_umap_batch_corrected <- function(config) {

    message("Running batch-corrected UMAP on GSVA pathway scores...")

    if (!requireNamespace("limma", quietly = TRUE)) {
        stop("Package 'limma' is required.")
    }

    if (!requireNamespace("uwot", quietly = TRUE)) {
        stop("Package 'uwot' is required.")
    }

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    gsva_scores <- readRDS(file.path(config$output_directory, "GSVA", "Objects", "gsva_kegg_scores.rds"))

    metadata <- read.csv(
        file.path(config$output_directory, "Metadata", "sample_metadata.csv"),
        stringsAsFactors = FALSE
    )
    rownames(metadata) <- metadata$sample

    metadata <- metadata[colnames(gsva_scores), , drop = FALSE]

    if (!"library" %in% names(metadata) || length(unique(metadata$library)) < 2) {
        stop("run_gsva_umap_batch_corrected() requires a metadata 'library' column with more than one level.")
    }

    design_matrix <- stats::model.matrix(~group, data = metadata)

    corrected_scores <- limma::removeBatchEffect(
        gsva_scores,
        batch = metadata$library,
        design = design_matrix
    )

    objects_dir <- file.path(config$output_directory, "GSVA", "Objects")
    dir.create(objects_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(corrected_scores, file.path(objects_dir, "gsva_kegg_scores_batch_corrected.rds"))

    n_samples <- ncol(corrected_scores)

    n_neighbors <- min(config$umap_n_neighbors, n_samples - 1)

    set.seed(config$random_seed)

    embedding <- uwot::umap(
        t(corrected_scores),
        n_neighbors = n_neighbors,
        min_dist = config$umap_min_dist,
        n_components = 2
    )

    scores <- data.frame(
        sample = colnames(corrected_scores),
        UMAP1 = embedding[, 1],
        UMAP2 = embedding[, 2]
    )

    scores <- merge(scores, metadata, by = "sample")

    scores$compound <- vapply(
        scores$group,
        function(g) {
            g <- as.character(g)
            base_group <- sub(paste0("_", config$t007_co_treatment_suffix, "$"), "", g)
            parsed_group <- parse_dose_group(base_group)
            if (is.null(parsed_group)) g else parsed_group$compound
        },
        character(1)
    )

    output_dir <- file.path(config$output_directory, "GSVA", "UMAP_batch_corrected")

    table_dir <- file.path(output_dir, "Tables")
    figure_dir <- file.path(output_dir, "Figures")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        scores,
        file.path(table_dir, "gsva_umap_coordinates_batch_corrected.csv"),
        row.names = FALSE
    )

    compounds <- sort(unique(scores$compound))

    base_colors <- c(Rosi = "#1b9e77", Control = "grey40")

    unmatched_compounds <- setdiff(compounds, names(base_colors))

    extra_palette <- grDevices::colorRampPalette(
        c("#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#1f78b4", "#33a02c", "#e31a1c")
    )(length(unmatched_compounds))

    compound_colors <- c(base_colors, stats::setNames(extra_palette, unmatched_compounds))
    compound_colors <- compound_colors[compounds]

    libraries <- sort(unique(scores$library))

    shape_palette <- c(16, 17, 15, 18, 3, 4, 8, 0, 1, 2, 5, 6)
    library_shapes <- stats::setNames(shape_palette[seq_along(libraries)], libraries)

    n_compounds <- length(compounds)

    umap_plot <- ggplot2::ggplot(
        scores,
        ggplot2::aes(x = UMAP1, y = UMAP2, color = compound, shape = library)
    ) +
        ggplot2::geom_point(size = 2.5, alpha = 0.85) +
        ggplot2::scale_color_manual(values = compound_colors) +
        ggplot2::scale_shape_manual(values = library_shapes) +
        ggplot2::labs(
            title = "UMAP of GSVA KEGG Pathway Scores (limma Batch-Corrected)",
            x = "UMAP1",
            y = "UMAP2",
            color = "Compound",
            shape = "Library"
        ) +
        ggplot2::theme_bw()

    if (n_compounds > config$umap_max_legend_groups) {

        message(sprintf(
            "%d compounds exceeds umap_max_legend_groups (%d); color legend suppressed.",
            n_compounds, config$umap_max_legend_groups
        ))

        umap_plot <- umap_plot + ggplot2::guides(color = "none")

    }

    legend_width <- config$figure_width + 3

    if (isTRUE(config$save_png)) {

        ggplot2::ggsave(
            file.path(figure_dir, "GSVA_UMAP_plot_batch_corrected.png"),
            plot = umap_plot,
            width = legend_width,
            height = config$figure_height,
            dpi = config$figure_dpi
        )

    }

    if (isTRUE(config$save_pdf)) {

        ggplot2::ggsave(
            file.path(figure_dir, "GSVA_UMAP_plot_batch_corrected.pdf"),
            plot = umap_plot,
            width = legend_width,
            height = config$figure_height
        )

    }

    message("Batch-corrected GSVA UMAP complete.")

    return(list(scores = scores, plot = umap_plot, corrected_scores = corrected_scores))

}

#===============================================================================
# Run UMAP on Batch-Corrected GSVA Scores, Restricted to Each Compound's
# Top Tested Dose + Control
#===============================================================================
#
# Same subset logic as run_umap_top_dose() in R/umap.R (each compound's
# single highest tested dose, via parse_dose_group(), plus
# config$reference_group) applied to the already limma-batch-corrected
# GSVA score matrix (R/gsva_umap.R's run_gsva_umap_batch_corrected()
# output, saved to GSVA/Objects/gsva_kegg_scores_batch_corrected.rds) --
# columns are subset first, then UMAP is re-embedded on just that subset
# (not the full 600-sample embedding restricted after the fact), since a
# 20-compound/highest-dose-only subset has a very different neighborhood
# structure than the full dataset. Colored by compound, shaped by
# library -- same convention as run_gsva_umap()/run_gsva_umap_batch_corrected().
#===============================================================================

run_gsva_umap_top_dose_batch_corrected <- function(config) {

    message("Running top-dose UMAP on batch-corrected GSVA pathway scores...")

    if (!requireNamespace("uwot", quietly = TRUE)) {
        stop("Package 'uwot' is required.")
    }

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    corrected_scores <- readRDS(file.path(config$output_directory, "GSVA", "Objects", "gsva_kegg_scores_batch_corrected.rds"))

    metadata <- read.csv(
        file.path(config$output_directory, "Metadata", "sample_metadata.csv"),
        stringsAsFactors = FALSE
    )
    rownames(metadata) <- metadata$sample

    metadata <- metadata[colnames(corrected_scores), , drop = FALSE]

    groups <- unique(as.character(metadata$group))

    parsed <- lapply(groups, parse_dose_group)

    keep <- vapply(parsed, function(x) !is.null(x), logical(1))

    dose_table <- data.frame(
        group = groups[keep],
        compound = vapply(parsed[keep], `[[`, character(1), "compound"),
        dose_nM = vapply(parsed[keep], `[[`, numeric(1), "dose_nM")
    )

    top_dose_table <- do.call(
        rbind,
        lapply(split(dose_table, dose_table$compound), function(d) {
            d[which.max(d$dose_nM), ]
        })
    )

    selected_groups <- c(config$reference_group, top_dose_table$group)

    metadata <- metadata[metadata$group %in% selected_groups, , drop = FALSE]

    message(sprintf(
        "Top-dose batch-corrected GSVA UMAP: %d compounds at their highest tested dose + %s, %d samples total.",
        nrow(top_dose_table), config$reference_group, nrow(metadata)
    ))

    corrected_scores <- corrected_scores[, rownames(metadata), drop = FALSE]

    n_samples <- ncol(corrected_scores)

    n_neighbors <- min(config$umap_n_neighbors, n_samples - 1)

    set.seed(config$random_seed)

    embedding <- uwot::umap(
        t(corrected_scores),
        n_neighbors = n_neighbors,
        min_dist = config$umap_min_dist,
        n_components = 2
    )

    scores <- data.frame(
        sample = colnames(corrected_scores),
        UMAP1 = embedding[, 1],
        UMAP2 = embedding[, 2]
    )

    scores <- merge(scores, metadata, by = "sample")

    # "Control" doesn't match parse_dose_group()'s "<compound>_<dose>" regex,
    # so it comes back NA here and falls back to the literal group name --
    # same behavior as run_umap_top_dose_by_library() in R/umap.R.
    scores$compound <- vapply(
        scores$group,
        function(g) {
            parsed_group <- parse_dose_group(as.character(g))
            if (is.null(parsed_group)) as.character(g) else parsed_group$compound
        },
        character(1)
    )

    output_dir <- file.path(config$output_directory, "GSVA", "UMAP_top_dose_batch_corrected")

    table_dir <- file.path(output_dir, "Tables")
    figure_dir <- file.path(output_dir, "Figures")

    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        scores,
        file.path(table_dir, "gsva_umap_coordinates_top_dose_batch_corrected.csv"),
        row.names = FALSE
    )

    compounds <- sort(unique(scores$compound))

    base_colors <- c(Rosi = "#1b9e77", Control = "grey40")

    unmatched_compounds <- setdiff(compounds, names(base_colors))

    extra_palette <- grDevices::colorRampPalette(
        c("#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#1f78b4", "#33a02c", "#e31a1c")
    )(length(unmatched_compounds))

    compound_colors <- c(base_colors, stats::setNames(extra_palette, unmatched_compounds))
    compound_colors <- compound_colors[compounds]

    libraries <- sort(unique(scores$library))

    shape_palette <- c(16, 17, 15, 18, 3, 4, 8, 0, 1, 2, 5, 6)
    library_shapes <- stats::setNames(shape_palette[seq_along(libraries)], libraries)

    n_compounds <- length(compounds)

    umap_plot <- ggplot2::ggplot(
        scores,
        ggplot2::aes(x = UMAP1, y = UMAP2, color = compound, shape = library)
    ) +
        ggplot2::geom_point(size = 2.5, alpha = 0.85) +
        ggplot2::scale_color_manual(values = compound_colors) +
        ggplot2::scale_shape_manual(values = library_shapes) +
        ggplot2::labs(
            title = "UMAP of GSVA KEGG Pathway Scores (Batch-Corrected, Top Tested Dose per Compound + Control)",
            x = "UMAP1",
            y = "UMAP2",
            color = "Compound",
            shape = "Library"
        ) +
        ggplot2::theme_bw()

    if (n_compounds > config$umap_max_legend_groups) {

        message(sprintf(
            "%d compounds exceeds umap_max_legend_groups (%d); color legend suppressed.",
            n_compounds, config$umap_max_legend_groups
        ))

        umap_plot <- umap_plot + ggplot2::guides(color = "none")

    }

    legend_width <- config$figure_width + 3

    if (isTRUE(config$save_png)) {

        ggplot2::ggsave(
            file.path(figure_dir, "GSVA_UMAP_plot_top_dose_batch_corrected.png"),
            plot = umap_plot,
            width = legend_width,
            height = config$figure_height,
            dpi = config$figure_dpi
        )

    }

    if (isTRUE(config$save_pdf)) {

        ggplot2::ggsave(
            file.path(figure_dir, "GSVA_UMAP_plot_top_dose_batch_corrected.pdf"),
            plot = umap_plot,
            width = legend_width,
            height = config$figure_height
        )

    }

    message("Top-dose batch-corrected GSVA UMAP complete.")

    return(list(scores = scores, plot = umap_plot, top_dose_table = top_dose_table))

}
