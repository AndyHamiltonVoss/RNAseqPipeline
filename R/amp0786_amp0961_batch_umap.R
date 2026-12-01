################################################################################
# RNAseqPipeline
#
# File: amp0786_amp0961_batch_umap.R
#
# Description:
#   Two sample-level UMAPs of the combined AMP0786/AMP0961 MRL24/Rosi
#   dataset built by R/prepare_amp0786_amp0961_combined_data.R
#   (results/AMP0786_AMP0961/combined_raw_counts.txt +
#   combined_metadata.csv): one on the raw (variance-stabilized, but
#   otherwise uncorrected) data, one after limma::removeBatchEffect()
#   batch correction, so the two can be compared side by side to see
#   whether the two experiments' samples mix once the batch is removed.
#
#   Both reuse run_umap_with_shape() from R/compare_exp_umap.R (color =
#   compound, shape = source, same fixed AMP0786/AMP0961 shape values)
#   by mapping this dataset's own "experiment" column to "source" and
#   "unified_group" (Control/MRL24_<dose>/Rosi_<dose>, the full
#   treatment identity including dose -- see
#   R/prepare_amp0786_amp0961_combined_data.R's header) to "compound".
#
#   Batch variable is "library" (5 levels: AMP0786's one library, plus
#   the 4 AMP0961 libraries that contain an MRL24/Rosi dose), not the
#   coarser 2-level "experiment" -- matching the "~ library + group"
#   design the combined dataset was already built and rank-checked
#   around, since AMP0961 itself has library-to-library technical
#   variation independent of which experiment it's from.
#   removeBatchEffect()'s `design` argument protects "unified_group" (so
#   real compound/dose differences aren't regressed out along with the
#   batch), the same biological variable mapped to "compound" for
#   plotting.
#
################################################################################

#===============================================================================
# Shared: Read the Combined Dataset and Variance-Stabilize
#===============================================================================

read_amp0786_amp0961_vst <- function(combined_dir = "results/AMP0786_AMP0961") {

    if (!requireNamespace("DESeq2", quietly = TRUE)) {
        stop("Package 'DESeq2' is required.")
    }

    metadata <- read.csv(file.path(combined_dir, "combined_metadata.csv"), stringsAsFactors = FALSE)
    counts <- read_counts(file.path(combined_dir, "combined_raw_counts.txt"))

    counts <- counts[, metadata$sample, drop = FALSE]

    # Matrix-only vst() (no DESeqDataSet/design needed), blind = TRUE --
    # same call R/umap.R's own single-dataset run_umap() uses, the
    # DESeq2-recommended choice for an exploratory/QC transform that
    # shouldn't be biased toward any particular design.
    vst_data <- DESeq2::vst(round(as.matrix(counts)), blind = TRUE)

    list(vst_data = vst_data, metadata = metadata)

}

#===============================================================================
# Subset to the Top N Variable Genes
#===============================================================================

subset_top_variable_genes <- function(mat, top_n_genes = 500) {

    gene_vars <- apply(mat, 1, stats::var)

    n_top <- min(top_n_genes, nrow(mat))

    top_genes <- names(sort(gene_vars, decreasing = TRUE))[seq_len(n_top)]

    mat[top_genes, , drop = FALSE]

}

#===============================================================================
# UMAP 1: Raw (Variance-Stabilized, Uncorrected) Data
#===============================================================================

run_amp0786_amp0961_raw_umap <- function(
    combined_dir = "results/AMP0786_AMP0961",
    output_dir = file.path(combined_dir, "UMAP"),
    top_n_genes = 500,
    n_neighbors = 15,
    min_dist = 0.1,
    random_seed = 1234,
    figure_width = 9,
    figure_height = 7,
    figure_dpi = 600,
    save_png = TRUE,
    save_pdf = TRUE
) {

    message("Running AMP0786/AMP0961 raw (uncorrected) sample UMAP...")

    data <- read_amp0786_amp0961_vst(combined_dir)

    plot_metadata <- data.frame(
        sample = data$metadata$sample,
        source = data$metadata$experiment,
        compound = data$metadata$unified_group,
        stringsAsFactors = FALSE
    )

    top_var_matrix <- subset_top_variable_genes(data$vst_data, top_n_genes)

    result <- run_umap_with_shape(
        top_var_matrix, plot_metadata,
        title = "AMP0786/AMP0961 Combined Sample UMAP (Raw, Uncorrected)",
        filename_tag = "amp0786_amp0961_raw",
        output_dir = output_dir,
        n_neighbors = n_neighbors, min_dist = min_dist, random_seed = random_seed,
        figure_width = figure_width, figure_height = figure_height, figure_dpi = figure_dpi,
        save_png = save_png, save_pdf = save_pdf
    )

    message("AMP0786/AMP0961 raw sample UMAP complete.")

    result

}

#===============================================================================
# UMAP 2: limma::removeBatchEffect()-Corrected Data (Batch = Library)
#===============================================================================

run_amp0786_amp0961_batch_corrected_umap <- function(
    combined_dir = "results/AMP0786_AMP0961",
    output_dir = file.path(combined_dir, "UMAP"),
    top_n_genes = 500,
    n_neighbors = 15,
    min_dist = 0.1,
    random_seed = 1234,
    figure_width = 9,
    figure_height = 7,
    figure_dpi = 600,
    save_png = TRUE,
    save_pdf = TRUE
) {

    message("Running AMP0786/AMP0961 limma batch-corrected sample UMAP...")

    if (!requireNamespace("limma", quietly = TRUE)) {
        stop("Package 'limma' is required.")
    }

    data <- read_amp0786_amp0961_vst(combined_dir)

    protect_design <- stats::model.matrix(~ unified_group, data = data$metadata)

    corrected <- limma::removeBatchEffect(
        data$vst_data,
        batch = factor(data$metadata$library),
        design = protect_design
    )

    plot_metadata <- data.frame(
        sample = data$metadata$sample,
        source = data$metadata$experiment,
        compound = data$metadata$unified_group,
        stringsAsFactors = FALSE
    )

    # Top-variable genes recomputed on the CORRECTED matrix -- batch
    # correction changes the variance structure, so the gene set that's
    # actually most variable post-correction isn't necessarily the same
    # one selected from the raw UMAP's uncorrected data.
    top_var_matrix <- subset_top_variable_genes(corrected, top_n_genes)

    result <- run_umap_with_shape(
        top_var_matrix, plot_metadata,
        title = "AMP0786/AMP0961 Combined Sample UMAP (limma Batch-Corrected)",
        filename_tag = "amp0786_amp0961_batch_corrected",
        output_dir = output_dir,
        n_neighbors = n_neighbors, min_dist = min_dist, random_seed = random_seed,
        figure_width = figure_width, figure_height = figure_height, figure_dpi = figure_dpi,
        save_png = save_png, save_pdf = save_pdf
    )

    message("AMP0786/AMP0961 batch-corrected sample UMAP complete.")

    result

}
