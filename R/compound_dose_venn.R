################################################################################
# RNAseqPipeline
#
# File: compound_dose_venn.R
#
# Description:
#   Venn diagram for ONE compound's own top N doses (default 2), showing
#   shared vs. dose-unique DE genes -- the within-compound counterpart to
#   R/ligand_group_venn.R's across-compound groups. Reuses the same
#   significance pipeline established there: classify_genes() at the
#   primary config$alpha/config$log2fc_cutoff cutoff, a rescue pass at a
#   looser-LFC/stricter-padj threshold (default log2FC > 0.5, padj <
#   0.01) for genes that missed the primary cutoff, then a baseMean >=
#   min_base_mean (default 10) floor -- plus add_region_base_mean_labels()
#   from R/ligand_group_venn.R to stamp each Venn region's average
#   baseMean under its gene count.
#
################################################################################

#===============================================================================
# Run One Compound's Dose-Comparison Venn Diagram
#===============================================================================

run_compound_dose_venn <- function(
    config,
    compound,
    n_doses = 2,
    min_base_mean = 10,
    rescue_log2fc_cutoff = 0.5,
    rescue_alpha = 0.01
) {

    message(sprintf("Running dose-comparison Venn diagram for %s...", compound))

    if (!requireNamespace("VennDiagram", quietly = TRUE)) {
        stop("Package 'VennDiagram' is required.")
    }

    table_dir <- file.path(config$output_directory, "DESeq2", "Tables")
    figure_dir <- file.path(config$output_directory, "Figures", "Venn")

    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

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

    compound_doses <- dose_table[dose_table$compound == compound, ]
    compound_doses <- compound_doses[order(-compound_doses$dose_nM), ]

    if (nrow(compound_doses) < n_doses) {
        stop(sprintf(
            "Only %d single-compound dose(s) found for '%s'; need at least %d.",
            nrow(compound_doses), compound, n_doses
        ))
    }

    top_doses <- head(compound_doses, n_doses)

    dose_labels <- format_dose_label(top_doses$dose_nM)

    per_dose <- stats::setNames(
        lapply(seq_len(nrow(top_doses)), function(i) {

            results <- read.csv(
                file.path(
                    table_dir,
                    paste0("DESeq2_group_", top_doses$group[i], "_vs_", config$reference_group, "_shrunk.csv")
                )
            )

            classified <- classify_genes(
                results, "gene", "log2FoldChange", "padj",
                config$alpha, config$log2fc_cutoff
            )

            rescued <- classify_genes(
                results, "gene", "log2FoldChange", "padj",
                rescue_alpha, rescue_log2fc_cutoff
            )

            classified$up <- union(classified$up, rescued$up)
            classified$down <- union(classified$down, rescued$down)

            classified$base_mean <- stats::setNames(results$baseMean, results$gene)

            classified$up <- classified$up[classified$base_mean[classified$up] >= min_base_mean]
            classified$down <- classified$down[classified$base_mean[classified$down] >= min_base_mean]

            classified

        }),
        dose_labels
    )

    base_mean_lookup <- per_dose[[dose_labels[1]]]$base_mean

    palette <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e")

    results_by_direction <- list()

    for (direction in c("up", "down")) {

        gene_sets <- stats::setNames(
            lapply(dose_labels, function(dl) per_dose[[dl]][[direction]]),
            dose_labels
        )

        futile.logger::flog.threshold(
            futile.logger::ERROR,
            name = "VennDiagramLogger"
        )

        venn_grob <- VennDiagram::venn.diagram(
            x = gene_sets,
            filename = NULL,
            fill = palette[seq_along(gene_sets)],
            alpha = 0.5,
            cex = 1.1,
            cat.cex = 1.1,
            main = sprintf(
                "%s: %sregulated genes across top %d doses",
                compound, direction, n_doses
            ),
            main.cex = 1.3,
            margin = 0.1
        )

        venn_grob <- add_region_base_mean_labels(venn_grob, gene_sets, base_mean_lookup)

        filename_base <- paste0("Venn_", compound, "_dose_", direction)

        save_venn_plot(
            venn_grob, filename_base, figure_dir, config,
            width = config$figure_width, height = config$figure_height
        )

        overlap_summary <- venn_regions_n(gene_sets)

        all_genes <- Reduce(union, gene_sets)

        gene_membership <- data.frame(gene = all_genes, stringsAsFactors = FALSE)

        for (i in seq_along(gene_sets)) {
            gene_membership[[dose_labels[i]]] <- gene_membership$gene %in% gene_sets[[i]]
        }

        gene_membership$baseMean <- base_mean_lookup[gene_membership$gene]

        save_csv(
            overlap_summary,
            file.path(figure_dir, paste0(filename_base, "_overlap_counts.csv")),
            row.names = FALSE
        )

        save_csv(
            gene_membership,
            file.path(figure_dir, paste0(filename_base, "_gene_membership.csv")),
            row.names = FALSE
        )

        results_by_direction[[direction]] <- list(
            gene_sets = gene_sets,
            overlap_summary = overlap_summary,
            gene_membership = gene_membership
        )

    }

    message("Dose-comparison Venn diagram complete.")

    return(results_by_direction)

}
