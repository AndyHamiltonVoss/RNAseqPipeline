################################################################################
# RNAseqPipeline
#
# File: ligand_group_venn_top_n.R
#
# Description:
#   Venn diagrams for the same named ligand groups as R/ligand_group_venn.R
#   (config$venn_compound_groups), at each compound's own highest tested
#   dose, but with a different gene-selection rule: among genes with
#   padj < alpha, rank by log2FoldChange and take the top N (default
#   500) -- descending (most positive) for "upregulated", ascending
#   (most negative) for "downregulated". No LFC-magnitude cutoff and no
#   rescue pass -- just significance, then a fixed-size rank cut, so
#   every compound contributes a set of identical size regardless of
#   how many genes it has significant (the companion fix to the
#   Jaccard/set-size-disparity issue already addressed by
#   R/gene_rank_overlap.R, applied here to the cross-compound Venn
#   view instead of a pairwise similarity matrix).
#
#   Entry point: run_ligand_group_venn_top_n(config, top_n = 500,
#   alpha = 0.05, min_base_mean = 10).
#
################################################################################

run_ligand_group_venn_top_n <- function(
    config,
    top_n = 500,
    alpha = 0.05,
    min_base_mean = 10
) {

    message(sprintf("Running top-%d-by-LFC ligand-group Venn diagrams...", top_n))

    if (!requireNamespace("VennDiagram", quietly = TRUE)) {
        stop("Package 'VennDiagram' is required.")
    }

    if (length(config$venn_compound_groups) == 0) {
        message("No venn_compound_groups configured; nothing to do.")
        return(invisible(NULL))
    }

    figure_dir <- file.path(config$output_directory, "Figures", "Venn")

    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    gene_sets_built <- build_top_n_significant_gene_sets(
        config, top_n = top_n, alpha = alpha, min_base_mean = min_base_mean
    )

    per_compound <- gene_sets_built$per_compound
    top_dose_table <- gene_sets_built$top_dose_table

    base_mean_lookup <- per_compound[[top_dose_table$compound[1]]]$base_mean

    palette <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e")

    results_by_group <- list()

    group_consensus_sets <- list(up = list(), down = list())
    group_union_sets <- list(up = list(), down = list())

    for (group_name in names(config$venn_compound_groups)) {

        compounds <- config$venn_compound_groups[[group_name]]

        missing_compounds <- setdiff(compounds, names(per_compound))

        if (length(missing_compounds) > 0) {
            warning(
                "Skipping ligand group '", group_name, "': compound(s) not found ",
                "among discovered top-dose contrasts: ",
                paste(missing_compounds, collapse = ", ")
            )
            next
        }

        if (length(compounds) < 2 || length(compounds) > 5) {
            warning(
                "Skipping ligand group '", group_name, "': VennDiagram supports ",
                "2-5 sets, got ", length(compounds), "."
            )
            next
        }

        for (direction in c("up", "down")) {

            gene_sets <- stats::setNames(
                lapply(compounds, function(cmpd) per_compound[[cmpd]][[direction]]),
                compounds
            )

            if (!(group_name %in% config$venn_cross_group_exclude)) {
                group_consensus_sets[[direction]][[group_name]] <- Reduce(intersect, gene_sets)
                group_union_sets[[direction]][[group_name]] <- Reduce(union, gene_sets)
            }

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
                    "%s: top %d %sregulated genes by log2FC (padj < %g, top dose)",
                    group_name, top_n, direction, alpha
                ),
                main.cex = 1.2,
                margin = 0.1
            )

            venn_grob <- add_region_base_mean_labels(venn_grob, gene_sets, base_mean_lookup)

            filename_base <- paste0("Venn_top", top_n, "_", group_name, "_", direction)

            save_venn_plot(
                venn_grob, filename_base, figure_dir, config,
                width = config$figure_width, height = config$figure_height
            )

            overlap_summary <- venn_regions_n(gene_sets)

            all_genes <- Reduce(union, gene_sets)

            gene_membership <- data.frame(gene = all_genes, stringsAsFactors = FALSE)

            for (i in seq_along(gene_sets)) {
                gene_membership[[compounds[i]]] <- gene_membership$gene %in% gene_sets[[i]]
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

            results_by_group[[paste0(group_name, "_", direction)]] <- list(
                gene_sets = gene_sets,
                overlap_summary = overlap_summary,
                gene_membership = gene_membership
            )

        }

    }

    #===========================================================================
    # Cross-Group Comparison: Each Group's Core Gene Set vs. Every Other Group
    #===========================================================================

    core_set_types <- list(consensus = group_consensus_sets, union = group_union_sets)

    core_type_labels <- c(
        consensus = "consensus: all compounds in group agree",
        union = "union: any compound in group"
    )

    for (core_type in names(core_set_types)) {

        for (direction in c("up", "down")) {

            group_gene_sets <- core_set_types[[core_type]][[direction]]

            if (length(group_gene_sets) < 2) {
                next
            }

            if (length(group_gene_sets) > 5) {
                warning(
                    "Skipping group-", core_type, " ", direction, " comparison: ",
                    "VennDiagram supports 2-5 sets, got ", length(group_gene_sets), "."
                )
                next
            }

            futile.logger::flog.threshold(
                futile.logger::ERROR,
                name = "VennDiagramLogger"
            )

            venn_grob <- VennDiagram::venn.diagram(
                x = group_gene_sets,
                filename = NULL,
                fill = palette[seq_along(group_gene_sets)],
                alpha = 0.5,
                cex = 1.1,
                cat.cex = 1.1,
                main = sprintf(
                    "Group Core Comparison (%s): top %d %sregulated genes by log2FC",
                    core_type_labels[[core_type]], top_n, direction
                ),
                main.cex = 1.1,
                margin = 0.1
            )

            venn_grob <- add_region_base_mean_labels(venn_grob, group_gene_sets, base_mean_lookup)

            filename_base <- paste0("Venn_top", top_n, "_group_", core_type, "_", direction)

            save_venn_plot(
                venn_grob, filename_base, figure_dir, config,
                width = max(config$figure_width, 11), height = max(config$figure_height, 7)
            )

            overlap_summary <- venn_regions_n(group_gene_sets)

            all_genes <- Reduce(union, group_gene_sets)

            gene_membership <- data.frame(gene = all_genes, stringsAsFactors = FALSE)

            group_names_in_set <- names(group_gene_sets)

            for (i in seq_along(group_gene_sets)) {
                gene_membership[[group_names_in_set[i]]] <- gene_membership$gene %in% group_gene_sets[[i]]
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

            results_by_group[[paste0("group_", core_type, "_", direction)]] <- list(
                gene_sets = group_gene_sets,
                overlap_summary = overlap_summary,
                gene_membership = gene_membership
            )

        }

    }

    message("Top-N-by-LFC ligand-group Venn diagrams complete.")

    return(results_by_group)

}
