################################################################################
# RNAseqPipeline
#
# File: ligand_group_venn.R
#
# Description:
#   Venn diagrams for specific, named groups of 2-5 compounds (e.g. a
#   pharmacologically related cluster), showing shared vs. unique DE genes
#   at each compound's own highest tested dose. Reuses the DESeq2-only
#   top-dose discovery logic already proven in R/compound_similarity.R
#   (NOT get_consensus_genes()/find_peak_dose() from R/compound_venn.R,
#   which require DESeq2 + edgeR + limma consensus and would silently
#   return empty gene sets for AMP0961, where edgeR/limma are disabled).
#   Venn geometry/rendering reuses VennDiagram::venn.diagram()'s native
#   list-of-sets interface (same call shape as build_method_venn() in
#   R/venn_diagrams.R) and save_venn_plot() for png/pdf output.
#
#   Also computes the average DESeq2 baseMean (mean of normalized counts
#   -- identical for a given gene across every contrast from the same
#   dds fit, so any one compound's table can be used as the lookup) of
#   the genes in each group/region, saved to one combined
#   ligand_group_baseMean_summary.csv, and stamped directly onto each
#   Venn region (below its gene count) via add_region_base_mean_labels().
#   Genes with baseMean < min_base_mean (default 10, i.e. very lowly
#   expressed) are dropped from every per-compound up/down set before
#   any Venn diagram, overlap count, membership table, or baseMean
#   average is built, so low-expression genes never enter any output.
#
#   Per-compound significance calls go through a two-pass threshold:
#   a gene first classified "not significant" under the primary
#   config$alpha/config$log2fc_cutoff cutoff gets a second check
#   against a looser-LFC/stricter-padj rescue threshold (default
#   log2FC > 0.5, padj < 0.01); if it passes that, it's added in. A
#   gene only needs to clear one of the two thresholds.
#
#   Finally, for genes that are "consensus" (in the 3-set overlap of
#   Venn_group_consensus_*) or "union" (anywhere in Venn_group_union_*)
#   across every non-excluded group, a faceted histogram compares each
#   such gene's log2FoldChange (averaged across each group's own
#   compounds) across groups -- Consensus_gene_LFC_histogram.png/.pdf
#   and Union_gene_LFC_histogram.png/.pdf.
#
################################################################################

#===============================================================================
# Stamp Per-Region Average baseMean Onto a Rendered Venn Diagram
#===============================================================================

# venn.diagram()'s region-count text grobs always come first in its
# returned grob list, in a fixed order determined only by the number of
# sets (not by the data) -- VennDiagram::get.venn.partitions() gives us
# the actual gene membership/region definitions, but not that grob
# order. To match them up without depending on undocumented internal
# coordinates, we build a "probe" diagram with the same set structure
# but uniquely-sized marker regions (1000 + partition-row-index), read
# back which displayed count landed in which grob position, and use
# that position -> partition-row mapping to append "\n(mean baseMean)"
# to the real grob's labels at the same positions.
add_region_base_mean_labels <- function(venn_grob, gene_sets, base_mean_lookup) {

    n <- length(gene_sets)
    set_names <- names(gene_sets)

    parts <- VennDiagram::get.venn.partitions(gene_sets)

    parts$avg_base_mean <- vapply(parts$..values.., function(genes) {
        if (length(genes) == 0) return(NA_real_)
        mean(base_mean_lookup[genes], na.rm = TRUE)
    }, numeric(1))

    probe_sets <- stats::setNames(vector("list", n), set_names)
    for (i in seq_along(set_names)) probe_sets[[i]] <- character(0)

    for (k in seq_len(nrow(parts))) {
        marker_genes <- paste0("__probe_", k, "_", seq_len(1000 + k))
        for (i in seq_along(set_names)) {
            if (isTRUE(parts[[set_names[i]]][k])) {
                probe_sets[[i]] <- c(probe_sets[[i]], marker_genes)
            }
        }
    }

    futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")

    probe_grob <- VennDiagram::venn.diagram(
        x = probe_sets, filename = NULL,
        fill = rep("white", n)
    )

    n_regions <- nrow(parts)

    is_text <- vapply(venn_grob, function(g) inherits(g, "text"), logical(1))
    region_idx <- which(is_text)[seq_len(n_regions)]

    probe_is_text <- vapply(probe_grob, function(g) inherits(g, "text"), logical(1))
    probe_region_idx <- which(probe_is_text)[seq_len(n_regions)]

    # 5-set diagrams pack many small regions close together; shrink the
    # two-line label so it fits without overlapping its neighbors (2-4
    # set diagrams have enough room at the default size).
    cex_scale <- if (n >= 5) 0.55 else 1
    digits <- if (n >= 5) 0 else 1

    for (pos in seq_len(n_regions)) {

        k <- as.numeric(as.character(probe_grob[[probe_region_idx[pos]]]$label)) - 1000
        avg_bm <- parts$avg_base_mean[k]

        real_idx <- region_idx[pos]

        if (!is.na(avg_bm)) {

            venn_grob[[real_idx]]$label <- paste0(
                venn_grob[[real_idx]]$label, "\n(",
                formatC(avg_bm, format = "f", digits = digits), ")"
            )

            if (cex_scale != 1) {
                venn_grob[[real_idx]]$gp$cex <- venn_grob[[real_idx]]$gp$cex * cex_scale
            }

        }

    }

    venn_grob

}

#===============================================================================
# Run Ligand-Group Venn Diagrams
#===============================================================================

run_ligand_group_venn <- function(
    config,
    min_base_mean = 10,
    rescue_log2fc_cutoff = 0.5,
    rescue_alpha = 0.01
) {

    message("Running ligand-group Venn diagrams...")

    if (!requireNamespace("VennDiagram", quietly = TRUE)) {
        stop("Package 'VennDiagram' is required.")
    }

    if (length(config$venn_compound_groups) == 0) {
        message("No venn_compound_groups configured; nothing to do.")
        return(invisible(NULL))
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

    top_dose_table <- do.call(
        rbind,
        lapply(split(dose_table, dose_table$compound), function(d) {
            d[which.max(d$dose_nM), ]
        })
    )

    per_compound <- stats::setNames(
        lapply(top_dose_table$compound, function(cmpd) {

            group <- top_dose_table$group[top_dose_table$compound == cmpd]

            results <- read.csv(
                file.path(
                    table_dir,
                    paste0("DESeq2_group_", group, "_vs_", config$reference_group, "_shrunk.csv")
                )
            )

            classified <- classify_genes(
                results, "gene", "log2FoldChange", "padj",
                config$alpha, config$log2fc_cutoff
            )

            # Rescue pass: genes that missed the primary cutoff get a
            # second check against a looser-LFC/stricter-padj threshold;
            # anything that passes that is added in (false -> true).
            rescued <- classify_genes(
                results, "gene", "log2FoldChange", "padj",
                rescue_alpha, rescue_log2fc_cutoff
            )

            classified$up <- union(classified$up, rescued$up)
            classified$down <- union(classified$down, rescued$down)

            classified$base_mean <- stats::setNames(results$baseMean, results$gene)
            classified$lfc <- stats::setNames(results$log2FoldChange, results$gene)

            classified$up <- classified$up[classified$base_mean[classified$up] >= min_base_mean]
            classified$down <- classified$down[classified$base_mean[classified$down] >= min_base_mean]

            classified

        }),
        top_dose_table$compound
    )

    # baseMean is the same for a given gene across every contrast from
    # the same dds fit (it's a property of the gene across all samples,
    # not of the specific two groups being contrasted), so any single
    # compound's lookup covers every gene in every group.
    base_mean_lookup <- per_compound[[top_dose_table$compound[1]]]$base_mean

    palette <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e")

    results_by_group <- list()

    group_consensus_sets <- list(up = list(), down = list())
    group_union_sets <- list(up = list(), down = list())

    base_mean_summary_rows <- list()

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
                    "%s: %sregulated genes (top dose)",
                    group_name, direction
                ),
                main.cex = 1.3,
                margin = 0.1
            )

            venn_grob <- add_region_base_mean_labels(venn_grob, gene_sets, base_mean_lookup)

            filename_base <- paste0("Venn_", group_name, "_", direction)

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

            mean_base_mean <- mean(gene_membership$baseMean, na.rm = TRUE)

            base_mean_summary_rows[[length(base_mean_summary_rows) + 1]] <- data.frame(
                scope = "group", group = group_name, direction = direction,
                n_genes = length(all_genes), mean_baseMean = mean_base_mean,
                stringsAsFactors = FALSE
            )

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
                gene_membership = gene_membership,
                mean_base_mean = mean_base_mean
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
                    "Group Core Comparison (%s): %sregulated genes",
                    core_type_labels[[core_type]], direction
                ),
                main.cex = 1.3,
                margin = 0.1
            )

            venn_grob <- add_region_base_mean_labels(venn_grob, group_gene_sets, base_mean_lookup)

            filename_base <- paste0("Venn_group_", core_type, "_", direction)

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

            mean_base_mean <- mean(gene_membership$baseMean, na.rm = TRUE)

            base_mean_summary_rows[[length(base_mean_summary_rows) + 1]] <- data.frame(
                scope = paste0("cross_group_", core_type), group = "(all groups)", direction = direction,
                n_genes = length(all_genes), mean_baseMean = mean_base_mean,
                stringsAsFactors = FALSE
            )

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
                gene_membership = gene_membership,
                mean_base_mean = mean_base_mean
            )

        }

    }

    #===========================================================================
    # Save Combined Average-baseMean Summary
    #===========================================================================

    if (length(base_mean_summary_rows) > 0) {

        base_mean_summary <- do.call(rbind, base_mean_summary_rows)

        save_csv(
            base_mean_summary,
            file.path(figure_dir, "ligand_group_baseMean_summary.csv"),
            row.names = FALSE
        )

        results_by_group$base_mean_summary <- base_mean_summary

    }

    #===========================================================================
    # Cross-Group LFC Histograms (Consensus and Union Gene Sets)
    #===========================================================================
    # "Consensus genes" = the 3-set overlap at the center of the
    # Venn_group_consensus_{up,down} diagrams above: genes every compound
    # in EVERY non-excluded group (e.g. all 3 potency tiers) calls
    # significant. "Union genes" = any gene any compound in any
    # non-excluded group calls significant (the full footprint of the
    # Venn_group_union_{up,down} diagrams). For each such gene, its
    # log2FoldChange is averaged across a group's own member compounds,
    # so each gene gets one LFC value per group -- letting the same
    # genes' regulation magnitude be compared across groups.

    build_cross_group_lfc_histogram <- function(core_set_up, core_set_down, combine_fn, label, file_tag) {

        participating_groups <- names(core_set_up)

        genes <- union(
            if (length(core_set_up) >= 2) Reduce(combine_fn, core_set_up) else character(0),
            if (length(core_set_down) >= 2) Reduce(combine_fn, core_set_down) else character(0)
        )

        if (length(genes) == 0 || !requireNamespace("ggplot2", quietly = TRUE)) {
            message(sprintf("No %s genes across all non-excluded groups; skipping LFC histogram.", tolower(label)))
            return(NULL)
        }

        lfc_long <- do.call(rbind, lapply(participating_groups, function(group_name) {

            compounds <- config$venn_compound_groups[[group_name]]

            lfc_matrix <- vapply(
                compounds,
                function(cmpd) per_compound[[cmpd]]$lfc[genes],
                numeric(length(genes))
            )

            data.frame(
                gene = genes,
                group = group_name,
                log2FoldChange = if (is.null(dim(lfc_matrix))) lfc_matrix else rowMeans(lfc_matrix, na.rm = TRUE),
                stringsAsFactors = FALSE
            )

        }))

        save_csv(
            lfc_long,
            file.path(figure_dir, paste0("ligand_group_", file_tag, "_lfc.csv")),
            row.names = FALSE
        )

        group_palette <- stats::setNames(
            palette[seq_along(participating_groups)],
            participating_groups
        )

        lfc_plot <- ggplot2::ggplot(
            lfc_long,
            ggplot2::aes(x = log2FoldChange, fill = group)
        ) +
            ggplot2::geom_histogram(bins = 30, color = "black", linewidth = 0.2) +
            ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey30") +
            ggplot2::scale_fill_manual(values = group_palette) +
            ggplot2::facet_wrap(~group, ncol = 1) +
            ggplot2::labs(
                title = sprintf(
                    "log2FoldChange of %s Genes (n = %d, across %d groups)",
                    label, length(genes), length(participating_groups)
                ),
                subtitle = "Per gene, log2FoldChange averaged across each group's own member compounds (top dose)",
                x = "log2FoldChange", y = "Gene count"
            ) +
            ggplot2::theme_bw() +
            ggplot2::theme(legend.position = "none")

        filename_base <- paste0(label, "_gene_LFC_histogram")

        if (isTRUE(config$save_png)) {
            ggplot2::ggsave(
                file.path(figure_dir, paste0(filename_base, ".png")),
                plot = lfc_plot,
                width = config$figure_width, height = config$figure_height, dpi = config$figure_dpi
            )
        }

        if (isTRUE(config$save_pdf)) {
            ggplot2::ggsave(
                file.path(figure_dir, paste0(filename_base, ".pdf")),
                plot = lfc_plot,
                width = config$figure_width, height = config$figure_height
            )
        }

        list(lfc_long = lfc_long, plot = lfc_plot)

    }

    consensus_lfc <- build_cross_group_lfc_histogram(
        group_consensus_sets$up, group_consensus_sets$down, intersect, "Consensus", "consensus"
    )

    union_lfc <- build_cross_group_lfc_histogram(
        group_union_sets$up, group_union_sets$down, union, "Union", "union"
    )

    if (!is.null(consensus_lfc)) {
        results_by_group$consensus_lfc <- consensus_lfc$lfc_long
        results_by_group$consensus_lfc_plot <- consensus_lfc$plot
    }

    if (!is.null(union_lfc)) {
        results_by_group$union_lfc <- union_lfc$lfc_long
        results_by_group$union_lfc_plot <- union_lfc$plot
    }

    message("Ligand-group Venn diagrams complete.")

    return(results_by_group)

}
