################################################################################
# RNAseqPipeline
#
# File: reactome_dose_dotplot.R
#
# Description:
#   Reactome over-representation analysis (ORA) driver for the generic
#   pathway dose-response dot plot engine (R/pathway_dose_dotplot.R,
#   source that file first). Foreground gene lists use their own cutoff
#   (log2FoldChange > 1 for up / < -1 for down, padj < 0.05 by default)
#   rather than config$go_kegg_log2fc_cutoff/alpha -- a separate,
#   explicit ask from the pipeline's regular GO/KEGG module
#   (R/enrichment.R). Requires the ReactomePA and reactome.db packages.
#
#   Entry point: run_reactome_dose_dotplots(config, log2fc_cutoff = 1,
#   alpha = 0.05, max_pathways = 40). See R/pathway_dose_dotplot.R's
#   header for the dot plot layouts and the dense-then-significant-
#   filter design.
#
################################################################################

#===============================================================================
# Build a Dense Reactome ORA Function, Closed Over a Fixed Entrez Universe
#===============================================================================

make_reactome_dense_ora <- function(dose_groups, config) {

    org_pkg <- get_organism_db(config$organism)
    org_db <- get(org_pkg, envir = asNamespace(org_pkg))

    reactome_organism <- switch(
        tolower(config$organism),
        human = "human",
        mouse = "mouse",
        stop("Unsupported organism for Reactome enrichment: ", config$organism)
    )

    # Every contrast shares one fitted DESeq2 model, so the tested gene
    # universe is identical across groups; read/map it once.
    first_file <- file.path(
        config$output_directory, "DESeq2", "Tables",
        paste0("DESeq2_group_", dose_groups$group[1], "_vs_", config$reference_group, "_shrunk.csv")
    )

    universe_gene_ids <- read.csv(first_file)$gene

    universe_entrez_ids <- suppressMessages(
        clusterProfiler::bitr(
            universe_gene_ids,
            fromType = "ENSEMBL",
            toType = "ENTREZID",
            OrgDb = org_db
        )
    )$ENTREZID

    function(gene_list) {

        if (length(gene_list) == 0) {
            return(NULL)
        }

        gene_ids <- suppressMessages(
            clusterProfiler::bitr(
                gene_list,
                fromType = "ENSEMBL",
                toType = "ENTREZID",
                OrgDb = org_db
            )
        )

        if (nrow(gene_ids) == 0) {
            return(NULL)
        }

        tryCatch(
            ReactomePA::enrichPathway(
                gene = gene_ids$ENTREZID,
                universe = universe_entrez_ids,
                organism = reactome_organism,
                pAdjustMethod = "BH",
                pvalueCutoff = 1,
                qvalueCutoff = 1
            ),
            error = function(e) {
                warning("Dense Reactome enrichment failed: ", conditionMessage(e))
                NULL
            }
        )

    }

}

#===============================================================================
# Run Both Reactome Dose-Response Dot Plot Layouts (Up/Down)
#===============================================================================

run_reactome_dose_dotplots <- function(
    config, log2fc_cutoff = 1, alpha = 0.05, max_pathways = 40,
    figure_width = 10, figure_height = 9, figure_dpi = 600
) {

    if (!requireNamespace("ReactomePA", quietly = TRUE)) {
        stop("Package 'ReactomePA' is required.")
    }

    run_pathway_dose_dotplots(
        config, source_label = "Reactome", make_dense_ora = make_reactome_dense_ora,
        log2fc_cutoff = log2fc_cutoff, alpha = alpha, max_pathways = max_pathways,
        figure_width = figure_width, figure_height = figure_height, figure_dpi = figure_dpi
    )

}
