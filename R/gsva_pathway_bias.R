################################################################################
# RNAseqPipeline
#
# File: gsva_pathway_bias.R
#
# Description:
#   Operational-model-style pathway "bias" from the GSVA 4PL
#   dose-response fits (R/gsva_dose_response_fit.R): for a reference
#   ligand (Rosi) and a reference pathway (PPAR signaling pathway),
#   computes a log(|Emax|/|EC50|) transduction coefficient per
#   (ligand, pathway), then a bias score per (test ligand, test
#   pathway) -- the pathway-level analog of the gene-level ligand
#   bias calculation in R/ligand_bias.R, with the reference gene swapped
#   for the reference pathway and log2FoldChange swapped for this
#   transduction coefficient.
#
#     tau(ligand, pathway) = log(|Emax| / |EC50|)
#       where Emax = top - bottom (the fit's dynamic range)
#
#     delta(pathway, test_ligand) = tau(test_ligand, pathway) - tau(ref_ligand, pathway)
#
#     bias(pathway, test_ligand) = delta(pathway, test_ligand) - delta(ref_pathway, test_ligand)
#
#   Emax = top - bottom can be negative; tau takes |Emax| so the log()
#   only ever sees positive numbers, but (by default, signed_tau =
#   FALSE) the direction of the dose response is not carried into tau
#   -- tau is a magnitude-only transduction coefficient. An optional
#   signed_tau = TRUE variant multiplies tau by the dose-response
#   curve's true direction, -sign(Emax * hill_slope) -- NOT sign(Emax)
#   alone, since in this 4PL parameterization dose=0 maps to `top` when
#   hill_slope > 0 but to `bottom` when hill_slope < 0 (and vice versa
#   for dose -> Inf), so sign(Emax) by itself does not tell you whether
#   the pathway's score actually rises or falls with dose. This still
#   keeps the delta-method variance in the ordinary log-ratio form: since
#   d(tau)/d(Emax) = 1/|Emax| and d(tau)/d(EC50) = -1/|EC50|
#   regardless of sign,
#
#     Var(tau) = (Emax_se / |Emax|)^2 + (ec50_se / |EC50|)^2
#
#   and (independence assumed, as in R/ligand_bias.R):
#
#     Var(bias) = Var(tau_ref_ligand,ref_pathway) + Var(tau_test_ligand,ref_pathway)
#               + Var(tau_ref_ligand,pathway)     + Var(tau_test_ligand,pathway)
#
#     z = bias / sqrt(Var(bias)); p = 2 * pnorm(-|z|)
#
#   padj_bias is BH-adjusted per test ligand (matching
#   R/ligand_bias.R's per-compound convention).
#
#   Entry point: run_gsva_pathway_bias(config, reference_pathway =
#   "PPAR signaling pathway", reference_ligand = "Rosi").
#
################################################################################

#===============================================================================
# Signed log(Emax/EC50) Transduction Coefficient + Its Delta-Method Variance
#===============================================================================

compute_transduction_coefficient <- function(top, bottom, top_se, bottom_se, ec50, ec50_se, hill_slope, signed_tau = FALSE) {

    emax <- top - bottom
    emax_se <- sqrt(top_se^2 + bottom_se^2)

    tau <- log(abs(emax) / abs(ec50))
    if (signed_tau) {
        # In this 4PL parameterization, dose=0 maps to `top` when hill_slope > 0
        # but to `bottom` when hill_slope < 0 (and vice versa for dose -> Inf),
        # so sign(emax) alone does NOT tell you whether the pathway's score
        # actually rises or falls with dose -- the true direction is
        # -sign(emax * hill_slope).
        tau <- -sign(emax * hill_slope) * tau
    }
    tau_var <- (emax_se / abs(emax))^2 + (ec50_se / abs(ec50))^2

    list(tau = tau, tau_var = tau_var, emax = emax, emax_se = emax_se)

}

#===============================================================================
# Run Pathway-Level Ligand Bias from GSVA 4PL Dose-Response Fits
#===============================================================================

run_gsva_pathway_bias <- function(config, reference_pathway = "PPAR signaling pathway", reference_ligand = "Rosi",
                                   output_subdir = "Dose_response", signed_tau = FALSE,
                                   method_dir = "GSVA", file_prefix = "GSVA_KEGG") {

    message(
        "Calculating pathway-level ligand bias (reference pathway: ", reference_pathway,
        "; reference ligand: ", reference_ligand, "; signed_tau: ", signed_tau, ")..."
    )

    fit_table <- read.csv(
        file.path(config$output_directory, method_dir, output_subdir, paste0(file_prefix, "_4PL_dose_response_fits.csv")),
        stringsAsFactors = FALSE
    )

    fit_table <- fit_table[fit_table$converged, ]

    metadata <- read.csv(
        file.path(config$output_directory, "Metadata", "sample_metadata.csv"),
        stringsAsFactors = FALSE
    )
    dose_table <- build_compound_dose_table(metadata, config$reference_group)

    dose_range <- do.call(rbind, lapply(split(dose_table, dose_table$compound), function(d) {
        data.frame(compound = d$compound[1], min_dose_nM = min(d$dose_nM), max_dose_nM = max(d$dose_nM))
    }))

    fit_table <- merge(fit_table, dose_range, by = "compound")

    n_before <- nrow(fit_table)
    fit_table <- fit_table[fit_table$ec50 >= fit_table$min_dose_nM & fit_table$ec50 <= fit_table$max_dose_nM, ]

    message(sprintf(
        "Restricting to fits with EC50 inside the tested dose range: %d / %d converged fits kept.",
        nrow(fit_table), n_before
    ))

    tau_components <- compute_transduction_coefficient(
        fit_table$top, fit_table$bottom, fit_table$top_se, fit_table$bottom_se,
        fit_table$ec50, fit_table$ec50_se, fit_table$hill_slope, signed_tau = signed_tau
    )
    fit_table$tau <- tau_components$tau
    fit_table$tau_var <- tau_components$tau_var
    fit_table$emax <- tau_components$emax
    fit_table$emax_se <- tau_components$emax_se

    reference_rows <- fit_table[fit_table$pathway == reference_pathway, ]
    rownames(reference_rows) <- reference_rows$compound

    if (!(reference_ligand %in% rownames(reference_rows))) {
        stop("Reference ligand '", reference_ligand, "' has no converged fit for reference pathway '", reference_pathway, "'.")
    }

    reference_ligand_row <- reference_rows[reference_ligand, ]

    test_ligands <- setdiff(unique(fit_table$compound), reference_ligand)

    bias_rows <- lapply(test_ligands, function(test_ligand) {

        if (!(test_ligand %in% rownames(reference_rows))) {
            message("Skipping ", test_ligand, ": no converged fit for reference pathway.")
            return(NULL)
        }

        delta_reference_pathway <- reference_rows[test_ligand, "tau"] - reference_ligand_row$tau
        delta_reference_pathway_var <- reference_ligand_row$tau_var + reference_rows[test_ligand, "tau_var"]

        test_rows <- fit_table[fit_table$compound == test_ligand, ]
        rownames(test_rows) <- test_rows$pathway

        reference_ligand_pathway_rows <- fit_table[fit_table$compound == reference_ligand, ]
        rownames(reference_ligand_pathway_rows) <- reference_ligand_pathway_rows$pathway

        common_pathways <- intersect(rownames(test_rows), rownames(reference_ligand_pathway_rows))

        do.call(rbind, lapply(common_pathways, function(pathway) {

            tau_rl_pathway <- reference_ligand_pathway_rows[pathway, "tau"]
            tau_rl_pathway_var <- reference_ligand_pathway_rows[pathway, "tau_var"]
            tau_test_pathway <- test_rows[pathway, "tau"]
            tau_test_pathway_var <- test_rows[pathway, "tau_var"]

            delta_pathway <- tau_test_pathway - tau_rl_pathway
            delta_pathway_var <- tau_rl_pathway_var + tau_test_pathway_var

            # signed_tau = FALSE (current default): bias = test pathway delta - reference pathway delta.
            # signed_tau = TRUE (legacy, kept for side-by-side comparison): bias = reference pathway delta - test pathway delta.
            bias <- if (signed_tau) delta_reference_pathway - delta_pathway else delta_pathway - delta_reference_pathway
            bias_var <- delta_reference_pathway_var + delta_pathway_var
            bias_se <- sqrt(bias_var)
            z_score <- bias / bias_se
            p_value <- 2 * stats::pnorm(-abs(z_score))

            data.frame(
                compound = test_ligand, pathway = pathway,
                test_emax = test_rows[pathway, "emax"], test_emax_se = test_rows[pathway, "emax_se"],
                test_ec50 = test_rows[pathway, "ec50"], test_ec50_se = test_rows[pathway, "ec50_se"],
                test_r_squared = test_rows[pathway, "r_squared"],
                reference_emax = reference_ligand_pathway_rows[pathway, "emax"],
                reference_emax_se = reference_ligand_pathway_rows[pathway, "emax_se"],
                reference_ec50 = reference_ligand_pathway_rows[pathway, "ec50"],
                reference_ec50_se = reference_ligand_pathway_rows[pathway, "ec50_se"],
                reference_r_squared = reference_ligand_pathway_rows[pathway, "r_squared"],
                tau_test = tau_test_pathway, tau_reference_ligand = tau_rl_pathway,
                tau_test_at_reference_pathway = reference_rows[test_ligand, "tau"],
                tau_reference_ligand_at_reference_pathway = reference_ligand_row$tau,
                bias = bias, bias_SE = bias_se, z_score = z_score, p_value = p_value,
                stringsAsFactors = FALSE
            )

        }))

    })

    bias_table <- do.call(rbind, bias_rows)
    rownames(bias_table) <- NULL

    bias_table$padj_bias <- stats::ave(
        bias_table$p_value, bias_table$compound,
        FUN = function(p) stats::p.adjust(p, method = "BH")
    )

    output_dir <- file.path(config$output_directory, method_dir, output_subdir)
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        bias_table,
        file.path(
            output_dir,
            sprintf(
                "%s_pathway_bias_ref_%s_pathway_%s%s.csv",
                file_prefix, reference_ligand, gsub("[^A-Za-z0-9]+", "_", reference_pathway),
                if (signed_tau) "_signed_tau" else ""
            )
        ),
        row.names = FALSE
    )

    n_significant <- sum(bias_table$padj_bias < config$alpha, na.rm = TRUE)

    message(sprintf(
        "Pathway bias calculation complete: %d rows, %d significant (padj_bias < %.2f).",
        nrow(bias_table), n_significant, config$alpha
    ))

    bias_table

}
