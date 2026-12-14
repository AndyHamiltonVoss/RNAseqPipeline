################################################################################
# RNAseqPipeline
#
# File: gsva_dose_response_fit.R
#
# Description:
#   Fits a 4-parameter log-logistic (4PL/Hill) curve to each pathway's
#   single-sample GSVA enrichment scores across dose, separately for
#   every compound:
#
#     score(dose) = bottom + (top - bottom) / (1 + (dose / ec50)^hill_slope)
#
#   via drc::drm(fct = drc::LL.4()). Each compound's fitting data pools
#   its own dose series with the shared Control samples as the dose = 0
#   anchor (drc's LL.4 natively supports a dose of 0; without an anchor
#   point the bottom asymptote is unconstrained). One fit per
#   compound x pathway; many will fail to converge (flat or
#   non-monotonic pathways) and are recorded as such rather than
#   dropped silently.
#
#   Entry point: run_gsva_dose_response_fits(config, min_doses = 3).
#
################################################################################

#===============================================================================
# Fit One Compound x Pathway 4PL Curve
#===============================================================================

#===============================================================================
# Outlier handling: fit, flag points with a large standardized residual from
# that fit (robust SD via MAD, centered at 0 since a correctly specified
# curve should have residuals centered there), drop them, refit -- repeated
# up to max_outlier_iterations times or until no more points are flagged.
# This catches true outliers regardless of which dose they fall at (unlike
# a per-dose-group check), in the same spirit as GraphPad's ROUT method,
# without needing a bespoke robust-loss optimizer.
#===============================================================================

fit_one_dose_response <- function(fit_df, outlier_threshold = 2.5, max_outlier_iterations = 2, min_remaining = 6) {

    current_df <- fit_df
    n_outliers_removed <- 0
    fit <- NULL

    for (iteration in 0:max_outlier_iterations) {

        fit <- tryCatch(
            suppressWarnings(
                drc::drm(
                    score ~ dose_nM, data = current_df,
                    fct = drc::LL.4(names = c("hill_slope", "bottom", "top", "ec50"))
                )
            ),
            error = function(e) NULL
        )

        if (is.null(fit)) {
            return(NULL)
        }

        if (iteration == max_outlier_iterations) {
            break
        }

        residuals <- stats::residuals(fit)
        robust_sd <- stats::mad(residuals, center = 0)

        if (!is.finite(robust_sd) || robust_sd == 0) {
            break
        }

        is_outlier <- abs(residuals / robust_sd) > outlier_threshold

        if (!any(is_outlier) || nrow(current_df) - sum(is_outlier) < min_remaining) {
            break
        }

        current_df <- current_df[!is_outlier, ]
        n_outliers_removed <- n_outliers_removed + sum(is_outlier)

    }

    coefs <- tryCatch(suppressWarnings(summary(fit)$coefficients), error = function(e) NULL)

    if (is.null(coefs)) {
        return(NULL)
    }

    fitted_values <- stats::fitted(fit)
    observed <- current_df$score

    r_squared <- 1 - sum((observed - fitted_values)^2) / sum((observed - mean(observed))^2)

    data.frame(
        hill_slope = coefs["hill_slope:(Intercept)", "Estimate"],
        hill_slope_se = coefs["hill_slope:(Intercept)", "Std. Error"],
        bottom = coefs["bottom:(Intercept)", "Estimate"],
        bottom_se = coefs["bottom:(Intercept)", "Std. Error"],
        top = coefs["top:(Intercept)", "Estimate"],
        top_se = coefs["top:(Intercept)", "Std. Error"],
        ec50 = coefs["ec50:(Intercept)", "Estimate"],
        ec50_se = coefs["ec50:(Intercept)", "Std. Error"],
        r_squared = r_squared,
        converged = TRUE,
        n_samples = nrow(current_df),
        n_outliers_removed = n_outliers_removed,
        stringsAsFactors = FALSE
    )

}

#===============================================================================
# Build the (Compound, Pathway) Fitting Dataset Table
#===============================================================================

build_compound_dose_table <- function(metadata, reference_group) {

    groups <- unique(as.character(metadata$group))

    parsed <- lapply(groups, parse_dose_group)

    keep <- vapply(parsed, Negate(is.null), logical(1))

    dose_table <- data.frame(
        group = groups[keep],
        compound = vapply(parsed[keep], `[[`, character(1), "compound"),
        dose_nM = vapply(parsed[keep], `[[`, numeric(1), "dose_nM"),
        stringsAsFactors = FALSE
    )

    dose_table

}

#===============================================================================
# Run 4PL Dose-Response Fits for Every Compound x Pathway
#===============================================================================

run_gsva_dose_response_fits <- function(config, min_doses = 3, outlier_threshold = 2.5, max_outlier_iterations = 2, min_remaining = 6,
                                         gsva_scores_path = NULL, output_subdir = "Dose_response",
                                         method_dir = "GSVA", file_prefix = "GSVA_KEGG") {

    message("Fitting 4-parameter log-logistic dose-response curves to pathway scores...")

    if (!requireNamespace("drc", quietly = TRUE)) {
        stop("Package 'drc' is required.")
    }

    if (is.null(gsva_scores_path)) {
        gsva_scores_path <- file.path(config$output_directory, "GSVA", "Objects", "gsva_kegg_scores.rds")
    }

    gsva_scores <- readRDS(gsva_scores_path)

    metadata <- read.csv(
        file.path(config$output_directory, "Metadata", "sample_metadata.csv"),
        stringsAsFactors = FALSE
    )
    rownames(metadata) <- metadata$sample

    dose_table <- build_compound_dose_table(metadata, config$reference_group)

    control_samples <- rownames(metadata)[metadata$group == config$reference_group]

    compounds <- sort(unique(dose_table$compound))

    pathways <- rownames(gsva_scores)

    message(sprintf(
        "Fitting %d compounds x %d pathways (%d total)...",
        length(compounds), length(pathways), length(compounds) * length(pathways)
    ))

    all_rows <- list()

    for (compound in compounds) {

        compound_doses <- dose_table[dose_table$compound == compound, ]

        if (length(unique(compound_doses$dose_nM)) < min_doses) {
            message("Skipping ", compound, ": fewer than ", min_doses, " doses.")
            next
        }

        compound_samples <- rownames(metadata)[metadata$group %in% compound_doses$group]

        sample_dose <- stats::setNames(
            c(rep(0, length(control_samples)), compound_doses$dose_nM[match(metadata[compound_samples, "group"], compound_doses$group)]),
            c(control_samples, compound_samples)
        )

        fit_samples <- names(sample_dose)
        fit_samples <- intersect(fit_samples, colnames(gsva_scores))

        for (pathway in pathways) {

            fit_df <- data.frame(
                dose_nM = sample_dose[fit_samples],
                score = gsva_scores[pathway, fit_samples],
                stringsAsFactors = FALSE
            )

            fit_result <- fit_one_dose_response(
                fit_df, outlier_threshold = outlier_threshold,
                max_outlier_iterations = max_outlier_iterations, min_remaining = min_remaining
            )

            if (is.null(fit_result)) {
                all_rows[[length(all_rows) + 1]] <- data.frame(
                    compound = compound, pathway = pathway,
                    hill_slope = NA_real_, hill_slope_se = NA_real_,
                    bottom = NA_real_, bottom_se = NA_real_,
                    top = NA_real_, top_se = NA_real_,
                    ec50 = NA_real_, ec50_se = NA_real_,
                    r_squared = NA_real_, converged = FALSE, n_samples = nrow(fit_df),
                    n_outliers_removed = NA_integer_,
                    stringsAsFactors = FALSE
                )
            } else {
                all_rows[[length(all_rows) + 1]] <- cbind(
                    data.frame(compound = compound, pathway = pathway, stringsAsFactors = FALSE),
                    fit_result
                )
            }

        }

        message(sprintf("  %s: done", compound))

    }

    fit_table <- do.call(rbind, all_rows)
    rownames(fit_table) <- NULL

    fit_table <- test_hill_slope_against_one(fit_table)
    fit_table <- test_dynamic_range(fit_table)

    table_dir <- file.path(config$output_directory, method_dir, output_subdir)
    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

    save_csv(
        fit_table,
        file.path(table_dir, paste0(file_prefix, "_4PL_dose_response_fits.csv")),
        row.names = FALSE
    )

    hill_slope_not_sig_diff <- fit_table[!is.na(fit_table$p_hill_slope_eq1) & fit_table$p_hill_slope_eq1 >= config$alpha, ]

    save_csv(
        hill_slope_not_sig_diff,
        file.path(table_dir, paste0(file_prefix, "_4PL_hill_slope_not_sig_diff_from_1.csv")),
        row.names = FALSE
    )

    n_converged <- sum(fit_table$converged, na.rm = TRUE)
    n_testable <- sum(!is.na(fit_table$p_hill_slope_eq1))

    message(sprintf(
        "4PL dose-response fitting complete: %d / %d fits converged.",
        n_converged, nrow(fit_table)
    ))

    message(sprintf(
        "Hill slope not significantly different from 1 (p >= %.2f): %d / %d testable fits.",
        config$alpha, nrow(hill_slope_not_sig_diff), n_testable
    ))

    quality_filtered <- filter_quality_dose_response_fits(fit_table, alpha = config$alpha)

    save_csv(
        quality_filtered,
        file.path(table_dir, paste0(file_prefix, "_4PL_quality_filtered.csv")),
        row.names = FALSE
    )

    message(sprintf(
        "Quality-filtered fits (|hill_slope| in [0.5, 3.0], significant dynamic range, ec50_se <= 0.5, top_se <= 0.5): %d / %d fits.",
        nrow(quality_filtered), n_converged
    ))

    list(
        fit_table = fit_table, dose_table = dose_table,
        hill_slope_not_sig_diff = hill_slope_not_sig_diff,
        quality_filtered = quality_filtered
    )

}

#===============================================================================
# Test Each Fit's Hill Slope Against H0: hill_slope = 1
#===============================================================================
#
# Two-sided Wald test using each fit's own SE (df = n_samples - 4, for
# the 4 estimated LL.4 parameters). Fits with a missing or zero SE
# (unreliable Hessian) are left untestable (NA) rather than silently
# counted as "not different" -- a missing SE is not evidence the slope
# equals 1, just evidence the test can't be run. Note that a very
# large SE can also clear this bar by sheer imprecision rather than a
# truly flat (slope ~ 1) curve; r_squared and hill_slope_se are both
# worth checking alongside p_hill_slope_eq1 before treating a fit as a
# confidently "classic Hill slope" curve.
#===============================================================================

test_hill_slope_against_one <- function(fit_table) {

    testable <- fit_table$converged & !is.na(fit_table$hill_slope_se) & fit_table$hill_slope_se > 0

    fit_table$df_hill_slope_test <- NA_real_
    fit_table$t_stat_hill_slope_eq1 <- NA_real_
    fit_table$p_hill_slope_eq1 <- NA_real_

    fit_table$df_hill_slope_test[testable] <- fit_table$n_samples[testable] - 4
    fit_table$t_stat_hill_slope_eq1[testable] <- (fit_table$hill_slope[testable] - 1) / fit_table$hill_slope_se[testable]
    fit_table$p_hill_slope_eq1[testable] <- 2 * stats::pt(
        -abs(fit_table$t_stat_hill_slope_eq1[testable]),
        df = fit_table$df_hill_slope_test[testable]
    )

    fit_table

}

#===============================================================================
# Test Each Fit's Dynamic Range (bottom vs. top significantly different)
#===============================================================================
#
# Two-sided Wald test of H0: top - bottom = 0, using the combined SE of
# the two asymptotes (independence assumed, same as the ligand bias
# error propagation elsewhere in this pipeline). A curve with a small
# or non-significant bottom/top gap is just fitting noise around a
# flat line, regardless of what hill_slope comes out to.
#===============================================================================

test_dynamic_range <- function(fit_table) {

    testable <- fit_table$converged &
        !is.na(fit_table$bottom_se) & !is.na(fit_table$top_se) &
        (fit_table$bottom_se > 0 | fit_table$top_se > 0)

    fit_table$dynamic_range <- NA_real_
    fit_table$t_stat_dynamic_range <- NA_real_
    fit_table$p_dynamic_range <- NA_real_

    fit_table$dynamic_range[testable] <- fit_table$top[testable] - fit_table$bottom[testable]

    combined_se <- sqrt(fit_table$bottom_se[testable]^2 + fit_table$top_se[testable]^2)

    fit_table$t_stat_dynamic_range[testable] <- fit_table$dynamic_range[testable] / combined_se
    fit_table$p_dynamic_range[testable] <- 2 * stats::pt(
        -abs(fit_table$t_stat_dynamic_range[testable]),
        df = fit_table$n_samples[testable] - 4
    )

    fit_table

}

#===============================================================================
# Filter to High-Quality Dose-Response Fits
#===============================================================================
#
# Keeps fits that are: (1) a biologically plausible, not-too-shallow
# and not-too-steep Hill slope (|hill_slope| in [0.5, 3.0] -- a looser
# bar than "not significantly different from 1", chosen as an absolute
# window rather than a significance test so it isn't fooled by a huge
# hill_slope_se); (2) a significant bottom/top gap (real dynamic
# range, not noise around a flat line); and (3) precisely estimated
# (ec50_se <= 0.5 and top_se <= 0.5) -- directly addressing the
# earlier observation that some "not significantly different from 1"
# fits only cleared that bar because of a huge standard error, not a
# genuinely classic-shaped curve.
#===============================================================================

filter_quality_dose_response_fits <- function(fit_table, alpha = 0.05, hill_slope_range = c(0.5, 3.0), max_ec50_se = 0.5, max_top_se = 0.5) {

    keep <- fit_table$converged &
        !is.na(fit_table$hill_slope) &
        abs(fit_table$hill_slope) >= hill_slope_range[1] &
        abs(fit_table$hill_slope) <= hill_slope_range[2] &
        !is.na(fit_table$p_dynamic_range) & fit_table$p_dynamic_range < alpha &
        !is.na(fit_table$ec50_se) & fit_table$ec50_se <= max_ec50_se &
        !is.na(fit_table$top_se) & fit_table$top_se <= max_top_se

    fit_table[keep, ]

}

#===============================================================================
# Build Per-Sample (dose, score) Data for One Compound x Pathway Fit
#===============================================================================

build_dose_response_sample_data <- function(compound, pathway, gsva_scores, metadata, dose_table, control_samples) {

    compound_doses <- dose_table[dose_table$compound == compound, ]
    compound_samples <- rownames(metadata)[metadata$group %in% compound_doses$group]

    sample_dose <- stats::setNames(
        c(rep(0, length(control_samples)),
          compound_doses$dose_nM[match(metadata[compound_samples, "group"], compound_doses$group)]),
        c(control_samples, compound_samples)
    )

    fit_samples <- intersect(names(sample_dose), colnames(gsva_scores))

    data.frame(
        compound = compound, pathway = pathway,
        dose_nM = sample_dose[fit_samples],
        score = gsva_scores[pathway, fit_samples],
        stringsAsFactors = FALSE
    )

}

#===============================================================================
# Plot Dose-Response Curve Grid for the Top-N Quality-Filtered Fits
#===============================================================================
#
# Faceted grid of (compound, pathway) fits ranked by r_squared, each
# panel showing the per-sample GSVA scores (dose = 0 is pooled
# Control) and the analytic 4PL curve evaluated from the saved
# parameter estimates -- no refitting, just plugging hill_slope /
# bottom / top / ec50 into the LL.4 formula over a log-spaced dose
# grid.
#===============================================================================

plot_top_quality_dose_response_fits <- function(config, quality_filtered, top_n = 20, figure_width = 18, figure_height = 12, figure_dpi = 600,
                                                 file_prefix = "GSVA_4PL_top_quality_filtered_fits", title = NULL,
                                                 gsva_scores_path = NULL, output_subdir = "Dose_response", method_dir = "GSVA") {

    if (is.null(gsva_scores_path)) {
        gsva_scores_path <- file.path(config$output_directory, "GSVA", "Objects", "gsva_kegg_scores.rds")
    }

    gsva_scores <- readRDS(gsva_scores_path)

    metadata <- read.csv(
        file.path(config$output_directory, "Metadata", "sample_metadata.csv"),
        stringsAsFactors = FALSE
    )
    rownames(metadata) <- metadata$sample

    dose_table <- build_compound_dose_table(metadata, config$reference_group)
    control_samples <- rownames(metadata)[metadata$group == config$reference_group]

    top_hits <- quality_filtered[order(-quality_filtered$r_squared), ]
    top_hits <- head(top_hits, top_n)
    top_hits$rank <- seq_len(nrow(top_hits))

    point_rows <- vector("list", nrow(top_hits))
    curve_rows <- vector("list", nrow(top_hits))

    for (i in seq_len(nrow(top_hits))) {

        compound <- top_hits$compound[i]
        pathway <- top_hits$pathway[i]

        sample_data <- build_dose_response_sample_data(compound, pathway, gsva_scores, metadata, dose_table, control_samples)
        sample_data$rank <- top_hits$rank[i]
        point_rows[[i]] <- sample_data

        hill_slope <- top_hits$hill_slope[i]
        bottom <- top_hits$bottom[i]
        top <- top_hits$top[i]
        ec50 <- top_hits$ec50[i]

        nonzero_doses <- sample_data$dose_nM[sample_data$dose_nM > 0]
        dose_seq <- c(0, 10^seq(log10(min(nonzero_doses)), log10(max(nonzero_doses)), length.out = 200))
        pred <- bottom + (top - bottom) / (1 + (dose_seq / ec50)^hill_slope)

        curve_rows[[i]] <- data.frame(
            compound = compound, pathway = pathway, rank = top_hits$rank[i],
            dose_nM = dose_seq, score = pred,
            stringsAsFactors = FALSE
        )

    }

    point_data <- do.call(rbind, point_rows)
    curve_data <- do.call(rbind, curve_rows)

    facet_label <- stats::setNames(
        sprintf("%02d. %s\n%s (R2=%.2f)", top_hits$rank, top_hits$compound, top_hits$pathway, top_hits$r_squared),
        top_hits$rank
    )

    point_data$facet_label <- facet_label[as.character(point_data$rank)]
    curve_data$facet_label <- facet_label[as.character(curve_data$rank)]

    point_data$facet_label <- factor(point_data$facet_label, levels = facet_label[as.character(sort(top_hits$rank))])
    curve_data$facet_label <- factor(curve_data$facet_label, levels = facet_label[as.character(sort(top_hits$rank))])

    point_data$dose_label_x <- ifelse(point_data$dose_nM == 0, min(point_data$dose_nM[point_data$dose_nM > 0]) / 10, point_data$dose_nM)
    curve_data$dose_label_x <- ifelse(curve_data$dose_nM == 0, min(curve_data$dose_nM[curve_data$dose_nM > 0]) / 10, curve_data$dose_nM)

    n_col <- min(5, top_n)

    plot <- ggplot2::ggplot() +
        ggplot2::geom_point(data = point_data, ggplot2::aes(x = dose_label_x, y = score), alpha = 0.5, size = 1.2, color = "#1b9e77") +
        ggplot2::geom_line(data = curve_data, ggplot2::aes(x = dose_label_x, y = score), color = "#d95f02", linewidth = 0.8) +
        ggplot2::scale_x_log10() +
        ggplot2::facet_wrap(~facet_label, scales = "free", ncol = n_col) +
        ggplot2::labs(
            title = if (is.null(title)) sprintf("Top %d Quality-Filtered 4PL Dose-Response Fits (GSVA KEGG Pathway Scores)", nrow(top_hits)) else title,
            subtitle = "Points = per-sample GSVA scores (dose=0 is pooled Control); line = fitted 4PL curve",
            x = "Dose (nM, log scale)", y = "GSVA score"
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
            plot.title = ggplot2::element_text(size = 14),
            strip.text = ggplot2::element_text(size = 7)
        )

    figure_dir <- file.path(config$output_directory, method_dir, output_subdir)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    n_row <- ceiling(nrow(top_hits) / n_col)

    # figure_height/figure_width are tuned for a full 5-col x 4-row (top_n =
    # 20) grid; a title/subtitle/axis-label overhead doesn't shrink with
    # fewer rows, so scaling height by n_row alone (as a naive fraction of
    # the tuned default) squashes small grids -- a fixed overhead plus a
    # per-row/per-column term keeps panels a sane aspect ratio regardless
    # of how many fits are being plotted.
    plot_width <- 1 + (figure_width - 1) * n_col / 5
    plot_height <- 1.5 + (figure_height - 1.5) * n_row / 4

    if (isTRUE(config$save_png)) {
        ggplot2::ggsave(
            file.path(figure_dir, paste0(file_prefix, ".png")),
            plot = plot, width = plot_width, height = plot_height, dpi = figure_dpi, limitsize = FALSE
        )
    }

    if (isTRUE(config$save_pdf)) {
        ggplot2::ggsave(
            file.path(figure_dir, paste0(file_prefix, ".pdf")),
            plot = plot, width = plot_width, height = plot_height, limitsize = FALSE
        )
    }

    plot

}
