###############################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.by-ownership.R ##
### SUMMED-GAP EFFECTS BY WDPA OWNERSHIP TYPE                               ##
###############################################################################
#
# Purpose: Report the shared summed-gap estimand (pascm_summed_gap() in the
#          config) within each WDPA ownership category containing at least 10
#          PAs of the good-pre-treatment-fit sample: the category's summed
#          post-designation gap as a percentage of its summed post-designation
#          augmented-synthetic outcome. Intervals are symmetric normal on a
#          matching-stratum block bootstrap of that ratio; the stratum is
#          country x biome, with the pipeline's administrative subdivision
#          inside large countries. They condition on the fitted aSCM weights.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.
#            by-ownership.csv
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.twfe.
#            by-ownership.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(fixest)
  library(ggplot2)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  N_THREADS <- 10L
  Z_95      <- qnorm(0.975)
  SEED      <- 20260728L
  BOOT      <- 1000L

  REQUIRE_PRE_VAR <- TRUE
  MAX_NRMSE       <- 1
  MIN_N_PA_GROUP  <- 10L
  FIG_HEIGHT_CM   <- 10.5

  paths$pascm_g <- file.path(
    paths$store_dir, "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  paths$own_csv <- file.path(
    paths$results_dir,
    paste0("paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.",
           "by-ownership.csv"))
  paths$own_fig <- file.path(
    paths$figures_dir,
    paste0("fig.pascm.pseudopanel.settlement.growth.twfe.",
           "by-ownership.pdf"))

  setFixest_nthreads(N_THREADS)
  dir.create(paths$figures_dir, recursive = TRUE, showWarnings = FALSE)
}

#################################
### PA gap panel and main sample
#################################
{
  cat("=== Group-wise aSCM gap regressions by WDPA ownership type ===\n")
  t1 <- proc.time()

  if (!file.exists(paths$pascm_g)) {
    stop("Pair panel not found: ", paths$pascm_g,
         "\n  Run code/paurban.data.pascm.pseudopanel.settlement.growth.R first.")
  }
  pascm_require_wdpa_cols(paths$pascm_g, pascm_wdpa_ownership_cols)
  pan <- read_fst(
    paths$pascm_g,
    columns = c(
      "unit_id", "arm", "pair_id", "year", "k", "treat_post", "y",
      "gid_0", "stratum_id", "own_type", "own_type_lookup_md5",
      "flat_pre", "sd_pre",
      "nrmse_ascm", "gap_ascm", "gap_scm", "n_cells", "no_growth",
      "fit_run_id", "sample", "spec", "pair_spec", countryvar_interface_names
    )
  )

  invisible(pascm_settlement_growth_pa_arm(pan))

  provenance_fields <- c(
    "fit_run_id", "sample", "spec", "pair_spec", "own_type_lookup_md5")
  provenance_n <- vapply(pan[provenance_fields], function(z) {
    length(unique(z))
  }, integer(1))
  if (any(provenance_n != 1L)) {
    stop("The pair panel carries more than one value for: ",
         paste(provenance_fields[provenance_n != 1L], collapse = ", "), ".")
  }
  FIT_RUN_ID <- unique(pan$fit_run_id)
  SAMPLE_LABEL <- unique(pan$sample)
  SPEC_LABEL <- unique(pan$spec)
  PAIR_LABEL <- unique(pan$pair_spec)
  OWN_TYPE_LOOKUP_MD5 <- unique(pan$own_type_lookup_md5)

  if (anyNA(pan[c("unit_id", "arm", "pair_id", "year", "k", "treat_post",
                  "y", "gid_0", "stratum_id", "own_type", "flat_pre", "sd_pre",
                  "n_cells")])) {
    stop("The pair panel carries NA in a key, outcome, diagnostic, or ownership field.")
  }
  if (anyDuplicated(pan[c("pair_id", "arm", "year")])) {
    stop("The pair panel is not unique on (pair_id, arm, year).")
  }
  if (any(pan$treat_post != as.integer(pan$arm == 1L & pan$k >= 0L))) {
    stop("treat_post disagrees with arm and event time.")
  }
  if (any(!is.finite(pan$n_cells)) || any(pan$n_cells <= 0) ||
      any(abs(pan$n_cells - round(pan$n_cells)) > 1e-8)) {
    stop("n_cells must be positive, finite, and integer-valued.")
  }
  if (!setequal(unique(pan$own_type), wdpa_ownership_levels)) {
    stop("Pair-panel ownership levels differ from the eight-category WDPA contract.")
  }

  u <- pan[!duplicated(pan$pair_id),
           c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm", "own_type",
             "stratum_id", "n_cells")]
  pair_i <- match(pan$pair_id, u$pair_id)
  if (any(pan$own_type != u$own_type[pair_i])) {
    stop("Ownership type varies within pair_id.")
  }
  if (any(pan$stratum_id != u$stratum_id[pair_i])) {
    stop("Matching stratum varies within pair_id.")
  }
  if (any(pan$n_cells != u$n_cells[pair_i])) {
    stop("n_cells varies within pair_id or between observed and synthetic arms.")
  }

  scr <- papanel_pre_fit_screen(
    u, max_nrmse = MAX_NRMSE, require_pre_var = REQUIRE_PRE_VAR)
  if (!identical(scr$flat, u$flat_pre == 1L)) {
    stop("The pre-fit helper and stored flat_pre indicator disagree.")
  }
  keep <- u$pair_id[scr$keep]
  main <- pan[pan$pair_id %in% keep & pan$arm == 1L, ]
  main_syn <- pan[pan$pair_id %in% keep & pan$arm == 0L, ]
  if (any(!is.finite(main$gap_ascm))) {
    stop("The raw augmented-SCM ownership gap is not finite.")
  }

  n_year <- length(unique(main$year))
  n_pa <- length(unique(main$pair_id))
  if (nrow(main) != n_pa * n_year ||
      nrow(main_syn) != nrow(main) ||
      anyDuplicated(main[c("pair_id", "year")]) ||
      anyDuplicated(main_syn[c("pair_id", "year")])) {
    stop("The screened PA-arm sample is not a rectangular PA-year panel.")
  }
  syn_i <- match(paste(main$pair_id, main$year),
                 paste(main_syn$pair_id, main_syn$year))
  if (anyNA(syn_i) ||
      any(abs(main$y - main$gap_ascm - main_syn$y[syn_i]) > 1e-8)) {
    stop("The synthetic arm does not reconstruct the PA-arm augmented-SCM gap.")
  }
  cat(sprintf(paste0("  main sample: %s PAs x %d years = %s PA-year rows, ",
                     "%s countries\n"),
              fmt_n(n_pa), n_year, fmt_n(nrow(main)),
              fmt_n(length(unique(main$gid_0)))))
  cat(sprintf("  ownership lookup: %s (%s)\n",
              OWN_TYPE_LOOKUP_MD5, elapsed_min(t1)))
}

#################################
### group-wise gap regressions ##
#################################
{
  cat("\n=== Summed-gap effects within ownership groups ===\n")
  t2 <- proc.time()

  pa_group <- main[!duplicated(main$pair_id), c("pair_id", "own_type")]
  pa_support <- table(factor(
    pa_group$own_type, levels = wdpa_ownership_levels))
  eligible_groups <- wdpa_ownership_levels[
    as.integer(pa_support) >= MIN_N_PA_GROUP]
  excluded_groups <- wdpa_ownership_levels[
    as.integer(pa_support) < MIN_N_PA_GROUP]
  if (!length(eligible_groups)) {
    stop("No ownership category meets the minimum PA-support rule.")
  }
  excluded_label <- if (length(excluded_groups)) {
    paste(sprintf(
      "%s (%s PAs)", excluded_groups,
      fmt_n(as.integer(pa_support[excluded_groups]))), collapse = "; ")
  } else {
    "none"
  }
  cat(sprintf("  support rule: estimate categories with >= %d PAs\n",
              MIN_N_PA_GROUP))
  cat(sprintf("  excluded before estimation: %s\n", excluded_label))

  fit_group <- function(own) {
    d <- main[main$own_type == own, ]
    d_syn <- main_syn[main_syn$own_type == own, ]
    n_pa_i <- length(unique(d$pair_id))
    n_country_i <- length(unique(d$gid_0))
    n_strata_i <- length(unique(d$stratum_id))
    if (n_pa_i == 0L || nrow(d) != n_pa_i * n_year ||
        nrow(d_syn) != nrow(d)) {
      stop(own, " has no PAs or is not rectangular over the main year frame.")
    }
    if (!setequal(unique(d$treat_post), c(0L, 1L))) {
      stop(own, " does not contain both pre- and post-designation observations.")
    }

    # The shared summed-gap estimand: this group's summed post-designation gap
    # over its summed post-designation counterfactual, strata as blocks.
    sg <- pascm_summed_gap(d$gap_ascm, d$y - d$gap_ascm, d$k >= 0L,
                           d$stratum_id, boot = BOOT, z = Z_95)
    if (!is.finite(sg$cf_total_m2) || sg$cf_total_m2 <= 0) {
      stop(own, " has a non-positive summed post-designation counterfactual.")
    }
    estimate  <- sg$share_pct
    std_error <- sg$share_se_pct
    mean_pre  <- mean(d$gap_ascm[d$treat_post == 0L])
    mean_post <- mean(d$gap_ascm[d$treat_post == 1L])

    data.frame(
      own_type = own,
      estimate = estimate,
      std_error = std_error,
      statistic = estimate / std_error,
      p_value = 2 * pnorm(-abs(estimate / std_error)),
      ci_low = estimate - Z_95 * std_error,
      ci_high = estimate + Z_95 * std_error,
      estimate_raw_m2 = sg$total_m2,
      std_error_raw_m2 = sg$total_se_m2,
      ci_low_raw_m2 = sg$total_ci_low_m2,
      ci_high_raw_m2 = sg$total_ci_high_m2,
      counterfactual_post_total_m2 = sg$cf_total_m2,
      pre_designation_share_pct = sg$pre_share_pct,
      pre_designation_share_se_pct = sg$pre_share_se_pct,
      mean_pre_gap = mean_pre,
      mean_post_gap = mean_post,
      n_obs = nrow(d),
      n_pre_obs = sum(d$treat_post == 0L),
      n_post_obs = sum(d$treat_post == 1L),
      n_pa = n_pa_i,
      n_countries = n_country_i,
      n_strata = n_strata_i,
      few_strata = n_strata_i < 30L,
      minimum_pa_support = MIN_N_PA_GROUP,
      excluded_below_support = excluded_label,
      sample = SAMPLE_LABEL,
      outcome = paste0(
        "raw annual observed-minus-augmented-synthetic settlement-growth gap"),
      unit = "percent of the group's summed post-designation augmented-synthetic outcome",
      raw_unit = "m2, summed over the group's post-designation PA-years",
      normalization = paste0(
        "100 * summed post-designation gap / summed post-designation ",
        "augmented-synthetic settlement growth"),
      specification = "pascm_summed_gap(); no regression",
      estimand = "summed post-designation gap as a share of the summed counterfactual",
      uncertainty = paste0(
        "matching-stratum block bootstrap (", BOOT, " replicates, seed ", SEED,
        ") of the ratio; symmetric normal 95% CI; stratum is country x biome ",
        "with large-country administrative subdivision; fitted SCM weights ",
        "treated as fixed"),
      scm_spec = SPEC_LABEL,
      pair_spec = PAIR_LABEL,
      fit_run_id = FIT_RUN_ID,
      own_type_lookup_md5 = OWN_TYPE_LOOKUP_MD5,
      stringsAsFactors = FALSE
    )
  }

  set.seed(SEED)
  out <- do.call(rbind, lapply(eligible_groups, fit_group))
  row.names(out) <- NULL
  numeric_fields <- c(
    "estimate", "std_error", "statistic", "p_value", "ci_low", "ci_high",
    "estimate_raw_m2", "std_error_raw_m2", "ci_low_raw_m2",
    "ci_high_raw_m2", "counterfactual_post_total_m2",
    "pre_designation_share_pct", "mean_pre_gap", "mean_post_gap")
  estimated_main <- main[main$own_type %in% eligible_groups, ]
  if (nrow(out) != length(eligible_groups) ||
      sum(out$n_pa) != length(unique(estimated_main$pair_id)) ||
      sum(out$n_obs) != nrow(estimated_main) ||
      any(out$n_pa < MIN_N_PA_GROUP) ||
      any(!is.finite(unlist(out[numeric_fields]))) ||
      any(out$std_error <= 0) ||
      any(abs((out$estimate - out$ci_low) -
              (out$ci_high - out$estimate)) > 1e-8)) {
    stop("Ownership estimates failed their support, value, or symmetric-CI contract.")
  }

  for (i in seq_len(nrow(out))) {
    country_word <- if (out$n_countries[i] == 1L) "country" else "countries"
    cat(sprintf(paste0("  %-26s %9.2f%% (stratum-bootstrap se %7.2f), ",
                       "95%% CI [%0.2f, %0.2f]; counterfactual %0.0f m2; ",
                       "%s PAs / %s strata / %s %s\n"),
                out$own_type[i], out$estimate[i], out$std_error[i],
                out$ci_low[i], out$ci_high[i], out$counterfactual_post_total_m2[i],
                fmt_n(out$n_pa[i]), fmt_n(out$n_strata[i]),
                fmt_n(out$n_countries[i]), country_word))
  }
  cat(sprintf("  %d estimated groups contain %s of %s PAs (%s)\n",
              nrow(out), fmt_n(sum(out$n_pa)), fmt_n(n_pa), elapsed_min(t2)))
}

#################################
### outputs #####################
#################################
{
  # adjusted for the number of ownership types (one family)
  out <- cbind(out, pascm_bh_family(out$estimate, out$std_error, out$p_value))
  write.csv(out, paths$own_csv, row.names = FALSE)
  cat(sprintf("\n  Wrote %s (%d rows)\n", paths$own_csv, nrow(out)))

  plot_out <- out[order(out$estimate), ]
  plot_out$axis_label <- sprintf(
    "%s  (%s PAs)", plot_out$own_type,
    format(plot_out$n_pa, big.mark = ",", scientific = FALSE, trim = TRUE)
  )
  plot_out$axis_label <- factor(
    plot_out$axis_label, levels = rev(plot_out$axis_label))
  plot_out$significance_level <- ifelse(
    plot_out$p_value < 0.05, "p < 0.05",
    ifelse(plot_out$p_value < 0.10, "p < 0.10", "p >= 0.10")
  )
  plot_out$significance_level <- factor(
    plot_out$significance_level,
    levels = c("p >= 0.10", "p < 0.10", "p < 0.05")
  )

  p <- ggplot(plot_out, aes(x = estimate, y = axis_label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45",
               linewidth = 0.45) +
    # thin: interval adjusted for multiple comparisons; thick: 95% interval; no shading
    geom_segment(
      data = function(z) z[is.finite(z$ci_low_bh), , drop = FALSE],
      aes(x = ci_low_bh, xend = ci_high_bh, yend = axis_label,
          linewidth = "Adjusted for multiple comparisons", colour = "Adjusted for multiple comparisons")
    ) +
    geom_segment(
      aes(x = ci_low, xend = ci_high, yend = axis_label,
          linewidth = "95% confidence interval", colour = "95% confidence interval")
    ) +
    geom_point(fill = "black", colour = "black", size = 2.3, shape = 21L) +
    scale_linewidth_manual(values = c("95% confidence interval" = 0.85, "Adjusted for multiple comparisons" = 0.3)) +
    scale_colour_manual(values = c("95% confidence interval" = "grey20", "Adjusted for multiple comparisons" = "grey50")) +
    scale_x_continuous(
      breaks = c(-100, -75, -50, -25, 0, 25, 50, 75, 100, 200),
      labels = function(x) paste0(
        format(x, big.mark = ",", scientific = FALSE, trim = TRUE), "%"),
      expand = expansion(mult = c(0.05, 0.04))
    ) +
    labs(
      x = "Change in settlement growth after designation (%)",
      y = NULL,
      linewidth = NULL, colour = NULL
    ) +
    guides(
      linewidth = guide_legend(direction = "horizontal"),
      colour = guide_legend(direction = "horizontal")
    ) +
    theme_minimal(base_size = 9.5) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.35),
      axis.text.y = element_text(colour = "black", hjust = 1),
      axis.text.x = element_text(colour = "black"),
      axis.title.x = element_text(margin = margin(t = 8)),
      legend.position = "bottom",
      legend.justification = "center",
      legend.box.just = "center",
      legend.title = element_text(size = 8.5),
      legend.text = element_text(size = 8.5),
      legend.margin = margin(0, 0, 2, 0),
      plot.margin = margin(5.5, 8, 5.5, 5.5)
    )

  ggsave(paths$own_fig, plot = p, units = "cm", width = FIG_WIDTH_CM,
         height = FIG_HEIGHT_CM, device = FIG_DEVICE)
  cat(sprintf("  Wrote %s\n", paths$own_fig))
}

cat(sprintf("\n=== Ownership-group gap regressions complete (%s) ===\n",
            elapsed_min(t_start)))
cat("Table:  ", paths$own_csv, "\n", sep = "")
cat("Figure: ", paths$own_fig, "\n", sep = "")
