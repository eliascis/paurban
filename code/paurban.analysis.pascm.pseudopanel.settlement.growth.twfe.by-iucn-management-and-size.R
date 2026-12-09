###############################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.by-iucn-       ###
### management-and-size.R                                                    ###
### SUMMED-GAP EFFECTS BY IUCN CATEGORY AND PA SIZE CLASS                    ###
###############################################################################
#
# Purpose: Report the shared summed-gap estimand (pascm_summed_gap() in the
#          config) for the full good-pre-treatment-fit sample, the IUCN
#          management categories and the PA size classes used in pathreat: each
#          group's summed post-designation gap as a percentage of its summed
#          post-designation augmented-synthetic outcome, with Figure 4's display
#          convention. Intervals are symmetric normal on a matching-stratum
#          block bootstrap of that ratio and condition on the fitted aSCM
#          weights. The "Overall" row is the pooled headline with strata, not
#          countries, as blocks.
#
#          These are stratified estimates, not tests that they are equal across
#          categories, and they do not identify a causal effect of management
#          category or PA size.
#
#          The historical `twfe` basename is retained for path compatibility.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.
#            by-iucn-management-and-size.csv
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.twfe.
#            by-iucn-management-and-size.pdf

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
  N_THREADS       <- 10L
  Z_95            <- qnorm(0.975)
  SEED            <- 20260728L
  BOOT            <- 1000L
  REQUIRE_PRE_VAR <- TRUE
  MAX_NRMSE       <- 1
  MIN_N_PA_GROUP  <- 10L
  FIG_HEIGHT_CM   <- 11.5

  paths$pascm_g <- file.path(
    paths$store_dir, "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  paths$het_csv <- file.path(
    paths$results_dir,
    paste0("paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.",
           "by-iucn-management-and-size.csv"))
  paths$het_fig <- file.path(
    paths$figures_dir,
    paste0("fig.pascm.pseudopanel.settlement.growth.twfe.",
           "by-iucn-management-and-size.pdf"))

  setFixest_nthreads(N_THREADS)
  dir.create(paths$figures_dir, recursive = TRUE, showWarnings = FALSE)

  group_def <- data.frame(
    dimension = c(
      "Overall",
      rep("IUCN management category", 3L),
      rep("PA size class", 4L)
    ),
    level_key = c(
      "overall",
      "Strict protection", "Less strict", "Not Reported",
      "class 1", "class 2", "class 3", "class 4"
    ),
    label = c(
      "Overall",
      "Strict protection (Ia-IV)", "Multi-use (V-VI)", "Not reported",
      "Size <10 km²", "Size 10 to <500 km²", "Size 500 to <2,000 km²",
      "Size ≥2,000 km²"
    ),
    plot_rank = c(9, 7, 6, 5, 3, 2, 1, 0),
    stringsAsFactors = FALSE
  )

  expected_iucn <- group_def$level_key[
    group_def$dimension == "IUCN management category"]
  expected_size <- group_def$level_key[
    group_def$dimension == "PA size class"]
}

#################################
### PA gap panel and main sample
#################################
{
  cat("=== Figure-4-style gap regressions by IUCN category and PA size ===\n")
  t1 <- proc.time()

  if (!file.exists(paths$pascm_g)) {
    stop("Pair panel not found: ", paths$pascm_g,
         "\n  Run code/paurban.data.pascm.pseudopanel.settlement.growth.R first.")
  }

  pascm_require_wdpa_cols(paths$pascm_g, c("iucn_class", "size", "size_class"))
  pan <- read_fst(
    paths$pascm_g,
    columns = pascm_optional_ownership_cols(paths$pascm_g, c(
      "unit_id", "arm", "pair_id", "year", "k", "treat_post", "y",
      "gid_0", "stratum_id", "iucn_class", "size", "size_class",
      "own_type", "own_type_lookup_md5", "flat_pre", "sd_pre",
      "nrmse_ascm", "gap_ascm", "gap_scm", "n_cells", "no_growth",
      "fit_run_id", "sample", "spec", "pair_spec", countryvar_interface_names
    ))
  )

  invisible(pascm_settlement_growth_pa_arm(pan))

  provenance_fields <- c("fit_run_id", "sample", "spec", "pair_spec")
  provenance_n <- vapply(pan[provenance_fields], function(z) {
    length(unique(z))
  }, integer(1))
  if (any(provenance_n != 1L)) {
    stop("The pair panel carries more than one value for: ",
         paste(provenance_fields[provenance_n != 1L], collapse = ", "), ".")
  }
  FIT_RUN_ID  <- unique(pan$fit_run_id)
  SAMPLE_LABEL <- unique(pan$sample)
  SPEC_LABEL   <- unique(pan$spec)
  PAIR_LABEL   <- unique(pan$pair_spec)
  if (is.na(FIT_RUN_ID) || !nzchar(FIT_RUN_ID)) {
    stop("The pair panel has a missing or blank fit_run_id.")
  }

  required_complete <- c(
    "unit_id", "arm", "pair_id", "year", "k", "treat_post", "y",
    "gid_0", "stratum_id", "iucn_class", "size", "size_class",
    "flat_pre", "sd_pre", "n_cells"
  )
  if (anyNA(pan[required_complete])) {
    stop("The pair panel carries NA in a key, outcome, diagnostic, or PA category.")
  }
  if (anyDuplicated(pan[c("pair_id", "arm", "year")])) {
    stop("The pair panel is not unique on (pair_id, arm, year).")
  }
  if (sum(pan$arm == 1L) != sum(pan$arm == 0L)) {
    stop("The pair panel does not contain equally sized PA and synthetic arms.")
  }
  if (any(pan$treat_post != as.integer(pan$arm == 1L & pan$k >= 0L))) {
    stop("treat_post disagrees with arm and event time.")
  }
  if (any(!is.finite(pan$n_cells)) || any(pan$n_cells <= 0) ||
      any(abs(pan$n_cells - round(pan$n_cells)) > 1e-8)) {
    stop("n_cells must be positive, finite, and integer-valued.")
  }

  u <- pan[!duplicated(pan$pair_id),
           c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm", "gid_0",
             "stratum_id", "iucn_class", "size", "size_class", "n_cells")]
  pair_i <- match(pan$pair_id, u$pair_id)
  invariant <- c(
    "gid_0", "stratum_id", "iucn_class", "size", "size_class", "n_cells")
  bad_invariant <- vapply(invariant, function(v) {
    any(pan[[v]] != u[[v]][pair_i])
  }, logical(1))
  if (any(bad_invariant)) {
    stop("PA attributes vary within pair_id: ",
         paste(invariant[bad_invariant], collapse = ", "), ".")
  }

  got_iucn <- sort(unique(as.character(u$iucn_class)))
  got_size <- sort(unique(as.character(u$size_class)))
  if (!setequal(got_iucn, expected_iucn)) {
    stop("IUCN levels differ from the Pathreat-compatible contract: ",
         paste(got_iucn, collapse = ", "), ".")
  }
  if (!setequal(got_size, expected_size)) {
    stop("Size-class levels differ from the Pathreat-compatible contract: ",
         paste(got_size, collapse = ", "), ".")
  }
  bad_size <- (u$size_class == "class 1" & !(u$size < 10)) |
              (u$size_class == "class 2" & !(u$size >= 10 & u$size < 500)) |
              (u$size_class == "class 3" & !(u$size >= 500 & u$size < 2000)) |
              (u$size_class == "class 4" & !(u$size >= 2000))
  if (any(bad_size)) {
    stop("size_class disagrees with the <10, 10-<500, 500-<2000, >=2000 km2 bins.")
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
    stop("The raw augmented-SCM gap is not finite in the main sample.")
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
                     "%s countries / %s matching strata\n"),
              fmt_n(n_pa), n_year, fmt_n(nrow(main)),
              fmt_n(length(unique(main$gid_0))),
              fmt_n(length(unique(main$stratum_id)))))
  cat(sprintf("  fit_run_id: %s (%s)\n", FIT_RUN_ID, elapsed_min(t1)))
}

#################################
### group-wise gap regressions ##
#################################
{
  cat("\n=== Summed-gap effects within groups ===\n")
  t2 <- proc.time()

  fit_group <- function(i) {
    def <- group_def[i, ]
    if (def$dimension == "Overall") {
      d <- main
      d_syn <- main_syn
    } else if (def$dimension == "IUCN management category") {
      d <- main[main$iucn_class == def$level_key, ]
      d_syn <- main_syn[main_syn$iucn_class == def$level_key, ]
    } else {
      d <- main[main$size_class == def$level_key, ]
      d_syn <- main_syn[main_syn$size_class == def$level_key, ]
    }

    n_pa_i <- length(unique(d$pair_id))
    n_country_i <- length(unique(d$gid_0))
    n_strata_i <- length(unique(d$stratum_id))
    if (n_pa_i < MIN_N_PA_GROUP || n_strata_i < 2L ||
        nrow(d) != n_pa_i * n_year || nrow(d_syn) != nrow(d)) {
      stop(def$label, " fails PA support, stratum support, or rectangularity.")
    }
    if (!setequal(unique(d$treat_post), c(0L, 1L))) {
      stop(def$label, " does not contain both pre- and post-designation observations.")
    }

    sg <- pascm_summed_gap(d$gap_ascm, d$y - d$gap_ascm, d$k >= 0L,
                           d$stratum_id, boot = BOOT, z = Z_95)
    if (!is.finite(sg$cf_total_m2) || sg$cf_total_m2 <= 0) {
      stop(def$label, " has a non-positive summed post-designation counterfactual.")
    }
    estimate  <- sg$share_pct
    std_error <- sg$share_se_pct
    mean_pre  <- mean(d$gap_ascm[d$treat_post == 0L])
    mean_post <- mean(d$gap_ascm[d$treat_post == 1L])

    data.frame(
      dimension = def$dimension,
      level_key = def$level_key,
      label = def$label,
      plot_rank = def$plot_rank,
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
      stringsAsFactors = FALSE
    )
  }

  set.seed(SEED)
  out <- do.call(rbind, lapply(seq_len(nrow(group_def)), fit_group))
  row.names(out) <- NULL

  overall_n <- out$n_pa[out$dimension == "Overall"]
  for (g in c("IUCN management category", "PA size class")) {
    if (sum(out$n_pa[out$dimension == g]) != overall_n) {
      stop(g, " subgroup counts do not recombine to the overall main sample.")
    }
  }
  numeric_fields <- c(
    "estimate", "std_error", "statistic", "p_value", "ci_low", "ci_high",
    "estimate_raw_m2", "std_error_raw_m2", "ci_low_raw_m2",
    "ci_high_raw_m2", "counterfactual_post_total_m2",
    "pre_designation_share_pct", "mean_pre_gap", "mean_post_gap")
  if (nrow(out) != nrow(group_def) ||
      any(out$n_pa < MIN_N_PA_GROUP) ||
      any(out$n_strata < 2L) ||
      any(!is.finite(unlist(out[numeric_fields]))) ||
      any(out$std_error <= 0) ||
      any(abs((out$estimate - out$ci_low) -
              (out$ci_high - out$estimate)) > 1e-8)) {
    stop("IUCN-management and PA-size estimates failed their output contract.")
  }

  for (i in seq_len(nrow(out))) {
    cat(sprintf(paste0("  %-31s %8.2f%% (stratum-bootstrap se %7.2f), ",
                       "95%% CI [%0.2f, %0.2f]; counterfactual %0.0f m2; ",
                       "%s PAs / %s strata / %s countries\n"),
                out$label[i], out$estimate[i], out$std_error[i],
                out$ci_low[i], out$ci_high[i], out$counterfactual_post_total_m2[i],
                fmt_n(out$n_pa[i]), fmt_n(out$n_strata[i]),
                fmt_n(out$n_countries[i])))
  }
  cat(sprintf("  %d coefficients estimated with the Figure 4 specification (%s)\n",
              nrow(out), elapsed_min(t2)))
}

#################################
### outputs #####################
#################################
{
  # adjusted within each dimension: management categories and size classes are
  # two families; the overall estimate is a single estimate and is not adjusted
  bh <- data.frame(p_value_bh = rep(NA_real_, nrow(out)), ci_low_bh = NA_real_, ci_high_bh = NA_real_,
                   bh_family_size = NA_integer_, bh_n_significant = NA_integer_, bh_ci_level = NA_real_)
  for (dm in setdiff(unique(out$dimension), "Overall")) {
    i <- which(out$dimension == dm)
    bh[i, ] <- pascm_bh_family(out$estimate[i], out$std_error[i], out$p_value[i])
  }
  out <- cbind(out, bh)
  write.csv(out, paths$het_csv, row.names = FALSE)
  cat(sprintf("\n  Wrote %s (%d rows)\n", paths$het_csv, nrow(out)))

  plot_out <- out[order(out$plot_rank, decreasing = TRUE), ]
  plot_out$axis_label <- sprintf(
    "%s  (%s PAs)", plot_out$label,
    format(plot_out$n_pa, big.mark = ",", scientific = FALSE, trim = TRUE)
  )
  plot_out$significance_level <- ifelse(
    plot_out$p_value < 0.05, "p < 0.05",
    ifelse(plot_out$p_value < 0.10, "p < 0.10", "p >= 0.10")
  )
  plot_out$significance_level <- factor(
    plot_out$significance_level,
    levels = c("p >= 0.10", "p < 0.10", "p < 0.05")
  )

  p <- ggplot(plot_out, aes(x = estimate, y = plot_rank)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45",
               linewidth = 0.45) +
    # thin: interval adjusted for multiple comparisons; thick: 95% interval; no shading
    geom_segment(
      data = function(z) z[is.finite(z$ci_low_bh), , drop = FALSE],
      aes(x = ci_low_bh, xend = ci_high_bh, yend = plot_rank,
          linewidth = "Adjusted for multiple comparisons", colour = "Adjusted for multiple comparisons")
    ) +
    geom_segment(
      aes(x = ci_low, xend = ci_high, yend = plot_rank,
          linewidth = "95% confidence interval", colour = "95% confidence interval")
    ) +
    geom_point(fill = "black", colour = "black", size = 2.3, shape = 21L) +
    scale_linewidth_manual(values = c("95% confidence interval" = 0.85, "Adjusted for multiple comparisons" = 0.3)) +
    scale_colour_manual(values = c("95% confidence interval" = "grey20", "Adjusted for multiple comparisons" = "grey50")) +
    scale_y_continuous(
      breaks = plot_out$plot_rank,
      labels = plot_out$axis_label,
      expand = expansion(add = c(0.35, 0.35))
    ) +
    scale_x_continuous(
      breaks = scales::breaks_pretty(n = 7),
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

  ggsave(paths$het_fig, plot = p, units = "cm", width = FIG_WIDTH_CM,
         height = FIG_HEIGHT_CM, device = FIG_DEVICE)
  cat(sprintf("  Wrote %s\n", paths$het_fig))
}

cat(sprintf("\n=== IUCN-management and PA-size gap regressions complete (%s) ===\n",
            elapsed_min(t_start)))
cat("Table:  ", paths$het_csv, "\n", sep = "")
cat("Figure: ", paths$het_fig, "\n", sep = "")
