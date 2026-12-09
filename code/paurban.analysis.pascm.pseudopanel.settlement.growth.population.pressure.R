############################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.population.pressure.R
### SETTLEMENT-GROWTH EFFECT HETEROGENEITY BY SURROUNDING POPULATION ########
############################################################################
#
# Purpose: Heterogeneity of the settlement-growth effect by baseline population
#          around the focal PA (0--50 km outside-PA ring), as the shared
#          summed-gap estimand (pascm_summed_gap() in the config) within global
#          quintiles of surrounding population density: each quintile's summed
#          post-designation gap in km2, and as a percentage of its summed
#          post-designation augmented-synthetic outcome.
#
#          All five quintiles are evaluated on the same country block-bootstrap
#          draws, so a joint test that the five shares are equal and the Q5-Q1
#          contrast carry their dependence; visual bin comparisons do not stand
#          in for formal inference. A high-minus-low event path is retained as a
#          diagnostic. The producer and this consumer never refit an SCM or
#          rewrite the fitted-gap artifact.
#
# Input:   data/store/paurban.data.pa.population.pressure.fst + manifest
#          data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.population.pressure.csv
#          results/paurban.analysis.pascm.pseudopanel.settlement.growth.population.pressure.event.csv
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.population.pressure.pdf
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.population.pressure.event.pdf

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
  N_QUINTILES <- 5L
  MAIN_RING_KM <- 50L
  REQUIRE_PRE_VAR <- TRUE
  MAX_NRMSE <- 1
  POP_OFFSET <- 0.01
  BOOT_REPS <- 1000L
  BOOT_SEED <- 20260803L
  EVENT_WINDOW <- -10L:10L
  MATCH_TOL <- 1e-8
  EVENT_HIGH_COL <- "#D55E00"

  paths$pressure <- file.path(
    paths$store_dir, "paurban.data.pa.population.pressure.fst")
  paths$pressure_manifest <- artifact_manifest_path(paths$pressure)
  paths$pascm_g <- file.path(
    paths$store_dir, "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  paths$pressure_csv <- file.path(
    paths$results_dir,
    paste0("paurban.analysis.pascm.pseudopanel.settlement.growth.",
           "population.pressure.csv"))
  paths$event_csv <- file.path(
    paths$results_dir,
    paste0("paurban.analysis.pascm.pseudopanel.settlement.growth.",
           "population.pressure.event.csv"))
  paths$pressure_fig <- file.path(
    paths$figures_dir,
    paste0("fig.pascm.pseudopanel.settlement.growth.",
           "population.pressure.pdf"))
  paths$event_fig <- file.path(
    paths$figures_dir,
    paste0("fig.pascm.pseudopanel.settlement.growth.",
           "population.pressure.event.pdf"))

  setFixest_nthreads(N_THREADS)

  close_enough <- function(x, y, tol = MATCH_TOL) {
    isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = tol,
                     check.attributes = FALSE))
  }

  assert_no_collin <- function(m, tag) {
    if (length(m$collin.var)) {
      stop(sprintf("%s dropped collinear term(s): %s", tag,
                   paste(m$collin.var, collapse = ", ")))
    }
    invisible(0L)
  }

  significance <- function(p) {
    ifelse(p < 0.01, "***", ifelse(p < 0.05, "**",
                                    ifelse(p < 0.10, "*", "")))
  }

  fmt_density <- function(x) {
    if (x < 10) {
      format(round(x, 1), nsmall = 1, trim = TRUE)
    } else {
      format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)
    }
  }
}

#################################
### inputs + preferred sample ###
#################################
{
  cat("=== Settlement-growth heterogeneity by surrounding population ===\n")
  required <- c(paths$pressure, paths$pressure_manifest, paths$pascm_g)
  missing <- required[!file.exists(required)]
  if (length(missing)) {
    stop("Missing input(s):\n  ", paste(missing, collapse = "\n  "))
  }

  pressure_manifest <- readRDS(paths$pressure_manifest)
  if (!identical(pressure_manifest$producer,
                 "code/paurban.data.pa.population.pressure.R")) {
    stop("The population-pressure manifest does not name the expected producer.")
  }
  validate_file_fingerprint(paths$pressure, pressure_manifest$output,
                            "PA population-pressure artifact")

  pressure <- read_fst(paths$pressure)
  required_pressure <- c(
    "pa_uid", "wdpaid", "gid_0", "n_pa_cells", "population_year", "ring_inner_km",
    "ring_outer_km", "n_grid_cells", "n_population_cells",
    "population_grid_coverage", "population_total",
    "population_density_km2", "ring_definition")
  if (!all(required_pressure %in% names(pressure)) ||
      anyDuplicated(pressure[c("pa_uid", "ring_outer_km")]) ||
      anyNA(pressure[c("pa_uid", "wdpaid", "gid_0", "n_pa_cells", "population_year",
                       "ring_inner_km", "ring_outer_km", "n_grid_cells",
                       "n_population_cells", "population_grid_coverage",
                       "population_total", "population_density_km2")]) ||
      any(!is.finite(pressure$population_density_km2)) ||
      any(pressure$population_density_km2 < 0) ||
      any(pressure$n_pa_cells <= 0)) {
    stop("The PA population-pressure artifact violates its reporting schema.")
  }
  if (!identical(sort(unique(pressure$ring_outer_km)), MAIN_RING_KM) ||
      any(pressure$population_year != 2000L) ||
      any(pressure$ring_inner_km != 0L)) {
    stop("The population-pressure artifact does not contain only the 50-km ring.")
  }

  pan <- read_fst(
    paths$pascm_g,
    columns = c("pair_id", "arm", "year", "k", "treat_post", "y", "gap_ascm",
                "n_cells", "gid_0", "flat_pre", "sd_pre", "nrmse_ascm",
                "sample", "spec", "pair_spec", "fit_run_id"))
  provenance <- lapply(
    c("sample", "spec", "pair_spec", "fit_run_id"),
    function(v) unique(pan[[v]]))
  names(provenance) <- c("sample", "spec", "pair_spec", "fit_run_id")
  if (any(lengths(provenance) != 1L) ||
      any(vapply(provenance, function(x) is.na(x) || !nzchar(as.character(x)),
                 logical(1)))) {
    stop("The pair panel carries mixed or blank provenance; rebuild it.")
  }
  if (anyNA(pan[c("pair_id", "arm", "year", "k", "treat_post", "y", "gap_ascm",
                  "n_cells", "gid_0", "flat_pre", "sd_pre")]) ||
      any(!is.finite(pan$y)) || any(!is.finite(pan$gap_ascm)) ||
      any(pan$n_cells <= 0) ||
      !all(pan$arm %in% 0:1)) {
    stop("The pair panel carries missing, non-finite, or invalid estimation data.")
  }

  u <- pan[!duplicated(pan$pair_id),
           c("pair_id", "gid_0", "n_cells", "flat_pre", "sd_pre",
             "nrmse_ascm")]
  scr <- papanel_pre_fit_screen(u, max_nrmse = MAX_NRMSE,
                                require_pre_var = REQUIRE_PRE_VAR)
  u <- u[scr$keep, , drop = FALSE]
  if (anyNA(u$nrmse_ascm) || any(!is.finite(u$nrmse_ascm))) {
    stop("The good-pre-fit screen retained a missing fit diagnostic.")
  }
  d <- pan[pan$arm == 1L & pan$pair_id %in% u$pair_id, , drop = FALSE]
  if (nrow(d) == 0L || length(unique(d$pair_id)) != nrow(u) ||
      anyDuplicated(d[c("pair_id", "year")])) {
    stop("The good-pre-fit PA arm does not align with the preferred PA sample.")
  }
  d_syn <- pan[pan$arm == 0L & pan$pair_id %in% u$pair_id, , drop = FALSE]
  syn_i <- match(paste(d$pair_id, d$year),
                 paste(d_syn$pair_id, d_syn$year))
  if (nrow(d_syn) != nrow(d) || anyDuplicated(d_syn[c("pair_id", "year")]) ||
      anyNA(syn_i) ||
      any(abs(d$y - d$gap_ascm - d_syn$y[syn_i]) > MATCH_TOL)) {
    stop("The synthetic arm does not reconstruct the preferred PA-arm gap.")
  }
}

#################################
### quintiles + formal tests ####
#################################
{
  cat("\n=== Quintile summed-gap effects and formal heterogeneity tests ===\n")

  estimate_radius <- function(radius_km) {
    p <- pressure[pressure$ring_outer_km == radius_km, , drop = FALSE]
    p <- p[match(u$pair_id, p$pa_uid), , drop = FALSE]
    if (anyNA(p$pa_uid) || !identical(p$pa_uid, u$pair_id) ||
        !all(p$gid_0 == u$gid_0) || !all(p$n_pa_cells == u$n_cells)) {
      stop("The pressure artifact does not align with the preferred PA sample at ",
           radius_km, " km.")
    }

    probs <- seq.int(0L, N_QUINTILES) / N_QUINTILES
    breaks <- as.numeric(quantile(
      p$population_density_km2, probs = probs, names = FALSE, type = 7))
    if (length(breaks) != N_QUINTILES + 1L ||
        any(!is.finite(breaks)) || any(diff(breaks) <= 0)) {
      stop("Population-density quintile boundaries are not strictly increasing.")
    }
    q_key <- paste0("Q", seq_len(N_QUINTILES))
    p$pressure_quintile <- cut(
      p$population_density_km2, breaks = breaks, include.lowest = TRUE,
      right = TRUE, labels = q_key)
    if (anyNA(p$pressure_quintile) ||
        !identical(levels(p$pressure_quintile), q_key)) {
      stop("The population-density cuts did not assign every preferred PA.")
    }
    p$pressure_log <- log10(p$population_density_km2 + POP_OFFSET)
    p$pressure_z <- as.numeric(scale(p$pressure_log))
    if (any(!is.finite(p$pressure_z))) {
      stop("The continuous population-pressure index is not finite.")
    }

    q_label <- character(N_QUINTILES)
    for (q in seq_len(N_QUINTILES)) {
      lo <- fmt_density(breaks[q])
      hi <- fmt_density(breaks[q + 1L])
      q_label[q] <- if (q == 1L) {
        sprintf("Q1: %s--%s residents/km2", lo, hi)
      } else if (q == N_QUINTILES) {
        sprintf("Q%d: >%s residents/km2", q, lo)
      } else {
        sprintf("Q%d: >%s--%s residents/km2", q, lo, hi)
      }
    }

    z <- d
    map <- match(z$pair_id, p$pa_uid)
    if (anyNA(map)) stop("A PA-year row lacks population pressure.")
    z$pressure_quintile <- p$pressure_quintile[map]
    z$pressure_z <- p$pressure_z[map]
    # One set of country draws for all five quintiles.
    set.seed(BOOT_SEED)
    sg <- pascm_summed_gap(z$gap_ascm, z$y - z$gap_ascm, z$k >= 0L, z$gid_0,
                           group = factor(z$pressure_quintile, levels = q_key),
                           boot = BOOT_REPS, joint = TRUE)
    if (!identical(sg$group, q_key) || any(!is.finite(sg$share_pct)) ||
        any(sg$cf_total_m2 <= 0) || any(!is.finite(sg$share_se_pct))) {
      stop("A pressure quintile has no finite summed-gap share or standard error.")
    }
    q_obs <- table(z$pressure_quintile)
    q_pa <- tapply(z$pair_id, z$pressure_quintile, function(x) length(unique(x)))
    q_country <- tapply(z$gid_0, z$pressure_quintile, function(x) length(unique(x)))
    q_base <- data.frame(
      row_type = "quintile",
      ring_outer_km = radius_km,
      quintile = seq_len(N_QUINTILES),
      quintile_key = q_key,
      quintile_label = q_label,
      density_lower = breaks[-length(breaks)],
      density_upper = breaks[-1L],
      counterfactual_post_total_m2 = sg$cf_total_m2,
      pre_designation_share_pct = sg$pre_share_pct,
      test_statistic = NA_real_, test_df1 = NA_real_,
      n_obs = as.integer(q_obs[q_key]),
      n_pa = as.integer(q_pa[q_key]),
      n_countries = as.integer(q_country[q_key]),
      stringsAsFactors = FALSE)
    if (sum(q_base$n_pa) != nrow(u) || sum(q_base$n_obs) != nrow(z)) {
      stop("Quintile support does not recombine to the preferred sample.")
    }
    q_total <- cbind(q_base, outcome_scale = "total_pa",
                     estimate = sg$total_m2 / 1e6, std_error = sg$total_se_m2 / 1e6,
                     p_value = sg$p_value_total,
                     ci_low = sg$total_ci_low_m2 / 1e6, ci_high = sg$total_ci_high_m2 / 1e6)
    q_share <- cbind(q_base, outcome_scale = "percent_counterfactual",
                     estimate = sg$share_pct, std_error = sg$share_se_pct,
                     p_value = sg$p_value,
                     ci_low = sg$share_ci_low_pct, ci_high = sg$share_ci_high_pct)

    # Formal comparisons of the five shares on the joint draws.
    bs <- attr(sg, "boot_share")
    if (anyNA(bs)) stop("A country draw left a quintile without a positive counterfactual.")
    restriction <- cbind(-1, diag(N_QUINTILES - 1L))
    difference  <- as.numeric(restriction %*% sg$share_pct)
    wald_stat   <- as.numeric(crossprod(
      difference, solve(restriction %*% stats::cov(bs) %*% t(restriction), difference)))
    wald_p      <- stats::pchisq(wald_stat, df = N_QUINTILES - 1L, lower.tail = FALSE)
    hl    <- sg$share_pct[N_QUINTILES] - sg$share_pct[1L]
    hl_se <- stats::sd(bs[, N_QUINTILES] - bs[, 1L])
    test_out <- data.frame(
      row_type = c("q5_minus_q1", "quintile_equality"),
      ring_outer_km = radius_km,
      quintile = NA_integer_, quintile_key = NA_character_,
      quintile_label = c("Q5 minus Q1 share", "Joint equality of Q1--Q5 shares"),
      density_lower = NA_real_, density_upper = NA_real_,
      counterfactual_post_total_m2 = NA_real_, pre_designation_share_pct = NA_real_,
      test_statistic = c(NA_real_, wald_stat),
      test_df1 = c(NA_real_, N_QUINTILES - 1L),
      n_obs = nrow(z), n_pa = nrow(u), n_countries = length(unique(z$gid_0)),
      outcome_scale = "percent_counterfactual",
      estimate = c(hl, NA_real_), std_error = c(hl_se, NA_real_),
      p_value = c(2 * stats::pnorm(-abs(hl / hl_se)), wald_p),
      ci_low = c(hl - stats::qnorm(0.975) * hl_se, NA_real_),
      ci_high = c(hl + stats::qnorm(0.975) * hl_se, NA_real_),
      stringsAsFactors = FALSE)
    results <- bind_rows(q_total, q_share, test_out)
    cat(sprintf("  %d km: equality of shares p = %.3g; Q5 - Q1 = %.2f pts (se %.2f, p = %.3g)\n",
                radius_km, wald_p, hl, hl_se, test_out$p_value[1L]))
    for (q in seq_len(N_QUINTILES)) {
      cat(sprintf("    %-36s %8.2f km2 | %7.2f%% (se %5.2f), 95%% CI [%.2f, %.2f]\n",
                  q_label[q], q_total$estimate[q], q_share$estimate[q],
                  q_share$std_error[q], q_share$ci_low[q], q_share$ci_high[q]))
    }

    list(results = results, pressure = p, data = z,
         labels = q_label, breaks = breaks)
  }

  fit_main <- estimate_radius(MAIN_RING_KM)
  out <- fit_main$results
  out$significance <- ifelse(is.na(out$p_value), "",
                             significance(out$p_value))
  out$population_year <- 2000L
  out$population_measure <- paste0(
    "mean residents per valid 1-km GHS-POP cell in the outside-PA ring")
  out$quantile_basis <- "global preferred good-pre-fit PA sample, type-7 cuts"
  out$normalization <- ifelse(
    out$outcome_scale == "percent_counterfactual",
    "100 x summed post-designation gap / summed post-designation augmented-synthetic outcome",
    "summed post-designation augmented-SCM gap, km2")
  out$estimand <- "summed post-designation gap (pascm_summed_gap(); no regression)"
  out$uncertainty <- paste0(
    "joint country block bootstrap (", BOOT_REPS, " replicates, seed ", BOOT_SEED,
    "); symmetric normal 95% CI; equality test is a Wald statistic on the ",
    "bootstrap covariance of the five shares; fitted SCM weights treated as fixed")
  out$cluster <- "PA-country (gid_0)"
  out$sample <- as.character(provenance$sample)
  out$spec <- as.character(provenance$spec)
  out$pair_spec <- as.character(provenance$pair_spec)
  out$fit_run_id <- as.character(provenance$fit_run_id)
  out$pressure_fingerprint <- pressure_manifest$output$value
  atomic_write_csv(out, paths$pressure_csv)
  cat("  wrote ", paths$pressure_csv, "\n", sep = "")
}

#################################
### high-minus-low event path ###
#################################
{
  cat("\n=== High-minus-low population-pressure event path ===\n")
  e <- fit_main$data[
    fit_main$data$k %in% EVENT_WINDOW &
      fit_main$data$pressure_quintile %in% c("Q1", "Q5"), , drop = FALSE]
  e$pressure_group <- ifelse(e$pressure_quintile == "Q5", "High (Q5)",
                             "Low (Q1)")
  if (anyDuplicated(e[c("pair_id", "k")])) {
    stop("The event diagnostic has duplicate PA-event-time rows.")
  }

  event_mean <- e %>%
    group_by(k, pressure_group) %>%
    summarise(mean_gap = mean(gap_ascm), n_pa = n_distinct(pair_id),
              n_countries = n_distinct(gid_0), .groups = "drop") %>%
    tidyr::pivot_wider(
      names_from = pressure_group,
      values_from = c(mean_gap, n_pa, n_countries),
      names_sep = "__") %>%
    arrange(k)
  required_event <- c("mean_gap__High (Q5)", "mean_gap__Low (Q1)")
  if (!all(required_event %in% names(event_mean)) ||
      !identical(event_mean$k, EVENT_WINDOW)) {
    stop("The high-minus-low event path lacks complete event-time support.")
  }
  event_mean$estimate <- event_mean[["mean_gap__High (Q5)"]] -
    event_mean[["mean_gap__Low (Q1)"]]

  countries <- sort(unique(e$gid_0))
  set.seed(BOOT_SEED)
  boot <- matrix(NA_real_, nrow = BOOT_REPS, ncol = length(EVENT_WINDOW))
  group_code <- ifelse(e$pressure_group == "High (Q5)", 1L, 0L)
  k_index <- match(e$k, EVENT_WINDOW)
  country_index <- match(e$gid_0, countries)
  for (b in seq_len(BOOT_REPS)) {
    draw_weight <- tabulate(
      sample.int(length(countries), length(countries), replace = TRUE),
      nbins = length(countries))
    row_weight <- draw_weight[country_index]
    for (j in seq_along(EVENT_WINDOW)) {
      at_k <- k_index == j & row_weight > 0L
      high <- at_k & group_code == 1L
      low <- at_k & group_code == 0L
      if (!any(high) || !any(low)) {
        stop("A country bootstrap draw lost a pressure group at k = ",
             EVENT_WINDOW[j], ".")
      }
      boot[b, j] <- weighted.mean(e$gap_ascm[high], row_weight[high]) -
        weighted.mean(e$gap_ascm[low], row_weight[low])
    }
    if (b %% 200L == 0L) cat(sprintf("  bootstrap %d / %d\n", b, BOOT_REPS))
  }
  event_mean$std_error <- apply(boot, 2L, sd)
  event_mean$ci_low <- apply(boot, 2L, quantile, probs = 0.025, names = FALSE)
  event_mean$ci_high <- apply(boot, 2L, quantile, probs = 0.975, names = FALSE)
  event_mean$bootstrap_reps <- BOOT_REPS
  event_mean$bootstrap_seed <- BOOT_SEED
  event_mean$bootstrap_cluster <- "PA-country (gid_0)"
  event_mean$contrast <- "Q5 minus Q1 mean PA-level augmented-SCM gap"
  event_mean$ring_outer_km <- MAIN_RING_KM
  event_mean$fit_run_id <- as.character(provenance$fit_run_id)
  atomic_write_csv(event_mean, paths$event_csv)
  cat("  wrote ", paths$event_csv, "\n", sep = "")
}

#################################
### figures #####################
#################################
{
  cat("\n=== Drawing population-pressure figures ===\n")

  plot_out <- out[
    out$row_type == "quintile" & out$ring_outer_km == MAIN_RING_KM,
    , drop = FALSE]
  ledger_scales <- c("total_pa", "percent_counterfactual")
  if (nrow(plot_out) != N_QUINTILES * length(ledger_scales) ||
      !setequal(plot_out$outcome_scale, ledger_scales)) {
    stop("The Figure 7 ledger lacks a complete two-scale estimate set.")
  }
  plot_out <- plot_out[plot_out$outcome_scale == "percent_counterfactual", ,
                       drop = FALSE]
  plot_out$axis_label <- sprintf(
    "%s  (%s PAs)", plot_out$quintile_label,
    format(plot_out$n_pa, big.mark = ",", scientific = FALSE, trim = TRUE))
  axis_levels <- unique(plot_out$axis_label)
  plot_out$axis_label <- factor(plot_out$axis_label, levels = rev(axis_levels))
  plot_out$significance_level <- ifelse(
    plot_out$p_value < 0.05, "p < 0.05",
    ifelse(plot_out$p_value < 0.10, "p < 0.10", "p >= 0.10"))
  plot_out$significance_level <- factor(
    plot_out$significance_level,
    levels = c("p >= 0.10", "p < 0.10", "p < 0.05"))
  legend_data <- data.frame(
    axis_label = factor(
      rep(levels(plot_out$axis_label)[1L], 3L),
      levels = levels(plot_out$axis_label)),
    significance_level = factor(
      levels(plot_out$significance_level),
      levels = levels(plot_out$significance_level)))

  main_plot <- ggplot(plot_out, aes(x = estimate, y = axis_label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45",
               linewidth = 0.45) +
    geom_segment(
      aes(x = ci_low, xend = ci_high, yend = axis_label),
      colour = "grey30", linewidth = 0.55) +
    geom_point(
      aes(fill = significance_level),
      colour = "black", size = 2.8, stroke = 0.8, shape = 21L,
      show.legend = FALSE) +
    geom_point(
      data = legend_data,
      aes(x = -Inf, y = axis_label, fill = significance_level),
      inherit.aes = FALSE, alpha = 0, shape = 21L, size = 0.1,
      show.legend = TRUE) +
    scale_fill_manual(
      values = c(
        "p >= 0.10" = "white",
        "p < 0.10" = "grey70",
        "p < 0.05" = "black"),
      labels = c(
        "p >= 0.10" = expression(italic(p) >= 0.10),
        "p < 0.10" = expression(italic(p) < 0.10),
        "p < 0.05" = expression(italic(p) < 0.05)),
      drop = FALSE) +
    scale_x_continuous(
      labels = function(x) paste0(round(x), "%"),
      expand = expansion(mult = c(0.08, 0.08))) +
    labs(
      x = "Change in settlement growth after designation (%)",
      y = NULL,
      fill = "Significance level") +
    guides(fill = guide_legend(
      direction = "horizontal", title.position = "top", title.hjust = 0.5,
      override.aes = list(
        alpha = 1, shape = 21, size = 2.8, stroke = 0.8, colour = "black",
        fill = c("white", "grey70", "black")))) +
    theme_minimal(base_size = 9.5) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.35),
      axis.text.y = element_text(colour = "black", hjust = 1, size = 7.5),
      axis.text.x = element_text(colour = "black", size = 8.5),
      axis.title.x = element_text(margin = margin(t = 8)),
      legend.position = "bottom",
      legend.justification = "center",
      legend.box.just = "center",
      legend.title = element_text(size = 8.5),
      legend.text = element_text(size = 8.5),
      legend.margin = margin(0, 0, 2, 0),
      plot.margin = margin(5.5, 8, 5.5, 5.5))
  ggsave(paths$pressure_fig, main_plot, units = "cm", width = FIG_WIDTH_CM,
         height = 9, device = FIG_DEVICE)

  event_plot <- ggplot(event_mean, aes(x = k, y = estimate)) +
    geom_hline(yintercept = 0, linewidth = 0.35, colour = "grey35") +
    geom_vline(xintercept = -0.5, linewidth = 0.35, linetype = "dashed",
               colour = "grey35") +
    geom_ribbon(aes(ymin = ci_low, ymax = ci_high),
                fill = EVENT_HIGH_COL, alpha = 0.18) +
    geom_line(linewidth = 0.7, colour = EVENT_HIGH_COL) +
    geom_point(size = 1.3, colour = EVENT_HIGH_COL) +
    scale_x_continuous(breaks = seq(-10, 10, 5)) +
    labs(
      title = "High-minus-low event path (50-km ring)",
      x = "Years since designation",
      y = expression(paste("Q5 - Q1 mean gap (m"^2, "/PA/year)"))) +
    theme_bw(base_size = 9) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = 9.5))

  ggsave(paths$event_fig, event_plot, units = "cm",
         width = FIG_WIDTH_CM, height = 9, device = FIG_DEVICE)

  cat("  wrote ", paths$pressure_fig, "\n", sep = "")
  cat("  wrote ", paths$event_fig, "\n", sep = "")
}

cat(sprintf("\n=== Population-pressure analysis complete (%s) ===\n",
            elapsed_min(t_start)))
cat("Results:     ", paths$pressure_csv, "\n", sep = "")
cat("Event path:  ", paths$event_csv, "\n", sep = "")
cat("Main figure: ", paths$pressure_fig, "\n", sep = "")
cat("Event figure: ", paths$event_fig, "\n", sep = "")
