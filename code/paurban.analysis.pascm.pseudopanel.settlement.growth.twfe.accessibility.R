###########################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.accessibility.R
### SUMMED-GAP EFFECTS BY ACCESSIBILITY QUINTILE ##########################
###########################################################################
#
# Purpose: Report the shared summed-gap estimand (pascm_summed_gap() in the
#          config) by global quintiles of the treated PA's mean travel time to
#          the nearest city of at least 50,000 people: each quintile's summed
#          post-designation gap as a percentage of its summed post-designation
#          augmented-synthetic outcome, with a country block bootstrap that
#          evaluates all five quintiles on the same draws.
#          Quintiles are defined once over the good-pre-fit main sample, with
#          tied travel times kept together. The historical `twfe` basename is
#          retained for path compatibility.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.accessibility.csv
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.twfe.accessibility.pdf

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
  N_THREADS        <- 10L
  N_QUINTILES      <- 5L
  SEED             <- 20260803L   # the seed of the population and lights scripts: same country draws
  BOOT             <- 1000L
  REQUIRE_PRE_VAR  <- TRUE
  MAX_NRMSE        <- 1
  SERIES_COL       <- "#E69F00"
  MATCH_TOL        <- 1e-8

  paths$pascm_g <- file.path(
    paths$store_dir, "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  paths$access_csv <- file.path(
    paths$results_dir,
    paste0("paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.",
           "accessibility.csv"))
  paths$access_fig <- file.path(
    paths$figures_dir,
    paste0("fig.pascm.pseudopanel.settlement.growth.twfe.",
           "accessibility.pdf"))

  setFixest_nthreads(N_THREADS)

  assert_no_collin <- function(m, tag) {
    if (length(m$collin.var)) {
      stop(sprintf("%s dropped collinear term(s): %s", tag,
                   paste(m$collin.var, collapse = ", ")))
    }
    invisible(0L)
  }

  close_enough <- function(x, y, tol = MATCH_TOL) {
    isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = tol,
                     check.attributes = FALSE))
  }

  fmt_break <- function(x) {
    if (abs(x - round(x)) < 0.05) {
      format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)
    } else {
      format(round(x, 1), nsmall = 1, big.mark = ",", scientific = FALSE,
             trim = TRUE)
    }
  }
}

#################################
### pair panel + main sample ####
#################################
{
  cat("=== Summed-gap effects by accessibility quintile ===\n")
  t1 <- proc.time()

  if (!file.exists(paths$pascm_g)) {
    stop("Pair panel not found: ", paths$pascm_g,
         "\n  Run code/paurban.data.pascm.pseudopanel.settlement.growth.R first.")
  }

  pan <- read_fst(
    paths$pascm_g,
    columns = c("pair_id", "arm", "year", "k", "y", "treat_post", "gap_ascm",
                "access", "gid_0", "flat_pre", "sd_pre", "nrmse_ascm",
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
  if (anyNA(pan[c("pair_id", "arm", "year", "treat_post", "gap_ascm",
                  "access", "gid_0")]) ||
      any(!is.finite(pan$gap_ascm)) || any(!is.finite(pan$access))) {
    stop("The pair panel carries missing or non-finite keys, outcomes or access.")
  }
  if (!all(pan$arm %in% 0:1)) stop("arm must be coded 0/1.")

  u <- pan[!duplicated(pan$pair_id),
           c("pair_id", "access", "gid_0", "flat_pre", "sd_pre",
             "nrmse_ascm")]
  rownames(u) <- NULL
  idx <- match(pan$pair_id, u$pair_id)
  if (anyNA(idx) || !all(pan$access == u$access[idx])) {
    stop("Accessibility is not constant within PA-counterfactual pair.")
  }

  scr <- papanel_pre_fit_screen(u, max_nrmse = MAX_NRMSE,
                                require_pre_var = REQUIRE_PRE_VAR)
  u <- u[scr$keep, , drop = FALSE]
  d <- pan[pan$arm == 1L & pan$pair_id %in% u$pair_id, , drop = FALSE]
  if (nrow(d) == 0L || length(unique(d$pair_id)) != nrow(u)) {
    stop("The good-pre-fit PA partition does not align with the treated arm.")
  }

  pooled_n_pa <- length(unique(d$pair_id))
  if (anyNA(d[c("k", "y")]) || any(!is.finite(d$y))) {
    stop("The treated arm carries missing event time or outcome.")
  }
  cat(sprintf("  pair panel and preferred sample validated (%s)\n",
              elapsed_min(t1)))
}

#################################
### global accessibility cuts ###
#################################
{
  cat("\n=== Defining global accessibility quintiles ===\n")
  probs <- seq.int(0L, N_QUINTILES) / N_QUINTILES
  access_breaks <- as.numeric(stats::quantile(
    u$access, probs = probs, names = FALSE, type = 7))
  if (length(access_breaks) != N_QUINTILES + 1L ||
      any(!is.finite(access_breaks)) || any(diff(access_breaks) <= 0)) {
    stop("Accessibility quantile boundaries are missing or not strictly increasing.")
  }

  q_key <- paste0("Q", seq_len(N_QUINTILES))
  u$access_quintile <- cut(
    u$access, breaks = access_breaks, include.lowest = TRUE, right = TRUE,
    labels = q_key)
  if (anyNA(u$access_quintile) ||
      !identical(levels(u$access_quintile), q_key)) {
    stop("The accessibility cuts did not assign every preferred-sample PA.")
  }

  q_count <- table(u$access_quintile)
  if (any(q_count == 0L) || sum(q_count) != nrow(u)) {
    stop("The accessibility quintiles are empty or do not partition the sample.")
  }
  d$access_quintile <- u$access_quintile[match(d$pair_id, u$pair_id)]
  if (anyNA(d$access_quintile)) {
    stop("The accessibility quintile failed to propagate to estimation rows.")
  }

  q_label <- character(N_QUINTILES)
  for (q in seq_len(N_QUINTILES)) {
    lo <- fmt_break(access_breaks[q])
    hi <- fmt_break(access_breaks[q + 1L])
    q_label[q] <- if (q == 1L) {
      sprintf("Q1: %s to %s min (most accessible)", lo, hi)
    } else if (q == N_QUINTILES) {
      sprintf("Q%d: >%s min (most remote)", q, lo)
    } else {
      sprintf("Q%d: >%s to %s min", q, lo, hi)
    }
  }

  q_country <- tapply(u$gid_0, u$access_quintile,
                      function(x) length(unique(x)))
  for (q in seq_len(N_QUINTILES)) {
    cat(sprintf("  %s: %s PAs / %d countries\n", q_label[q],
                fmt_n(q_count[q]), q_country[q]))
  }
}

#################################
### interacted TWFE #############
#################################
{
  cat("\n=== Summed-gap effects by quintile ===\n")
  t2 <- proc.time()

  # One set of country draws for all five quintiles, as in the population and
  # the nighttime-lights scripts.
  set.seed(SEED)
  sg <- pascm_summed_gap(d$gap_ascm, d$y - d$gap_ascm, d$k >= 0L, d$gid_0,
                         group = factor(d$access_quintile, levels = q_key),
                         boot = BOOT, joint = TRUE)
  if (!identical(sg$group, q_key) || any(!is.finite(sg$share_pct)) ||
      any(!is.finite(sg$share_se_pct))) {
    stop("A quintile has no finite summed-gap share or bootstrap standard error.")
  }

  q_obs <- table(d$access_quintile)
  q_pa <- tapply(d$pair_id, d$access_quintile,
                 function(x) length(unique(x)))
  q_country <- tapply(d$gid_0, d$access_quintile,
                      function(x) length(unique(x)))

  out <- data.frame(
    quintile = seq_len(N_QUINTILES),
    quintile_key = q_key,
    quintile_label = q_label,
    access_lower_min = access_breaks[-length(access_breaks)],
    access_upper_min = access_breaks[-1L],
    lower_inclusive = c(TRUE, rep(FALSE, N_QUINTILES - 1L)),
    upper_inclusive = rep(TRUE, N_QUINTILES),
    estimate = sg$share_pct,
    std_error = sg$share_se_pct,
    p_value = sg$p_value,
    significance = ifelse(sg$p_value < 0.01, "***",
                          ifelse(sg$p_value < 0.05, "**",
                                 ifelse(sg$p_value < 0.10, "*", ""))),
    ci_low = sg$share_ci_low_pct,
    ci_high = sg$share_ci_high_pct,
    total_gap_m2 = sg$total_m2,
    total_gap_se_m2 = sg$total_se_m2,
    counterfactual_post_total_m2 = sg$cf_total_m2,
    pre_designation_share_pct = sg$pre_share_pct,
    pre_designation_share_se_pct = sg$pre_share_se_pct,
    unit = "percent of the quintile's summed post-designation augmented-synthetic outcome",
    estimand = "summed post-designation gap as a share of the summed counterfactual",
    uncertainty = paste0("joint country block bootstrap (", BOOT, " replicates, seed ", SEED,
                         ") of the ratio; symmetric normal 95% CI; fitted SCM weights treated as fixed"),
    n_obs = as.integer(q_obs[q_key]),
    n_pa = as.integer(q_pa[q_key]),
    n_countries = as.integer(q_country[q_key]),
    quantile_basis = "global preferred good-pre-fit PA sample",
    quantile_type = 7L,
    access_definition = paste0(
      "PA-area mean minutes of travel in 2000 to the nearest city with ",
      "population >= 50,000"),
    sample = as.character(provenance$sample),
    spec = as.character(provenance$spec),
    pair_spec = as.character(provenance$pair_spec),
    fit_run_id = as.character(provenance$fit_run_id),
    stringsAsFactors = FALSE
  )
  if (sum(out$n_pa) != pooled_n_pa || sum(out$n_obs) != nrow(d)) {
    stop("The written quintile counts do not recombine to the preferred sample.")
  }

  dir.create(dirname(paths$access_csv), recursive = TRUE, showWarnings = FALSE)
  write.csv(out, paths$access_csv, row.names = FALSE)
  for (q in seq_len(N_QUINTILES)) {
    cat(sprintf("  %-34s %7.2f%% (se %5.2f), 95%% CI [%.2f, %.2f]%s\n", q_label[q],
                out$estimate[q], out$std_error[q], out$ci_low[q], out$ci_high[q],
                out$significance[q]))
  }
  cat(sprintf("  wrote %s (%d estimates; %s)\n", paths$access_csv,
              nrow(out), elapsed_min(t2)))
}

#################################
### coefficient plot ############
#################################
{
  cat("\n=== Drawing coefficient plot ===\n")
  out$quintile_label <- factor(out$quintile_label, levels = rev(q_label))

  p <- ggplot(out, aes(x = estimate, y = quintile_label)) +
    geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey35") +
    geom_segment(aes(x = ci_low, xend = ci_high,
                     y = quintile_label, yend = quintile_label),
                 linewidth = 0.65, colour = SERIES_COL) +
    geom_point(size = 2.4, shape = 16L, colour = SERIES_COL) +
    geom_text(aes(label = significance), nudge_y = 0.18, vjust = 0.5,
              size = 3.8, fontface = "bold", colour = "grey15") +
    scale_x_continuous(labels = function(x) paste0(format(
      round(x), big.mark = ",", scientific = FALSE, trim = TRUE), "%")) +
    labs(
      x = "Change in settlement growth after designation (%)",
      y = NULL) +
    theme_bw(base_size = 9) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      axis.title.x = element_text(size = 9),
      axis.text.y = element_text(size = 8.5),
      plot.margin = margin(5.5, 8, 5.5, 5.5)
    )

  dir.create(dirname(paths$access_fig), recursive = TRUE, showWarnings = FALSE)
  ggsave(paths$access_fig, plot = p, units = "cm", width = FIG_WIDTH_CM,
         height = 9.5, device = FIG_DEVICE)
  cat(sprintf("  wrote %s\n", paths$access_fig))
}

cat(sprintf("\n=== Accessibility-quintile summed-gap effects complete (%s) ===\n",
            elapsed_min(t_start)))
cat("Results: ", paths$access_csv, "\n", sep = "")
cat("Figure:  ", paths$access_fig, "\n", sep = "")
