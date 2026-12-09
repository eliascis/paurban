###########################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.urban.proximity.R
### SUMMED-GAP EFFECTS BY DISTANCE TO THE NEAREST URBAN CENTRE ############
###########################################################################
#
# Purpose: Report the shared summed-gap estimand (pascm_summed_gap() in the
#          config) by global quintiles of the PA's mean great-circle distance to
#          the nearest GHS-SMOD 2000 urban centre: each quintile's summed
#          post-designation gap as a percentage of its summed post-designation
#          augmented-synthetic outcome, with a country block bootstrap that
#          evaluates all quintiles on the same draws, and a joint test that
#          the five percentages are equal.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#          data/store/paurban.data.pa.urban.proximity.fst + manifest
#          results/paurban.analysis.pascm.pseudopanel.settlement.growth.avoided.csv
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.urban.proximity.csv
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.urban.proximity.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(ggplot2)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  SEED             <- 20260803L   # the seed of the three quintile scripts: same country draws
  BOOT             <- 1000L
  REQUIRE_PRE_VAR  <- TRUE
  MAX_NRMSE        <- 1
  SERIES_COL       <- "#E69F00"
  MATCH_TOL        <- 1e-8

  paths$pascm_g <- file.path(
    paths$store_dir, "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  paths$proximity <- file.path(
    paths$store_dir, "paurban.data.pa.urban.proximity.fst")
  paths$proximity_manifest <- artifact_manifest_path(paths$proximity)
  paths$avoided_csv <- file.path(
    paths$results_dir,
    "paurban.analysis.pascm.pseudopanel.settlement.growth.avoided.csv")
  paths$proximity_csv <- file.path(
    paths$results_dir,
    paste0("paurban.analysis.pascm.pseudopanel.settlement.growth.",
           "urban.proximity.csv"))
  paths$proximity_fig <- file.path(
    paths$figures_dir,
    paste0("fig.pascm.pseudopanel.settlement.growth.",
           "urban.proximity.pdf"))

  significance <- function(p) {
    ifelse(is.na(p), "",
           ifelse(p < 0.01, "***", ifelse(p < 0.05, "**",
                                          ifelse(p < 0.10, "*", ""))))
  }
}

#################################
### inputs + main sample ########
#################################
{
  cat("=== Summed-gap effects by distance to the nearest urban centre ===\n")
  t1 <- proc.time()
  required <- c(paths$pascm_g, paths$proximity, paths$proximity_manifest,
                paths$avoided_csv)
  missing <- required[!file.exists(required)]
  if (length(missing)) {
    stop("Missing input(s):\n  ", paste(missing, collapse = "\n  "))
  }

  proximity_manifest <- readRDS(paths$proximity_manifest)
  if (!identical(proximity_manifest$producer,
                 "code/paurban.data.pa.urban.proximity.R")) {
    stop("The urban-proximity manifest does not name the expected producer.")
  }
  validate_file_fingerprint(paths$proximity, proximity_manifest$output,
                            "PA urban-proximity artifact")

  prox <- read_fst(paths$proximity)
  required_prox <- c("pa_uid", "wdpaid", "gid_0", "n_pa_cells", "smod_year",
                     "urban_centre_class", "dist_min_km", "dist_mean_km",
                     "dist_median_km", "dist_max_km", "distance_definition")
  if (!all(required_prox %in% names(prox)) || anyDuplicated(prox$pa_uid) ||
      anyNA(prox[required_prox]) || any(!is.finite(prox$dist_mean_km)) ||
      any(prox$dist_mean_km < 0) || any(prox$n_pa_cells <= 0) ||
      any(prox$smod_year != 2000L) || any(prox$urban_centre_class != 30L) ||
      length(unique(prox$distance_definition)) != 1L) {
    stop("The PA urban-proximity artifact violates its reporting schema.")
  }

  pan <- read_fst(
    paths$pascm_g,
    columns = c("pair_id", "arm", "year", "k", "y", "treat_post", "gap_ascm",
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
  if (anyNA(pan[c("pair_id", "arm", "year", "k", "y", "treat_post", "gap_ascm",
                  "n_cells", "gid_0")]) ||
      any(!is.finite(pan$y)) || any(!is.finite(pan$gap_ascm)) ||
      any(pan$n_cells <= 0) || !all(pan$arm %in% 0:1)) {
    stop("The pair panel carries missing, non-finite, or invalid estimation data.")
  }

  u <- pan[!duplicated(pan$pair_id),
           c("pair_id", "gid_0", "n_cells", "flat_pre", "sd_pre",
             "nrmse_ascm")]
  rownames(u) <- NULL
  scr <- papanel_pre_fit_screen(u, max_nrmse = MAX_NRMSE,
                                require_pre_var = REQUIRE_PRE_VAR)
  u <- u[scr$keep, , drop = FALSE]
  d <- pan[pan$arm == 1L & pan$pair_id %in% u$pair_id, , drop = FALSE]
  if (nrow(d) == 0L || length(unique(d$pair_id)) != nrow(u) ||
      anyDuplicated(d[c("pair_id", "year")])) {
    stop("The good-pre-fit PA partition does not align with the treated arm.")
  }
  rm(pan)
  invisible(gc())

  p <- prox[match(u$pair_id, prox$pa_uid), , drop = FALSE]
  if (anyNA(p$pa_uid) || !identical(p$pa_uid, u$pair_id) ||
      !all(p$gid_0 == u$gid_0) || !all(p$n_pa_cells == u$n_cells)) {
    stop("The urban-proximity artifact does not align with the preferred PA sample.")
  }
  cat(sprintf("  pair panel, proximity artifact and preferred sample validated (%s)\n",
              elapsed_min(t1)))
}

#################################
### distance groups #############
#################################
{
  cat("\n=== Assigning distance quintiles ===\n")
  # One observation per PA, with the same empirical quantile rule as accessibility.
  q_key <- paste0("Q", 1:5)
  q_breaks <- as.numeric(quantile(p$dist_mean_km, probs = (0:5) / 5, type = 7))
  if (any(!is.finite(q_breaks)) || any(diff(q_breaks) <= 0)) {
    stop("Five distinct distance quintiles cannot be defined.")
  }
  p$quintile <- cut(p$dist_mean_km, q_breaks, labels = q_key, include.lowest = TRUE)
  if (anyNA(p$quintile) || any(table(p$quintile) == 0L)) {
    stop("The distance quintiles do not partition the preferred PA sample.")
  }
  q_label <- c(sprintf("Up to %.1f km", q_breaks[2L]),
               sprintf(">%.1f to %.1f km", q_breaks[2:4], q_breaks[3:5]),
               sprintf(">%.1f km", q_breaks[5L]))

  map <- match(d$pair_id, p$pa_uid)
  if (anyNA(map)) stop("A PA-year row lacks a distance quintile.")
  d$quintile <- p$quintile[map]
}

#################################
### summed-gap effects ##########
#################################
{
  cat("\n=== Summed-gap effects by distance quintile ===\n")
  t2 <- proc.time()
  cf <- d$y - d$gap_ascm
  post <- d$k >= 0L

  # Reset the seed for each partition so all estimates use the same country draws.
  set.seed(SEED)
  sq <- pascm_summed_gap(d$gap_ascm, cf, post, d$gid_0, group = d$quintile,
                         boot = BOOT, joint = TRUE)
  bq <- attr(sq, "boot_share")
  if (!identical(sq$group, q_key) || !identical(colnames(bq), q_key) ||
      nrow(bq) != BOOT || any(!is.finite(bq)) || any(sq$cf_total_m2 <= 0)) {
    stop("A distance quintile has an invalid bootstrap distribution or counterfactual.")
  }
  set.seed(SEED)
  sa <- pascm_summed_gap(d$gap_ascm, cf, post, d$gid_0,
                         boot = BOOT, joint = TRUE)
  if (!isTRUE(all.equal(rowSums(attr(sq, "boot_total")),
                        as.numeric(attr(sa, "boot_total")[, 1L]),
                        tolerance = 1e-9, check.attributes = FALSE))) {
    stop("The quintiles and the pooled estimate did not use the same country draws.")
  }

  # The pooled row must be the headline estimate.
  avoided <- read.csv(paths$avoided_csv, comment.char = "#",
                      stringsAsFactors = FALSE)
  if (nrow(avoided) != 1L ||
      !all(c("relative_change_pct", "n_pa", "fit_run_id") %in% names(avoided)) ||
      !identical(as.character(avoided$fit_run_id),
                 as.character(provenance$fit_run_id)) ||
      avoided$n_pa != nrow(u) ||
      abs(avoided$relative_change_pct - sa$share_pct) > MATCH_TOL) {
    stop("The pooled summed-gap share does not reproduce the headline estimate.")
  }
  cat(sprintf("  pooled share %.2f%% reproduces the headline estimate\n",
              sa$share_pct))

  equality_stat <- function(estimates, draws) {
    restriction <- cbind(-1, diag(length(estimates) - 1L))
    difference <- as.numeric(restriction %*% estimates)
    as.numeric(crossprod(difference, solve(
      restriction %*% stats::cov(draws) %*% t(restriction), difference)))
  }
  q_stat <- equality_stat(sq$share_pct, bq)
  q_df <- length(q_key) - 1L
  q_p <- stats::pchisq(q_stat, df = q_df, lower.tail = FALSE)

  support <- function(sel) {
    c(n_obs = sum(sel), n_pa = length(unique(d$pair_id[sel])),
      n_countries = length(unique(d$gid_0[sel])))
  }
  q_support <- t(vapply(q_key, function(q) support(d$quintile == q), numeric(3)))
  q_median <- tapply(p$dist_mean_km, p$quintile, stats::median)
  all_support <- support(rep(TRUE, nrow(d)))

  share_rows <- function(s, row_type, key, label, lower, upper, sup, med) {
    data.frame(
      row_type = row_type, key = key, label = label,
      dist_lower_km = lower, dist_upper_km = upper,
      estimate = s$share_pct, std_error = s$share_se_pct,
      p_value = s$p_value,
      ci_low = s$share_ci_low_pct, ci_high = s$share_ci_high_pct,
      test_statistic = NA_real_, test_df = NA_real_,
      total_gap_m2 = s$total_m2, total_gap_se_m2 = s$total_se_m2,
      counterfactual_post_total_m2 = s$cf_total_m2,
      pre_designation_share_pct = s$pre_share_pct,
      pre_designation_share_se_pct = s$pre_share_se_pct,
      median_dist_mean_km = med,
      n_obs = as.integer(sup[, "n_obs"]), n_pa = as.integer(sup[, "n_pa"]),
      n_countries = as.integer(sup[, "n_countries"]),
      stringsAsFactors = FALSE)
  }
  out <- bind_rows(
    share_rows(sq, "quintile", q_key, q_label, head(q_breaks, -1L),
               tail(q_breaks, -1L), q_support, as.numeric(q_median[q_key])),
    share_rows(sa, "pooled", "all", "All PAs", 0, Inf, rbind(all_support),
               stats::median(p$dist_mean_km)),
    data.frame(
      row_type = "quintile_equality", key = "quintile_equality",
      label = "Joint equality of the distance quintile percentages",
      dist_lower_km = NA_real_, dist_upper_km = NA_real_,
      estimate = NA_real_, std_error = NA_real_, p_value = q_p,
      ci_low = NA_real_, ci_high = NA_real_,
      test_statistic = q_stat, test_df = q_df,
      total_gap_m2 = NA_real_, total_gap_se_m2 = NA_real_,
      counterfactual_post_total_m2 = NA_real_,
      pre_designation_share_pct = NA_real_,
      pre_designation_share_se_pct = NA_real_,
      median_dist_mean_km = NA_real_,
      n_obs = as.integer(all_support["n_obs"]),
      n_pa = as.integer(all_support["n_pa"]),
      n_countries = as.integer(all_support["n_countries"]),
      stringsAsFactors = FALSE))
  out$significance <- significance(out$p_value)
  out$unit <- ifelse(
    out$row_type == "quintile_equality", "Wald chi-squared test",
    "percent of the group's summed post-designation augmented-synthetic outcome")
  out$estimand <- "summed post-designation gap as a share of the summed counterfactual"
  out$uncertainty <- paste0(
    "joint country block bootstrap (", BOOT, " replicates, seed ", SEED,
    ") of the ratio; symmetric normal 95% CI; fitted SCM weights treated as fixed")
  out$classification <- ifelse(
    out$row_type == "pooled", "All preferred-sample PAs",
    "Global quintiles of PA-area mean distance among preferred-sample PAs (type 7)")
  out$distance_definition <- unique(prox$distance_definition)
  out$sample <- as.character(provenance$sample)
  out$spec <- as.character(provenance$spec)
  out$pair_spec <- as.character(provenance$pair_spec)
  out$fit_run_id <- as.character(provenance$fit_run_id)
  out$proximity_fingerprint <- proximity_manifest$output$value

  quintiles <- out[out$row_type == "quintile", , drop = FALSE]
  if (sum(quintiles$n_pa) != nrow(u) || sum(quintiles$n_obs) != nrow(d) ||
      abs(100 * sum(quintiles$total_gap_m2) /
          sum(quintiles$counterfactual_post_total_m2) - sa$share_pct) > MATCH_TOL) {
    stop("The five distance quintiles do not reproduce the headline sample and estimate.")
  }

  dir.create(dirname(paths$proximity_csv), recursive = TRUE, showWarnings = FALSE)
  atomic_write_csv(out, paths$proximity_csv)
  cat(sprintf("  joint equality of the five distance quintiles: p = %.4f\n", q_p))
  for (q in seq_len(nrow(quintiles))) {
    cat(sprintf("  %s %-18s  %s PAs / %d countries: %.2f%% (95%% CI %.2f to %.2f)\n",
                quintiles$key[q], quintiles$label[q], fmt_n(quintiles$n_pa[q]),
                quintiles$n_countries[q], quintiles$estimate[q],
                quintiles$ci_low[q], quintiles$ci_high[q]))
  }
  cat(sprintf("  wrote %s (%d rows; %s)\n", paths$proximity_csv, nrow(out),
              elapsed_min(t2)))
}

#################################
### coefficient plot ############
#################################
{
  cat("\n=== Drawing coefficient plot ===\n")
  quintiles$plot_label <- sprintf("%s (%s PAs)", quintiles$label, fmt_n(quintiles$n_pa))
  quintiles$plot_label <- factor(quintiles$plot_label, levels = rev(quintiles$plot_label))

  fig <- ggplot(quintiles, aes(x = estimate, y = plot_label)) +
    geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey35") +
    geom_segment(aes(x = ci_low, xend = ci_high,
                     y = plot_label, yend = plot_label),
                 linewidth = 0.65, colour = SERIES_COL) +
    geom_point(size = 2.4, shape = 16L, colour = SERIES_COL) +
    geom_text(aes(label = significance), nudge_y = 0.18, vjust = 0.5,
              size = 3.8, fontface = "bold", colour = "grey15") +
    scale_x_continuous(labels = function(x) paste0(format(
      round(x), big.mark = ",", scientific = FALSE, trim = TRUE), "%")) +
    labs(
      x = "Change in settlement growth after designation (%)",
      y = "Mean distance to the nearest urban centre") +
    theme_bw(base_size = 9) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      axis.title.x = element_text(size = 9),
      axis.title.y = element_text(size = 9),
      axis.text.y = element_text(size = 8.5),
      plot.margin = margin(5.5, 8, 5.5, 5.5)
    )

  dir.create(dirname(paths$proximity_fig), recursive = TRUE, showWarnings = FALSE)
  ggsave(paths$proximity_fig, plot = fig, units = "cm", width = FIG_WIDTH_CM,
         height = 9.5, device = FIG_DEVICE)
  cat(sprintf("  wrote %s\n", paths$proximity_fig))
}

cat(sprintf("\n=== Urban-proximity summed-gap effects complete (%s) ===\n",
            elapsed_min(t_start)))
cat("Results: ", paths$proximity_csv, "\n", sep = "")
cat("Figure:  ", paths$proximity_fig, "\n", sep = "")
