######################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.placebo.R ###
### Pooled donor-placebo check on the summed gap ####################
######################################################################
#
# Purpose: Place the pooled summed post-designation gap in the distribution it
#          would have if no PA had been designated, using the stored donor
#          placebos: for each PA, up to 100 of its pseudo-PAs were refitted as
#          if each were the protected one, through the same estimator. One
#          placebo is drawn per PA and the draws are summed, repeatedly. Unlike
#          the bootstrap intervals, this reference distribution carries the
#          noise of fitting the weights. Draws are independent across PAs, the
#          placebos are not screened on pre-designation fit, and only the summed
#          gap, not its share of the counterfactual, can be formed from what the
#          fit stored.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#          results/paurban.analysis.papanel.scm.settlement.growth.placebos.fst
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.placebo.csv
#          results/paurban.analysis.pascm.pseudopanel.settlement.growth.placebo.draws.csv
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.placebo.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(fst)
  library(ggplot2)
})

#################################
### parameters ##################
#################################
{
  SEED  <- 20260728L
  DRAWS <- 10000L
  MAX_NRMSE <- 1
  IN_PAIR <- "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst"
  IN_PLC  <- "results/paurban.analysis.papanel.scm.settlement.growth.placebos.fst"
  OUT_CSV <- "results/paurban.analysis.pascm.pseudopanel.settlement.growth.placebo.csv"
  OUT_DRAWS <- "results/paurban.analysis.pascm.pseudopanel.settlement.growth.placebo.draws.csv"
  OUT_FIG <- "pub/figures/fig.pascm.pseudopanel.settlement.growth.placebo.pdf"
}

#################################
### observed and placebo gaps ###
#################################
{
  cat("=== Pooled donor-placebo check on the summed gap ===\n")
  d <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "k", "gap_ascm", "gid_0", "sd_pre",
                                     "nrmse_ascm", "flat_pre", "n_post", "gap_post_ascm",
                                     "fit_run_id")) %>%
    filter(arm == 1L)
  u   <- d[!duplicated(d$pair_id), ]
  scr <- papanel_pre_fit_screen(u[, c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm")],
                                max_nrmse = MAX_NRMSE, require_pre_var = TRUE)
  u   <- u[scr$keep, ]
  tot <- tapply(d$gap_ascm[d$k >= 0L], d$pair_id[d$k >= 0L], sum)
  u$total <- as.numeric(tot[as.character(u$pair_id)])
  if (max(abs(u$total - u$n_post * u$gap_post_ascm)) > 1e-4) {
    stop("A PA's stored mean post-designation gap does not reproduce its summed gap.")
  }

  plc <- read_fst(IN_PLC, columns = c("pa_uid", "run_id", "placebo_rank", "gap_post_ascm"))
  if (length(unique(plc$run_id)) != 1L || unique(plc$run_id) != unique(d$fit_run_id)) {
    stop("The placebos and the pair panel come from different fit runs.")
  }
  plc <- plc[plc$pa_uid %in% u$pair_id & is.finite(plc$gap_post_ascm), ]
  n_plc <- table(plc$pa_uid)
  u$n_placebo <- as.integer(n_plc[as.character(u$pair_id)]); u$n_placebo[is.na(u$n_placebo)] <- 0L
  with_plc <- u[u$n_placebo > 0L, ]
  cat(sprintf("  main sample: %s PAs; %s have donor placebos (median %d per PA)\n",
              fmt_n(nrow(u)), fmt_n(nrow(with_plc)), as.integer(stats::median(with_plc$n_placebo))))
}

#################################
### reference distribution ######
#################################
{
  set.seed(SEED)
  by_pa <- split(plc$gap_post_ascm, plc$pa_uid)[as.character(with_plc$pair_id)]
  ref <- numeric(DRAWS)
  for (i in seq_len(nrow(with_plc))) {
    g <- by_pa[[i]]
    ref <- ref + with_plc$n_post[i] * g[sample.int(length(g), DRAWS, replace = TRUE)]
  }
  ref <- ref / 1e6
  obs <- sum(with_plc$total) / 1e6
  obs_all <- sum(u$total) / 1e6

  res <- data.frame(
    observed_total_km2 = obs,
    observed_total_all_main_sample_km2 = obs_all,
    n_pa = nrow(with_plc), n_pa_without_placebo = nrow(u) - nrow(with_plc),
    placebo_units = nrow(plc), draws = DRAWS, seed = SEED,
    placebo_mean_km2 = mean(ref), placebo_sd_km2 = stats::sd(ref),
    placebo_p025_km2 = unname(stats::quantile(ref, 0.025)),
    placebo_p975_km2 = unname(stats::quantile(ref, 0.975)),
    p_one_sided = (1 + sum(ref <= obs)) / (1 + DRAWS),
    p_two_sided_about_zero = (1 + sum(abs(ref) >= abs(obs))) / (1 + DRAWS),
    p_two_sided_about_placebo_mean = (1 + sum(abs(ref - mean(ref)) >= abs(obs - mean(ref)))) / (1 + DRAWS),
    observed_minus_placebo_mean_km2 = obs - mean(ref),
    statistic = "summed post-designation gap, km2",
    reference = paste0("one donor placebo per PA, drawn independently across PAs and summed; ",
                       "placebos refitted through the same estimator and not screened on pre-fit"),
    stringsAsFactors = FALSE)
  write.csv(res, OUT_CSV, row.names = FALSE)
  # The reference distribution the figure draws, one row per draw.
  write.csv(data.frame(draw = seq_along(ref), summed_gap_km2 = ref), OUT_DRAWS,
            row.names = FALSE)

  cat(sprintf(paste0("  observed summed gap: %.1f km2 (%.1f km2 over all main-sample PAs)\n",
                     "  placebo reference: mean %.1f, sd %.1f, 95%% range %.1f to %.1f km2\n",
                     "  p (one-sided, more negative than observed) = %.4f; two-sided about zero = %.4f; ",
                     "two-sided about the placebo mean = %.4f\n"),
              obs, obs_all, res$placebo_mean_km2, res$placebo_sd_km2, res$placebo_p025_km2,
              res$placebo_p975_km2, res$p_one_sided, res$p_two_sided_about_zero,
              res$p_two_sided_about_placebo_mean))

  p <- ggplot(data.frame(km2 = ref), aes(x = km2)) +
    geom_histogram(bins = 60, fill = "grey75", colour = "grey55", linewidth = 0.2) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey35") +
    geom_vline(xintercept = obs, linewidth = 0.7, colour = "#D55E00") +
    annotate("text", x = obs, y = Inf, vjust = 1.4, hjust = -0.08, size = 3,
             colour = "#D55E00", label = sprintf("Observed: %.0f km²", obs)) +
    labs(x = expression(paste("Summed post-designation gap of donor placebos (km"^2, ")")),
         y = "Draws") +
    theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank())
  ggsave(OUT_FIG, p, units = "cm", width = FIG_WIDTH_CM, height = 8.5, device = FIG_DEVICE)
  cat(sprintf("\n  Wrote %s\n  Wrote %s\n  Wrote %s\n", OUT_CSV, OUT_DRAWS, OUT_FIG))
}
