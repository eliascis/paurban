############################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.light.pressure.R ##
### Settlement-growth effect by nighttime lights around the PA #############
############################################################################
#
# Purpose: Heterogeneity of the settlement-growth effect by baseline economic
#          activity around the focal PA, measured as mean nighttime lights in
#          2000 in the 0--50 km outside-PA ring. Reports the shared summed-gap
#          estimand (pascm_summed_gap() in the config) within global quintiles
#          of ring lights, all on the same country block-bootstrap draws, with
#          a joint test that the shares are equal and the brightest-minus-
#          darkest contrast. Mirrors the surrounding-population analysis.
#
# Input:   data/store/paurban.data.pa.light.pressure.fst + manifest
#          data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.light.pressure.csv
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.light.pressure.pdf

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
  SEED <- 20260803L
  BOOT <- 1000L
  N_GROUPS  <- 5L
  MAX_NRMSE <- 1
  IN_LIGHT <- file.path(paths$store_dir, "paurban.data.pa.light.pressure.fst")
  IN_PAIR  <- file.path(paths$store_dir, "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  OUT_CSV  <- "results/paurban.analysis.pascm.pseudopanel.settlement.growth.light.pressure.csv"
  OUT_FIG  <- "pub/figures/fig.pascm.pseudopanel.settlement.growth.light.pressure.pdf"
}

#################################
### inputs ######################
#################################
{
  cat("=== Settlement-growth heterogeneity by surrounding nighttime lights ===\n")
  man <- readRDS(artifact_manifest_path(IN_LIGHT))
  if (!identical(man$producer, "code/paurban.data.pa.light.pressure.R")) {
    stop("The light-pressure manifest does not name the expected producer.")
  }
  validate_file_fingerprint(IN_LIGHT, man$output, "PA light-pressure artifact")
  lp <- read_fst(IN_LIGHT, columns = c("pa_uid", "gid_0", "n_pa_cells", "light_mean_dn",
                                       "light_grid_coverage"))

  d <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "k", "y", "gap_ascm", "gid_0",
                                     "n_cells", "sd_pre", "nrmse_ascm", "flat_pre",
                                     "fit_run_id")) %>%
    filter(arm == 1L)
  u   <- d[!duplicated(d$pair_id), ]
  scr <- papanel_pre_fit_screen(u[, c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm")],
                                max_nrmse = MAX_NRMSE, require_pre_var = TRUE)
  u   <- u[scr$keep, ]
  m   <- match(u$pair_id, lp$pa_uid)
  if (anyNA(m) || any(lp$gid_0[m] != u$gid_0) || any(lp$n_pa_cells[m] != u$n_cells)) {
    stop("The light-pressure artifact does not align with the main PA sample.")
  }
  u$light <- lp$light_mean_dn[m]
  u <- u[is.finite(u$light), ]
  d <- d[d$pair_id %in% u$pair_id, ]
  cat(sprintf("  %s main-sample PAs with ring lights (%s without support)\n",
              fmt_n(nrow(u)), fmt_n(sum(scr$keep) - nrow(u))))
}

#################################
### quintiles and tests #########
#################################
{
  br <- unique(as.numeric(stats::quantile(u$light, seq(0, 1, length.out = N_GROUPS + 1L),
                                          type = 7)))
  if (length(br) < 3L) stop("Ring lights do not support at least two groups.")
  u$grp <- cut(u$light, breaks = br, include.lowest = TRUE, right = TRUE)
  ng  <- nlevels(u$grp)
  key <- paste0("Q", seq_len(ng))
  lab <- sprintf("%s: %s%s--%s DN", key, c("", rep(">", ng - 1L)),
                 formatC(br[-length(br)], format = "f", digits = 1),
                 formatC(br[-1L], format = "f", digits = 1))
  levels(u$grp) <- key
  d$grp <- u$grp[match(d$pair_id, u$pair_id)]

  set.seed(SEED)
  sg <- pascm_summed_gap(d$gap_ascm, d$y - d$gap_ascm, d$k >= 0L, d$gid_0,
                         group = d$grp, boot = BOOT, joint = TRUE)
  bs <- attr(sg, "boot_share")
  if (!identical(sg$group, key) || anyNA(bs) || any(!is.finite(sg$share_pct))) {
    stop("A lights group has no finite summed-gap share on some country draw.")
  }
  rmat <- cbind(-1, diag(ng - 1L))
  dif  <- as.numeric(rmat %*% sg$share_pct)
  wald <- as.numeric(crossprod(dif, solve(rmat %*% stats::cov(bs) %*% t(rmat), dif)))
  wald_p <- stats::pchisq(wald, df = ng - 1L, lower.tail = FALSE)
  hl <- sg$share_pct[ng] - sg$share_pct[1L]
  hl_se <- stats::sd(bs[, ng] - bs[, 1L])

  out <- data.frame(
    row_type = "group", group = key, group_label = lab,
    light_lower_dn = br[-length(br)], light_upper_dn = br[-1L],
    n_pa = as.integer(table(u$grp)[key]),
    n_countries = as.integer(tapply(u$gid_0, u$grp, function(z) length(unique(z)))[key]),
    estimate = sg$share_pct, std_error = sg$share_se_pct, p_value = sg$p_value,
    ci_low = sg$share_ci_low_pct, ci_high = sg$share_ci_high_pct,
    total_km2 = sg$total_m2 / 1e6, counterfactual_km2 = sg$cf_total_m2 / 1e6,
    test_statistic = NA_real_, test_df = NA_real_, stringsAsFactors = FALSE)
  tests <- data.frame(
    row_type = c("top_minus_bottom", "equality"), group = NA_character_,
    group_label = c(sprintf("%s minus %s share", key[ng], key[1L]),
                    "Joint equality of the group shares"),
    light_lower_dn = NA_real_, light_upper_dn = NA_real_,
    n_pa = nrow(u), n_countries = length(unique(u$gid_0)),
    estimate = c(hl, NA_real_), std_error = c(hl_se, NA_real_),
    p_value = c(2 * stats::pnorm(-abs(hl / hl_se)), wald_p),
    ci_low = c(hl - stats::qnorm(0.975) * hl_se, NA_real_),
    ci_high = c(hl + stats::qnorm(0.975) * hl_se, NA_real_),
    total_km2 = NA_real_, counterfactual_km2 = NA_real_,
    test_statistic = c(NA_real_, wald), test_df = c(NA_real_, ng - 1L),
    stringsAsFactors = FALSE)
  res <- bind_rows(out, tests)
  res$unit <- "percent of the group's summed post-designation augmented-synthetic outcome"
  res$light_measure <- "mean harmonized nighttime-lights DN in 2000 over the 0-50 km outside-PA ring"
  res$uncertainty <- sprintf("joint country block bootstrap, %d replicates, seed %d", BOOT, SEED)
  res$fit_run_id <- unique(d$fit_run_id)
  res$light_fingerprint <- man$output$value
  write.csv(res, OUT_CSV, row.names = FALSE)

  for (i in seq_len(ng)) {
    cat(sprintf("  %-22s %5s PAs / %3d countries | %7.2f%% (se %5.2f), 95%% CI [%.2f, %.2f]\n",
                lab[i], fmt_n(out$n_pa[i]), out$n_countries[i], out$estimate[i],
                out$std_error[i], out$ci_low[i], out$ci_high[i]))
  }
  cat(sprintf("  equality of shares p = %.3g; %s - %s = %.2f pts (se %.2f, p = %.3g)\n",
              wald_p, key[ng], key[1L], hl, hl_se, tests$p_value[1L]))
}

#################################
### figure ######################
#################################
{
  pd <- out
  pd$axis_label <- factor(sprintf("%s  (%s PAs)", pd$group_label, fmt_n(pd$n_pa)),
                          levels = rev(sprintf("%s  (%s PAs)", pd$group_label, fmt_n(pd$n_pa))))
  pd$sig <- factor(ifelse(pd$p_value < 0.05, "p < 0.05", ifelse(pd$p_value < 0.10, "p < 0.10", "p >= 0.10")),
                   levels = c("p >= 0.10", "p < 0.10", "p < 0.05"))
  p <- ggplot(pd, aes(x = estimate, y = axis_label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.45) +
    geom_segment(aes(x = ci_low, xend = ci_high, yend = axis_label), colour = "grey30",
                 linewidth = 0.55) +
    geom_point(aes(fill = sig), colour = "black", size = 2.8, stroke = 0.8, shape = 21L) +
    scale_fill_manual(values = c("p >= 0.10" = "white", "p < 0.10" = "grey70", "p < 0.05" = "black"),
                      drop = FALSE) +
    scale_x_continuous(labels = function(x) paste0(x, "%")) +
    labs(x = "Change in settlement growth after designation (%)", y = NULL,
         fill = "Significance level") +
    theme_minimal(base_size = 9.5) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          axis.text.y = element_text(colour = "black", size = 8), legend.position = "bottom")
  ggsave(OUT_FIG, p, units = "cm", width = FIG_WIDTH_CM, height = 9, device = FIG_DEVICE)
  cat(sprintf("\n  Wrote %s\n  Wrote %s\n", OUT_CSV, OUT_FIG))
}
