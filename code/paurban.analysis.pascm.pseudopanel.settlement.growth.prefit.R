########################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.prefit.R ######
### Does the post-designation gap depend on the pre-designation fit? ###
########################################################################
#
# Purpose: Examine whether the summed post-designation gap is driven by
#          protected areas whose synthetic control fits poorly before
#          designation. (1) Re-estimate the shared summed-gap estimand
#          (pascm_summed_gap() in the config) on samples restricted by
#          stricter pre-designation rules: tighter limits on the normalized
#          pre-designation RMSE, limits on the mean gap in the five years
#          before designation relative to the PA's own pre-designation
#          variation, and a per-PA test that this mean gap is zero. (2) Subtract
#          each PA's mean gap in those five years from its post-designation
#          gap. (3) Relate the post-designation gap of each PA to its gap in
#          the five years before designation. Nothing is refitted; every rule
#          is applied after the synthetic controls were estimated.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.prefit.csv
#          results/paurban.analysis.pascm.pseudopanel.settlement.growth.prefit.dependence.csv
#          pub/tables/tab.pascm.pseudopanel.settlement.growth.prefit.tex

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(fst)
  library(fixest)
})

#################################
### parameters ##################
#################################
{
  SEED <- 20260728L
  BOOT <- 1000L
  MAX_NRMSE <- 1
  NRMSE_GRID <- c(0.75, 0.5, 0.25)
  RECENT_K <- -5L:-1L
  RECENT_GRID <- c(0.5, 0.25, 0.1)
  IN_PAIR <- "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst"
  R <- "results/paurban.analysis.pascm.pseudopanel.settlement.growth."
  OUT_TEX <- "pub/tables/tab.pascm.pseudopanel.settlement.growth.prefit.tex"
}

#################################
### main sample and PA stats ####
#################################
{
  cat("=== Pre-designation fit and the post-designation gap ===\n")
  d <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "k", "y", "gap_ascm", "gid_0", "n_cells",
                                     "sd_pre", "nrmse_ascm", "flat_pre")) %>%
    filter(arm == 1L)
  u   <- d[!duplicated(d$pair_id), ]
  scr <- papanel_pre_fit_screen(u[, c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm")],
                                max_nrmse = MAX_NRMSE, require_pre_var = TRUE)
  d <- d[d$pair_id %in% u$pair_id[scr$keep], ]
  d$cf <- d$y - d$gap_ascm; d$post <- d$k >= 0L
  d$recent <- d$k %in% RECENT_K

  pa <- d %>% group_by(pair_id) %>%
    summarise(gid_0 = first(gid_0), n_cells = first(n_cells), sd_pre = first(sd_pre),
              nrmse = first(nrmse_ascm),
              n_recent = sum(recent), recent_mean = mean(gap_ascm[recent]),
              recent_sd = stats::sd(gap_ascm[recent]),
              pre_mean = mean(gap_ascm[!post]),
              post_mean = mean(gap_ascm[post]), post_total = sum(gap_ascm[post]),
              post_cf = sum(cf[post]), n_post = sum(post), .groups = "drop")
  if (any(pa$n_recent != length(RECENT_K)) || anyNA(pa$recent_mean) || any(pa$sd_pre <= 0)) {
    stop("A main-sample PA lacks the five pre-designation years or a positive pre-designation SD.")
  }
  pa$recent_rel <- abs(pa$recent_mean) / pa$sd_pre
  tcrit <- stats::qt(0.975, df = length(RECENT_K) - 1L)
  pa$recent_t <- ifelse(pa$recent_sd > 0, pa$recent_mean / (pa$recent_sd / sqrt(pa$n_recent)),
                        ifelse(pa$recent_mean == 0, 0, Inf))
  cat(sprintf("  main sample: %s PAs in %s countries\n", fmt_n(nrow(pa)), fmt_n(n_distinct(pa$gid_0))))
  cat("  normalized pre-designation RMSE, quantiles: ",
      paste(sprintf("%s=%.2f", c("p10", "p25", "p50", "p75", "p90"),
                    stats::quantile(pa$nrmse, c(.1, .25, .5, .75, .9))), collapse = "  "), "\n", sep = "")
  cat("  |mean gap, last five years| / pre-designation SD, quantiles: ",
      paste(sprintf("%s=%.2f", c("p10", "p25", "p50", "p75", "p90"),
                    stats::quantile(pa$recent_rel, c(.1, .25, .5, .75, .9))), collapse = "  "), "\n", sep = "")
}

#################################
### estimates under each rule ###
#################################
{
  one <- function(rule, label, keep_ids, adjust = FALSE) {
    x <- d[d$pair_id %in% keep_ids, ]
    gap <- x$gap_ascm
    if (adjust) gap <- gap - pa$recent_mean[match(x$pair_id, pa$pair_id)]
    set.seed(SEED)
    sg <- pascm_summed_gap(gap, x$cf, x$post, x$gid_0, boot = BOOT)
    rec <- x$recent
    p <- pa[pa$pair_id %in% keep_ids, ]
    data.frame(
      rule = rule, label = label, adjusted_for_recent_gap = adjust,
      n_pa = length(keep_ids), n_countries = n_distinct(x$gid_0),
      area_km2 = sum(p$n_cells),
      total_km2 = sg$total_m2 / 1e6, total_se_km2 = sg$total_se_m2 / 1e6,
      share_pct = sg$share_pct, share_se_pct = sg$share_se_pct,
      share_ci_low_pct = sg$share_ci_low_pct, share_ci_high_pct = sg$share_ci_high_pct,
      p_value = sg$p_value,
      pre_share_all_years_pct = sg$pre_share_pct,
      pre_share_recent_pct = 100 * sum(gap[rec]) / sum(x$cf[rec]),
      top1_share_of_total_pct = 100 * max(abs(p$post_total)) / abs(sum(p$post_total)),
      stringsAsFactors = FALSE)
  }
  ids <- pa$pair_id
  res <- list(one("main", "Main sample (normalized RMSE at most 1)", ids))
  for (g in NRMSE_GRID) {
    res[[length(res) + 1L]] <- one(sprintf("nrmse_%.2f", g),
                                   sprintf("Normalized RMSE at most %s", format(g)),
                                   ids[pa$nrmse <= g])
  }
  for (g in RECENT_GRID) {
    res[[length(res) + 1L]] <- one(
      sprintf("recent_%.2f", g),
      sprintf("Mean gap in the last five years at most %s SD", format(g)), ids[pa$recent_rel <= g])
  }
  res[[length(res) + 1L]] <- one("recent_ttest", "Mean gap in the last five years not significant",
                                 ids[abs(pa$recent_t) <= tcrit])
  res[[length(res) + 1L]] <- one(
    "nrmse_0.50_recent_0.25", "Normalized RMSE at most 0.5 and last five years at most 0.25 SD",
    ids[pa$nrmse <= 0.5 & pa$recent_rel <= 0.25])
  res[[length(res) + 1L]] <- one("main_adjusted",
                                 "Main sample, minus each PA's mean gap in the last five years",
                                 ids, adjust = TRUE)
  out <- bind_rows(res)
  out$share_of_main_pa_pct <- 100 * out$n_pa / nrow(pa)
  out$estimand <- "summed post-designation gap; share of the summed augmented-synthetic outcome"
  out$uncertainty <- sprintf("country block bootstrap, %d replicates, seed %d", BOOT, SEED)
  out$rule_note <- paste("rules are applied to the fitted main sample; SD is the PA's own pre-designation",
                         "SD of settlement growth; the test is a per-PA t-test on five gaps")
  write.csv(out, paste0(R, "prefit.csv"), row.names = FALSE)
  show <- out[, c("label", "n_pa", "n_countries", "total_km2", "share_pct", "share_se_pct", "p_value",
                  "pre_share_recent_pct", "top1_share_of_total_pct")]
  num <- vapply(show, is.numeric, logical(1)); show[num] <- lapply(show[num], function(z) round(z, 2))
  write.table(show, sep = "\t", row.names = FALSE, quote = FALSE)
}

#################################
### dependence across PAs #######
#################################
{
  pa$recent_km2 <- pa$recent_mean / pa$n_cells
  pa$post_km2   <- pa$post_mean / pa$n_cells
  m_raw <- feols(post_mean ~ recent_mean, data = pa, cluster = ~gid_0)
  m_km2 <- feols(post_km2 ~ recent_km2, data = pa, cluster = ~gid_0)
  m_std <- feols(I(post_mean / sd_pre) ~ I(recent_mean / sd_pre), data = pa, cluster = ~gid_0)
  row <- function(m, scale) data.frame(
    scale = scale, slope = unname(coef(m)[2L]), slope_se = unname(se(m)[2L]),
    intercept = unname(coef(m)[1L]), r2 = unname(fixest::r2(m, "r2")),
    n_pa = nobs(m), stringsAsFactors = FALSE)
  dep <- bind_rows(row(m_raw, "PA totals, m2 per year"), row(m_km2, "per km2 of PA, m2 per year"),
                   row(m_std, "in units of the PA's pre-designation SD"))
  dep$spearman <- c(stats::cor(pa$post_mean, pa$recent_mean, method = "spearman"),
                    stats::cor(pa$post_km2, pa$recent_km2, method = "spearman"),
                    stats::cor(pa$post_mean / pa$sd_pre, pa$recent_mean / pa$sd_pre, method = "spearman"))
  dep$model <- "post-designation mean gap of a PA on its mean gap in the five years before designation"
  dep$uncertainty <- "country-clustered standard error"
  ter <- cut(pa$recent_rel, stats::quantile(pa$recent_rel, 0:3 / 3), include.lowest = TRUE,
             labels = c("smallest third", "middle third", "largest third"))
  by_ter <- pa %>% mutate(tercile = ter) %>% group_by(tercile) %>%
    summarise(n_pa = n(), total_km2 = sum(post_total) / 1e6,
              share_pct = 100 * sum(post_total) / sum(post_cf), .groups = "drop")
  write.csv(dep, paste0(R, "prefit.dependence.csv"), row.names = FALSE)
  cat("\n  post-designation gap on the gap in the last five pre-designation years, across PAs:\n")
  dd <- dep[, c("scale", "slope", "slope_se", "r2", "spearman")]
  dd[-1] <- lapply(dd[-1], function(z) signif(z, 3))
  write.table(dd, sep = "\t", row.names = FALSE, quote = FALSE)
  cat("\n  by third of |mean gap in the last five years| / SD:\n")
  bt <- as.data.frame(by_ter); bt[3:4] <- lapply(bt[3:4], function(z) round(z, 1))
  write.table(bt, sep = "\t", row.names = FALSE, quote = FALSE)
}

#################################
### table fragment ##############
#################################
{
  f1 <- function(x) formatC(x, format = "f", digits = 1, big.mark = ",")
  int <- function(x) formatC(x, format = "d", big.mark = ",")
  star <- function(p) ifelse(p < 0.01, "^{***}", ifelse(p < 0.05, "^{**}", ifelse(p < 0.10, "^{*}", "")))
  labels <- sub("Mean gap in the last five years", "Recent mean gap", out$label, fixed = TRUE)
  labels[out$rule == "main_adjusted"] <- "Main sample, recent mean gap subtracted"
  rows <- sprintf("\\raggedright %s & %s & %s & $%s$ (%s) & $%s%s$ (%s) & $%s$",
                  labels, int(out$n_pa), int(out$n_countries),
                  f1(out$total_km2), f1(out$total_se_km2),
                  f1(out$share_pct), star(out$p_value), f1(out$share_se_pct),
                  f1(out$pre_share_recent_pct))
  writeLines(paste(rows, collapse = " \\\\\n"), OUT_TEX)
  cat(sprintf("\n  Wrote %sprefit.csv\n  Wrote %sprefit.dependence.csv\n  Wrote %s\n", R, R, OUT_TEX))
}
