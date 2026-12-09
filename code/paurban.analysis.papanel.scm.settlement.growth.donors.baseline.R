#######################################################################
### paurban.analysis.papanel.scm.settlement.growth.donors.baseline.R ##
### Baseline settlement: protected areas, donors, synthetic controls ##
#######################################################################
#
# Purpose: Compare baseline settlement between the main-sample protected areas,
#          their donor pools and their fitted synthetic controls. Donors are
#          drawn on country-by-biome stratum and area only; the requirement of
#          positive settlement in 2000 applies to the protected area, not to its
#          donors. This script reports how far the donor pools differ from the
#          PAs at baseline and how much of that difference the fitted weights
#          remove, for the settlement stock in 2000 and for settlement growth
#          over 1986-2000, which precedes every designation.
#
# Input:   data/store/paurban.data.papanel.parquet   (via load_papanel_sample())
#          data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#          results/paurban.analysis.papanel.scm.settlement.growth.weights.fst
#
# Output:  results/paurban.analysis.papanel.scm.settlement.growth.donors.baseline.csv
#          pub/tables/tab.papanel.scm.settlement.growth.donors.baseline.tex

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(fst)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  MAX_NRMSE <- 1
  BASE_YEAR <- 2000L
  GROWTH_YEARS <- 1986L:2000L
  IN_PAIR    <- "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst"
  IN_WEIGHTS <- "results/paurban.analysis.papanel.scm.settlement.growth.weights.fst"
  OUT_CSV <- "results/paurban.analysis.papanel.scm.settlement.growth.donors.baseline.csv"
  OUT_TEX <- "pub/tables/tab.papanel.scm.settlement.growth.donors.baseline.tex"
}

#################################
### units #######################
#################################
{
  cat("=== Baseline settlement: protected areas, donors, synthetic controls ===\n")
  baseline   <- papanel_settlement_growth_baseline_sample(quiet = TRUE)
  fit_pa_ids <- baseline$pa_uid[baseline$baseline_settled]
  d <- load_papanel_sample(
    "settlement", year_min = NULL, year_end = NULL,
    min_pa_cells = NA_integer_, min_donors = NA_integer_,
    access_q = NA_integer_, access_nq = 3L,
    pa_ids = fit_pa_ids, pa_ids_label = PA_SETTLEMENT_BASELINE_LABEL,
    ref = -1L, verbose = FALSE
  )
  d <- d[order(d$pa_uid, d$unit_id, d$year), c("pa_uid", "unit_id", "arm", "year", "y", "n_obs")]
  yrs <- sort(unique(d$year)); ny <- length(yrs)
  if (nrow(d) %% ny != 0L || !identical(d$year, rep(yrs, times = nrow(d) %/% ny))) {
    stop("The settlement sample is not rectangular in (unit, year).")
  }
  first <- seq(1L, nrow(d), by = ny)
  S <- matrix(d$y, nrow = ny)
  unit <- data.frame(pa_uid = d$pa_uid[first], unit_id = d$unit_id[first],
                     arm = d$arm[first], cells = d$n_obs[first])
  rm(d); invisible(gc())
  i0 <- match(BASE_YEAR, yrs); ig <- match(range(GROWTH_YEARS) + c(-1L, 0L), yrs)
  if (anyNA(c(i0, ig))) stop("The baseline or growth years are outside the record.")
  unit$stock <- S[i0, ]                                   # m2 in 2000, unit total
  unit$growth <- (S[ig[2L], ] - S[ig[1L], ]) / length(GROWTH_YEARS)   # m2 per year
  rm(S); invisible(gc())

  pa <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "sd_pre", "nrmse_ascm", "flat_pre")) %>%
    filter(arm == 1L) %>% distinct(pair_id, .keep_all = TRUE)
  scr  <- papanel_pre_fit_screen(pa, max_nrmse = MAX_NRMSE, require_pre_var = TRUE)
  keep <- pa$pair_id[scr$keep]
  unit <- unit[unit$pa_uid %in% keep, ]

  w <- read_fst(IN_WEIGHTS, columns = c("pa_uid", "donor_unit_id", "weight"))
  w <- w[w$pa_uid %in% keep, ]
  don <- unit[unit$arm == 0L, ]
  m <- match(paste(don$pa_uid, don$unit_id), paste(w$pa_uid, w$donor_unit_id))
  if (anyNA(m) || nrow(don) != nrow(w)) {
    stop("The stored weights and the donor units of the main sample do not match one-to-one.")
  }
  don$weight <- w$weight[m]
  wsum <- tapply(don$weight, don$pa_uid, sum)
  if (any(abs(wsum - 1) > 1e-8)) stop("Stored weights do not sum to one within a PA.")
  trt <- unit[unit$arm == 1L, ]
  if (any(trt$stock <= 0)) stop("A main-sample PA has no settlement in the baseline year.")
  cat(sprintf("  %s PAs and %s donor units in the main sample (%s)\n",
              fmt_n(nrow(trt)), fmt_n(nrow(don)), elapsed_min(t_start)))
}

#################################
### comparison ##################
#################################
{
  # Per PA: its own value, its donors' equal-weight mean, its synthetic control.
  per <- don %>% group_by(pa_uid) %>%
    summarise(stock_donor = mean(stock), stock_synth = sum(weight * stock),
              growth_donor = mean(growth), growth_synth = sum(weight * growth),
              share_donors_unsettled = mean(stock <= 0),
              weight_on_unsettled = sum(weight[stock <= 0]), n_donors = n(),
              .groups = "drop") %>%
    inner_join(trt[, c("pa_uid", "cells", "stock", "growth")], by = "pa_uid")
  if (nrow(per) != nrow(trt)) stop("A main-sample PA has no donor row.")

  km <- function(v, cells) 1e0 * v / cells            # m2 per km2 (cells are 1 km2)
  row <- function(label, stock, growth, zero_share) {
    data.frame(
      row = label,
      stock_mean_m2_per_km2 = mean(km(stock, per$cells)),
      stock_median_m2_per_km2 = stats::median(km(stock, per$cells)),
      stock_area_weighted_m2_per_km2 = sum(stock) / sum(per$cells),
      growth_mean_m2_per_km2_year = mean(km(growth, per$cells)),
      growth_area_weighted_m2_per_km2_year = sum(growth) / sum(per$cells),
      share_unsettled_pct = 100 * zero_share, stringsAsFactors = FALSE)
  }
  res <- bind_rows(
    row("Protected areas", per$stock, per$growth, 0),
    row("Donor pools, equal weights", per$stock_donor, per$growth_donor, mean(don$stock <= 0)),
    row("Synthetic controls, fitted weights", per$stock_synth, per$growth_synth,
        mean(per$weight_on_unsettled))
  )
  res$n_pa <- nrow(per); res$n_donor_units <- nrow(don)
  res$baseline_year <- BASE_YEAR
  res$growth_window <- sprintf("%d-%d", min(GROWTH_YEARS), max(GROWTH_YEARS))
  res$ratio_to_pa_stock_area_weighted <- res$stock_area_weighted_m2_per_km2 /
    res$stock_area_weighted_m2_per_km2[1L]
  res$ratio_to_pa_growth_area_weighted <- res$growth_area_weighted_m2_per_km2_year /
    res$growth_area_weighted_m2_per_km2_year[1L]
  res$note <- paste0(
    "share_unsettled_pct: donors row = share of donor units with no settlement in the ",
    "baseline year; synthetic row = mean share of a PA's weight on such donors. ",
    "Fitted weights are the simplex weights; the ridge augmentation is not included.")
  write.csv(res, OUT_CSV, row.names = FALSE)

  show <- res[, c("row", "stock_mean_m2_per_km2", "stock_median_m2_per_km2",
                  "stock_area_weighted_m2_per_km2", "growth_area_weighted_m2_per_km2_year",
                  "share_unsettled_pct", "ratio_to_pa_stock_area_weighted",
                  "ratio_to_pa_growth_area_weighted")]
  num <- vapply(show, is.numeric, logical(1))
  show[num] <- lapply(show[num], function(z) signif(z, 4))
  write.table(show, sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("  PAs whose donors are all unsettled in %d: %s; PAs below every donor: %s; above every donor: %s\n",
              BASE_YEAR, fmt_n(sum(per$share_donors_unsettled >= 1)),
              fmt_n(sum(vapply(split(don$stock / don$cells, don$pa_uid), min, numeric(1))[as.character(per$pa_uid)] > per$stock / per$cells)),
              fmt_n(sum(vapply(split(don$stock / don$cells, don$pa_uid), max, numeric(1))[as.character(per$pa_uid)] < per$stock / per$cells))))

  # Figure S9 gives the donor comparison; Table S1B gives area-weighted baseline stocks.
  # "{,}" keeps the thousands separator tight inside math mode
  f0 <- function(x) gsub(",", "{,}", formatC(x, format = "f", digits = 0, big.mark = ","), fixed = TRUE)
  f1 <- function(x) gsub(",", "{,}", formatC(x, format = "f", digits = 1, big.mark = ","), fixed = TRUE)
  rows <- sprintf("%s & $%s$ & $%s$ & $%s$ & $%s$ \\\\", res$row,
                  f0(res$stock_mean_m2_per_km2), f0(res$stock_median_m2_per_km2),
                  f1(res$growth_area_weighted_m2_per_km2_year), f1(res$share_unsettled_pct))
  rows[length(rows)] <- sub(" \\\\\\\\$", "", rows[length(rows)])
  writeLines(c(
    paste0(" & {\\shortstack{(1)\\\\Settlement\\\\in 2000,\\\\mean}}",
           " & {\\shortstack{(2)\\\\Settlement\\\\in 2000,\\\\median}}",
           " & {\\shortstack{(3)\\\\Growth\\\\1986--2000,\\\\area-weighted}}",
           " & {\\shortstack{(4)\\\\Without\\\\settlement\\\\in 2000 (\\%)}} \\\\"),
    "\\midrule", rows), OUT_TEX)
  cat(sprintf("\n  Wrote %s\n  Wrote %s\n=== Done in %s ===\n", OUT_CSV, OUT_TEX, elapsed_min(t_start)))
}
