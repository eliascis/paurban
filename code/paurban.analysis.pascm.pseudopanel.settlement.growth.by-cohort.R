########################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.by-cohort.R ###
### Summed-gap effects by designation cohort and by event time ########
########################################################################
#
# Purpose: Report the shared summed-gap estimand (pascm_summed_gap() in the
#          config) by designation cohort and by year relative to designation,
#          each with its sample support: protected areas, countries, donor
#          units behind the synthetic controls, and the cohorts contributing.
#          A cohort's estimate compares its PAs only with their own synthetic
#          controls, so no cohort serves as a control for another.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.by-cohort.csv
#          results/paurban.analysis.pascm.pseudopanel.settlement.growth.by-event-time.csv
#          pub/tables/tab.pascm.pseudopanel.settlement.growth.by-cohort.tex
#          pub/tables/tab.pascm.pseudopanel.settlement.growth.by-event-time.tex

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(fst)
})

#################################
### parameters ##################
#################################
{
  SEED <- 20260728L
  BOOT <- 1000L
  MAX_NRMSE <- 1
  K_WIN <- -10L:14L

  IN_PAIR <- "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst"
  R <- "results/paurban.analysis.pascm.pseudopanel.settlement.growth."
  OUT_COHORT <- paste0(R, "by-cohort.csv")
  OUT_EVENT  <- paste0(R, "by-event-time.csv")
  TEX_COHORT <- "pub/tables/tab.pascm.pseudopanel.settlement.growth.by-cohort.tex"
  TEX_EVENT  <- "pub/tables/tab.pascm.pseudopanel.settlement.growth.by-event-time.tex"
}

#################################
### main sample #################
#################################
{
  cat("=== Summed-gap effects by designation cohort and event time ===\n")
  d <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "year", "k", "cohort", "y",
                                     "gap_ascm", "gid_0", "sd_pre", "nrmse_ascm",
                                     "flat_pre", "n_donors_fit")) %>%
    filter(arm == 1L)
  u   <- d[!duplicated(d$pair_id), c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm")]
  scr <- papanel_pre_fit_screen(u, max_nrmse = MAX_NRMSE, require_pre_var = TRUE)
  d   <- d[d$pair_id %in% u$pair_id[scr$keep], ]
  if (anyNA(d[c("k", "cohort", "y", "gap_ascm", "gid_0", "n_donors_fit")]) ||
      any(d$k != d$year - d$cohort)) {
    stop("The PA arm carries missing fields or an event time that is not year - cohort.")
  }
  d$cf <- d$y - d$gap_ascm
  cat(sprintf("  main sample: %s PAs, %s countries, cohorts %d-%d\n",
              fmt_n(n_distinct(d$pair_id)), fmt_n(n_distinct(d$gid_0)),
              min(d$cohort), max(d$cohort)))
}

#################################
### by cohort ###################
#################################
{
  set.seed(SEED)
  sg <- pascm_summed_gap(d$gap_ascm, d$cf, d$k >= 0L, d$gid_0,
                         group = factor(d$cohort, levels = sort(unique(d$cohort))),
                         boot = BOOT)
  sup <- d %>% group_by(cohort) %>%
    summarise(n_pa = n_distinct(pair_id), n_countries = n_distinct(gid_0),
              n_donors = sum(n_donors_fit[!duplicated(pair_id)]),
              post_pa_years = sum(k >= 0L), follow_up_years = max(k) + 1L,
              .groups = "drop")
  cohort <- cbind(sup, sg[match(sup$cohort, as.integer(sg$group)),
                         c("total_m2", "total_se_m2", "cf_total_m2", "share_pct",
                           "share_se_pct", "share_ci_low_pct", "share_ci_high_pct",
                           "p_value", "pre_share_pct", "n_blocks")])
  cohort$total_km2 <- cohort$total_m2 / 1e6
  cohort$total_se_km2 <- cohort$total_se_m2 / 1e6
  if (abs(sum(cohort$total_m2) - sum(d$gap_ascm[d$k >= 0L])) > 1e-4 ||
      sum(cohort$n_pa) != n_distinct(d$pair_id)) {
    stop("The cohort results do not recombine to the main sample.")
  }
  cohort$estimand <- "summed post-designation gap as a share of the summed counterfactual"
  cohort$uncertainty <- sprintf("country block bootstrap within cohort, %d replicates, seed %d", BOOT, SEED)
  write.csv(cohort, OUT_COHORT, row.names = FALSE)

  show <- cohort[, c("cohort", "n_pa", "n_countries", "post_pa_years", "follow_up_years",
                     "total_km2", "share_pct", "share_se_pct", "p_value", "pre_share_pct")]
  num <- vapply(show, is.numeric, logical(1))
  show[num] <- lapply(show[num], function(z) round(z, 3))
  cat("\n=== By designation cohort ===\n")
  write.table(show, sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("  cohorts with a negative share: %d of %d; with p < 0.05: %d\n",
              sum(cohort$share_pct < 0), nrow(cohort), sum(cohort$p_value < 0.05, na.rm = TRUE)))
}

#################################
### by event time ###############
#################################
{
  set.seed(SEED)
  event <- bind_rows(lapply(K_WIN, function(kk) {
    at <- d$k == kk
    sg <- pascm_summed_gap(d$gap_ascm[at], d$cf[at], rep(TRUE, sum(at)), d$gid_0[at],
                           boot = BOOT)
    data.frame(
      k = kk, n_pa = sum(at), n_countries = n_distinct(d$gid_0[at]),
      n_donors = sum(d$n_donors_fit[at]),
      cohort_min = min(d$cohort[at]), cohort_max = max(d$cohort[at]),
      total_km2 = sg$total_m2 / 1e6, total_se_km2 = sg$total_se_m2 / 1e6,
      share_pct = sg$share_pct, share_se_pct = sg$share_se_pct,
      share_ci_low_pct = sg$share_ci_low_pct, share_ci_high_pct = sg$share_ci_high_pct,
      p_value = sg$p_value)
  }))
  event$uncertainty <- sprintf("country block bootstrap, %d replicates, seed %d", BOOT, SEED)
  write.csv(event, OUT_EVENT, row.names = FALSE)

  show <- event[, c("k", "n_pa", "n_donors", "n_countries", "cohort_min", "cohort_max",
                    "total_km2", "share_pct", "share_se_pct", "p_value")]
  num <- vapply(show, is.numeric, logical(1))
  show[num] <- lapply(show[num], function(z) round(z, 3))
  cat("\n=== By year relative to designation ===\n")
  write.table(show, sep = "\t", row.names = FALSE, quote = FALSE)
}

#################################
### table fragments #############
#################################
{
  f1  <- function(x) formatC(x, format = "f", digits = 1, big.mark = ",")
  int <- function(x) formatC(x, format = "d", big.mark = ",")
  star <- function(p) ifelse(is.na(p), "", ifelse(p < 0.01, "^{***}", ifelse(p < 0.05, "^{**}", ifelse(p < 0.10, "^{*}", ""))))

  rows <- sprintf("%d & %s & %s & %s & %d & $%s$ & $%s%s$ & $(%s)$ \\\\",
                  cohort$cohort, int(cohort$n_pa), int(cohort$n_countries),
                  int(cohort$post_pa_years), cohort$follow_up_years,
                  f1(cohort$total_km2), f1(cohort$share_pct), star(cohort$p_value),
                  f1(cohort$share_se_pct))
  rows[length(rows)] <- sub(" \\\\\\\\$", "", rows[length(rows)])
  writeLines(c(
    paste0("{\\shortstack{(1)\\\\Designation\\\\year}} & {\\shortstack{(2)\\\\Protected\\\\areas}}",
           " & {\\shortstack{(3)\\\\Countries}} & {\\shortstack{(4)\\\\Post-designation\\\\PA-years}}",
           " & {\\shortstack{(5)\\\\Follow-up\\\\(years)}} & {\\shortstack{(6)\\\\Summed gap\\\\(km\\textsuperscript{2})}}",
           " & {\\shortstack{(7)\\\\Share of\\\\counterfactual (\\%)}} & {\\shortstack{(8)\\\\Standard\\\\error}} \\\\"),
    "\\midrule", rows), TEX_COHORT)

  rows <- sprintf("$%d$ & $%s%s$ & $(%s)$ \\\\",
                  event$k, f1(event$share_pct), star(event$p_value), f1(event$share_se_pct))
  rows[length(rows)] <- sub(" \\\\\\\\$", "", rows[length(rows)])
  writeLines(c(
    paste0("{\\shortstack{(1)\\\\Years since\\\\designation}}",
           " & {\\shortstack{(2)\\\\Share of\\\\counterfactual (\\%)}}",
           " & {\\shortstack{(3)\\\\Standard\\\\error}} \\\\"),
    "\\midrule", rows), TEX_EVENT)
  cat(sprintf("\n  Wrote %s\n  Wrote %s\n  Wrote %s\n  Wrote %s\n", OUT_COHORT, OUT_EVENT,
              TEX_COHORT, TEX_EVENT))
}
