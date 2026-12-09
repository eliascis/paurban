######################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.samples.R ###
### Protected areas and countries behind every reported analysis #####
######################################################################
#
# Purpose: One ledger and two appendix tables stating the sample behind every
#          settlement-growth result: the pooled estimate, each subgroup
#          analysis and each of the country-moderator contrasts, including the
#          countries and protected areas that missing moderator data removes.
#          Assembled from the ledgers the analyses already write; nothing is
#          estimated here, and the main-sample support is re-derived from the
#          pair panel only to gate those ledgers.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#          results/…settlement.growth.{avoided,twfe.interactions,
#            moderators.diagnostics,moderators.splits,twfe.by-ownership,
#            twfe.by-iucn-management-and-size,by-hotspot,by-hotspot.groups,
#            by-country,by-cohort,
#            twfe.accessibility,population.pressure,light.pressure,urban.proximity}.csv
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.samples.csv
#          pub/tables/tab.pascm.pseudopanel.settlement.growth.samples.analyses.tex
#          pub/tables/tab.pascm.pseudopanel.settlement.growth.samples.moderators.tex

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(fst)
})

#################################
### parameters ##################
#################################
{
  MAX_NRMSE <- 1
  R <- "results/paurban.analysis.pascm.pseudopanel.settlement.growth."
  IN_PAIR <- "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst"
  OUT_CSV <- paste0(R, "samples.csv")
  TB <- "pub/tables/tab.pascm.pseudopanel.settlement.growth.samples."
  rd  <- function(f) read.csv(paste0(R, f, ".csv"), comment.char = "#", stringsAsFactors = FALSE)
  int <- function(x) ifelse(is.na(x), "", formatC(x, format = "d", big.mark = ","))
  rng <- function(x) if (min(x) == max(x)) int(min(x)) else paste0(int(min(x)), "--", int(max(x)))
}

#################################
### main-sample support #########
#################################
{
  cat("=== Samples behind every settlement-growth analysis ===\n")
  pascm_require_wdpa_cols(IN_PAIR, "own_type")
  u <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "gid_0", "own_type", "sd_pre", "nrmse_ascm",
                                     "flat_pre"))
  u <- u[u$arm == 1L & !duplicated(u[c("pair_id", "arm")]), ]
  scr <- papanel_pre_fit_screen(u[, c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm")],
                                max_nrmse = MAX_NRMSE, require_pre_var = TRUE)
  N_PA <- sum(scr$keep); N_CO <- n_distinct(u$gid_0[scr$keep])
  row <- function(block, analysis, grouping, n_groups, n_pa, n_countries, pa_min, pa_max,
                  pa_not_used, note) data.frame(
    block = block, analysis = analysis, grouping = grouping, n_groups = n_groups, n_pa = n_pa,
    n_countries = n_countries, n_pa_smallest_group = pa_min, n_pa_largest_group = pa_max,
    n_pa_not_used = pa_not_used, note = note, stringsAsFactors = FALSE)
  gate <- function(what, n_pa) if (!identical(as.integer(n_pa), as.integer(N_PA))) {
    stop(sprintf("%s covers %s PAs, not the %s of the main sample.", what, n_pa, N_PA))
  }
}

#################################
### pooled and subgroups ########
#################################
{
  av <- rd("avoided"); gate("The pooled ledger", av$n_pa)
  if (av$n_countries != N_CO) stop("The pooled ledger and the pair panel disagree on countries.")

  co <- rd("by-cohort"); gate("The cohort ledger", sum(co$n_pa))
  im <- rd("twfe.by-iucn-management-and-size")
  iu <- im[im$dimension == "IUCN management category", ]; gate("The management ledger", sum(iu$n_pa))
  sz <- im[im$dimension == "PA size class", ];            gate("The size ledger", sum(sz$n_pa))
  ow <- rd("twfe.by-ownership")
  ow_keep <- scr$keep & u$own_type %in% ow$own_type
  if (sum(ow_keep) != sum(ow$n_pa)) stop("The ownership ledger and the pair panel disagree on PAs.")
  ac <- rd("twfe.accessibility"); gate("The accessibility ledger", sum(ac$n_pa))
  pp <- rd("population.pressure")
  pp <- pp[pp$row_type == "quintile" & pp$outcome_scale == "percent_counterfactual", ]
  gate("The population-pressure ledger", sum(pp$n_pa))
  lp <- rd("light.pressure"); lp <- lp[lp$row_type == "group", ]
  ur <- rd("urban.proximity"); ur <- ur[ur$row_type == "quintile", ]
  stopifnot(identical(ur$key, paste0("Q", 1:5)))
  gate("The urban-proximity ledger", sum(ur$n_pa))
  cy <- rd("by-country"); cy <- cy[!is.na(cy$n_pa) & cy$n_pa > 0, ]; gate("The country ledger", sum(cy$n_pa))
  hs <- rd("by-hotspot"); ha <- hs[hs$figure5_assessed, ]
  hg <- rd("by-hotspot.groups"); gate("The hotspot-group ledger", sum(hg$n_pa))

  an <- bind_rows(
    row("Pooled", "Pooled estimate", "None", 1L, N_PA, N_CO, N_PA, N_PA, 0L, ""),
    row("Subgroups", "Designation cohort", "Designation year, 2001--2015", nrow(co), sum(co$n_pa),
        N_CO, min(co$n_pa), max(co$n_pa), 0L, ""),
    row("Subgroups", "Management category", "Strict, multi-use, not reported", nrow(iu),
        sum(iu$n_pa), N_CO, min(iu$n_pa), max(iu$n_pa), 0L, ""),
    row("Subgroups", "Size class", "Four size classes", nrow(sz), sum(sz$n_pa), N_CO,
        min(sz$n_pa), max(sz$n_pa), 0L, ""),
    row("Subgroups", "Ownership", "Categories with at least 10 PAs", nrow(ow), sum(ow$n_pa),
        n_distinct(u$gid_0[ow_keep]), min(ow$n_pa), max(ow$n_pa), N_PA - sum(ow$n_pa),
        unique(ow$excluded_below_support)),
    row("Subgroups", "Accessibility", "Quintiles of travel time to a city", nrow(ac),
        sum(ac$n_pa), N_CO, min(ac$n_pa), max(ac$n_pa), 0L, ""),
    row("Subgroups", "Surrounding population", "Quintiles of population within 50 km", nrow(pp),
        sum(pp$n_pa), N_CO, min(pp$n_pa), max(pp$n_pa), 0L, ""),
    row("Subgroups", "Surrounding nighttime lights", "Quintiles of lights within 50 km", nrow(lp),
        sum(lp$n_pa), NA_integer_, min(lp$n_pa), max(lp$n_pa), N_PA - sum(lp$n_pa),
        "PAs without nighttime-lights support in the ring"),
    row("Subgroups", "Distance to an urban centre",
        "Quintiles of mean distance to the nearest urban centre", nrow(ur), sum(ur$n_pa), N_CO,
        min(ur$n_pa), max(ur$n_pa), 0L, ""),
    row("Geography", "Country map", "Countries", nrow(cy), sum(cy$n_pa), nrow(cy), min(cy$n_pa),
        max(cy$n_pa), 0L,
        sprintf("%d countries shaded; %d with a non-positive counterfactual total; %d with one matching stratum carry no interval",
                sum(cy$normalization_available), sum(!cy$normalization_available),
                sum(!cy$inference_available))),
    row("Geography", "Biodiversity hotspots", "Hotspots with at least 10 PAs and 2 strata",
        nrow(ha), NA_integer_, NA_integer_, min(ha$n_pa_estimation), max(ha$n_pa_estimation),
        NA_integer_,
        sprintf("of %d hotspots: %d without a main-sample PA, %d below support; a PA counts in every hotspot it intersects",
                nrow(hs), sum(hs$n_pa_main == 0), sum(hs$n_pa_main > 0 & !hs$figure5_assessed))),
    row("Geography", "Hotspot ecosystem groups",
        "Five ecosystem groups of hotspots, and PAs outside hotspots", nrow(hg), sum(hg$n_pa),
        N_CO, min(hg$n_pa), max(hg$n_pa), 0L,
        "a PA touching hotspots of two groups counts in the group holding more of its cells"))
  # countries of the two analyses that do not partition the main sample
  if (nrow(lp) && sum(lp$n_pa) == N_PA) an$n_countries[an$analysis == "Surrounding nighttime lights"] <- N_CO
}

#################################
### country moderators ##########
#################################
{
  ix <- rd("twfe.interactions"); dg <- rd("moderators.diagnostics")
  ix <- ix[order(ix$order), ]
  ix <- ix[ix$display_in_figure, ]      # the 15 displayed and tested comparisons
  m  <- match(ix$moderator, dg$moderator)
  ix$n_countries_missing <- dg$n_countries_missing[m]
  ix$n_pa_missing <- dg$n_pa_missing[m]
  # The two Polity5 partitions are not in the diagnostics ledger. What they do
  # not use is the rest of the main sample: the countries without a score and,
  # for the regime classes, the countries between autocracy and democracy.
  polity <- ix$moderator %in% c("polity2", "polity2_regime")
  if (sum(polity) != 2L) stop("The moderator ledger does not hold the two Polity5 partitions.")
  ix$n_countries_missing[polity] <- N_CO - ix$n_countries[polity]
  ix$n_pa_missing[polity] <- N_PA - ix$n_pa[polity]
  dup <- !is.na(ix$duplicate_of) & nzchar(ix$duplicate_of)
  ix$n_countries_missing[dup] <- dg$n_countries_missing[match(ix$duplicate_of[dup], dg$moderator)]
  ix$n_pa_missing[dup] <- dg$n_pa_missing[match(ix$duplicate_of[dup], dg$moderator)]
  if (anyNA(ix$n_pa_missing) || any(ix$n_pa + ix$n_pa_missing != N_PA) ||
      any(ix$n_countries + ix$n_countries_missing != N_CO) ||
      any(ix$n_pa_low + ix$n_pa_high != ix$n_pa) ||
      any(ix$n_countries_low + ix$n_countries_high != ix$n_countries)) {
    stop("The moderator ledgers do not reconcile with the main sample.")
  }
  md <- data.frame(
    block = "Country moderators, median split", analysis = ix$display_label,
    grouping = ifelse(ix$moderator == "polity2_regime", "Autocracies versus democracies",
                      "At or below versus above the country median"),
    n_groups = 2L, n_pa = ix$n_pa,
    n_countries = ix$n_countries, n_pa_smallest_group = pmin(ix$n_pa_low, ix$n_pa_high),
    n_pa_largest_group = pmax(ix$n_pa_low, ix$n_pa_high), n_pa_not_used = ix$n_pa_missing,
    note = ifelse(dup, "same country partition as Any GBFF funding; not displayed", ""),
    moderator = ix$moderator, n_countries_low = ix$n_countries_low,
    n_countries_high = ix$n_countries_high, n_pa_low = ix$n_pa_low, n_pa_high = ix$n_pa_high,
    n_countries_missing = ix$n_countries_missing, displayed = ix$display_in_figure,
    polity = polity, stringsAsFactors = FALSE)

  # Alternative splits: one ledger row per (analysis, moderator, cutoff).
  sp  <- rd("moderators.splits")
  spl <- sp %>% group_by(analysis, moderator, cutoff) %>%
    summarise(display_label = first(display_label), n_groups = n(), pa = sum(n_pa),
              co = sum(n_countries), pa_min = min(n_pa), pa_max = max(n_pa),
              co_min = min(n_countries), .groups = "drop")
  if (any(spl$pa > N_PA) || any(spl$co > N_CO)) {
    stop("An alternative split covers more PAs or countries than the main sample.")
  }
  alt_label <- c(terciles = "Terciles", quintiles = "Quintiles",
                 `literature cutoff` = "Literature cutoffs", polity5 = "Democracy score")
  if (!all(spl$analysis %in% names(alt_label))) stop("An alternative-split analysis has no label.")
  sr <- data.frame(
    block = "Country moderators, alternative splits",
    analysis = sprintf("%s: %s", alt_label[spl$analysis], spl$display_label),
    grouping = spl$cutoff, n_groups = spl$n_groups, n_pa = spl$pa, n_countries = spl$co,
    n_pa_smallest_group = spl$pa_min, n_pa_largest_group = spl$pa_max,
    n_pa_not_used = N_PA - spl$pa,
    note = ifelse(spl$n_groups < 2L, "the moderator's ties leave no split at these quantiles", ""),
    moderator = spl$moderator, n_countries_smallest_group = spl$co_min,
    split_family = unname(alt_label[spl$analysis]), stringsAsFactors = FALSE)

  out <- bind_rows(an, md, sr)
  out$main_sample_n_pa <- N_PA; out$main_sample_n_countries <- N_CO
  write.csv(out, OUT_CSV, row.names = FALSE)
  write.table(out[out$block != "Country moderators, alternative splits",
                  c("block", "analysis", "n_groups", "n_pa", "n_countries",
                    "n_pa_smallest_group", "n_pa_largest_group", "n_pa_not_used")],
              sep = "\t", row.names = FALSE, quote = FALSE)

  # One summary row per family of moderator splits, for the table.
  fam <- function(label, x, co_min) data.frame(
    analysis = label, splits = nrow(x), groups = paste(sort(unique(x$n_groups)), collapse = " or "),
    pa = rng(x$n_pa), countries = rng(x$n_countries),
    group_pa = paste0(int(min(x$n_pa_smallest_group)), "--", int(max(x$n_pa_largest_group))),
    smallest_group_countries = min(co_min), unused = rng(x$n_pa_not_used), stringsAsFactors = FALSE)
  # The Polity5 partitions are counted with their own family of splits below.
  shown <- md[md$displayed & !md$polity, ]
  ok <- sr[sr$n_groups >= 2L, ]
  fams <- bind_rows(
    fam("Median split", shown, pmin(shown$n_countries_low, shown$n_countries_high)),
    bind_rows(lapply(unname(alt_label), function(f) {
      x <- ok[ok$split_family == f, ]
      fam(f, x, x$n_countries_smallest_group)
    })))
  cat("\n"); write.table(fams, sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("  not split: %s\n", paste(sr$analysis[sr$n_groups < 2L], collapse = "; ")))
}

#################################
### table fragments #############
#################################
{
  a <- out[out$block %in% c("Pooled", "Subgroups", "Geography"), ]
  body <- character(0)
  for (b in unique(a$block)) {
    o <- a[a$block == b, ]
    body <- c(body, sprintf("\\multicolumn{6}{l}{\\textit{%s}} \\\\", b),
              sprintf("\\quad %s & %s & %s & %s & %s & %s \\\\", o$analysis, int(o$n_groups),
                      int(o$n_pa), int(o$n_countries),
                      ifelse(o$n_groups == 1L, "", paste0(int(o$n_pa_smallest_group), "--",
                                                          int(o$n_pa_largest_group))),
                      int(o$n_pa_not_used)))
  }
  body <- c(body, "\\multicolumn{6}{l}{\\textit{Country moderators}} \\\\",
            sprintf("\\quad %s (%d splits) & %s & %s & %s & %s & %s \\\\", fams$analysis, fams$splits,
                    fams$groups, fams$pa, fams$countries, fams$group_pa, fams$unused))
  body[length(body)] <- sub(" \\\\\\\\$", "", body[length(body)])
  writeLines(c(
    paste0("{\\shortstack{(1)\\\\Analysis}} & {\\shortstack{(2)\\\\Groups}}",
           " & {\\shortstack{(3)\\\\Protected\\\\areas}} & {\\shortstack{(4)\\\\Countries}}",
           " & {\\shortstack{(5)\\\\PAs per group,\\\\smallest--largest}}",
           " & {\\shortstack{(6)\\\\PAs not\\\\used}} \\\\"),
    "\\midrule", body), paste0(TB, "analyses.tex"))

  o <- md[md$displayed, ]
  body <- sprintf("%s & %s & %s & %s & %s & %s & %s & %s \\\\", o$analysis, int(o$n_countries),
                  int(o$n_countries_low), int(o$n_countries_high), int(o$n_pa_low),
                  int(o$n_pa_high), int(o$n_countries_missing), int(o$n_pa_not_used))
  body[length(body)] <- sub(" \\\\\\\\$", "", body[length(body)])
  writeLines(c(
    paste0("{\\shortstack{(1)\\\\Moderator}} & {\\shortstack{(2)\\\\Countries}}",
           " & {\\shortstack{(3)\\\\Countries,\\\\low}} & {\\shortstack{(4)\\\\Countries,\\\\high}}",
           " & {\\shortstack{(5)\\\\PAs,\\\\low}} & {\\shortstack{(6)\\\\PAs,\\\\high}}",
           " & {\\shortstack{(7)\\\\Countries\\\\without data}}",
           " & {\\shortstack{(8)\\\\PAs\\\\without data}} \\\\"),
    "\\midrule", body), paste0(TB, "moderators.tex"))
  cat(sprintf("\n  Wrote %s\n  Wrote %sanalyses.tex\n  Wrote %smoderators.tex\n", OUT_CSV, TB, TB))
}
