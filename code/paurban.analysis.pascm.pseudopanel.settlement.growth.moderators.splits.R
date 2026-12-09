################################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.moderators.splits.R ##
### Split diagnostics and alternative splits of the national moderators ########
################################################################################
#
# Purpose: Appendix checks around the median split of the national moderators,
#          all on the shared summed-gap estimand (pascm_summed_gap() in the
#          config) with countries as bootstrap blocks and every group of a split
#          evaluated on the same draws:
#          (a) the distribution of each moderator across countries and the
#              support on each side of its median;
#          (b) low / middle / high terciles for all 13 moderators;
#          (c) country quintiles for the four political measures;
#          (d) literature-based cutoffs for those four measures;
#          (e) the Polity5 score for 2000 as an alternative institutional
#              measure, split at its median and at the conventional regime
#              cutoffs, the latter also without Kazakhstan.
#          The median split stays the main specification.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#          data/external/polity5/p5v2018.xls
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.moderators.diagnostics.csv
#          results/paurban.analysis.pascm.pseudopanel.settlement.growth.moderators.splits.csv
#          results/paurban.analysis.pascm.pseudopanel.settlement.growth.moderators.distributions.csv
#          pub/tables/tab.pascm.pseudopanel.settlement.growth.moderators.diagnostics.tex
#          pub/tables/tab.pascm.pseudopanel.settlement.growth.moderators.cutoffs.tex
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.moderators.distributions.pdf
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.moderators.terciles.pdf
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.moderators.bins.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(fst)
  library(ggplot2)
  library(readxl)
  library(countrycode)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  SEED <- 20260728L
  BOOT <- 1000L
  MAX_NRMSE <- 1
  POLITY_YEAR <- 2000L
  POLITY_MD5  <- "036d1a3232478536fd763c9f329ee22a"

  IN_PAIR   <- "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst"
  IN_POLITY <- "data/external/polity5/p5v2018.xls"
  R <- "results/paurban.analysis.pascm.pseudopanel.settlement.growth.moderators."
  OUT_DIAG   <- paste0(R, "diagnostics.csv")
  OUT_SPLITS <- paste0(R, "splits.csv")
  OUT_DISTR  <- paste0(R, "distributions.csv")
  TB <- "pub/tables/tab.pascm.pseudopanel.settlement.growth.moderators."
  FG <- "pub/figures/fig.pascm.pseudopanel.settlement.growth.moderators."

  FAMILY <- c(
    GDP2000 = "GDP (aggregate, 2000)", GDP_growth2000 = "GDP growth (2000)",
    Pop_growth_rate2000 = "Population growth (2000)",
    Employ_agr2000 = "Agricultural employment (2000)", PPP_avg = "Poverty rate (mean)",
    Political_stab2000 = "Political stability (2000)", Rule_of_law2000 = "Rule of law (2000)",
    state_cap2000 = "State capacity (2000)", Liberal2000 = "Liberal institutions (2000)",
    DEV = "Development index",
    PRESS = "Growth-pressure index", POL_cap = "Capacity/stability index",
    POL_rule = "Rule/rights index")
  POLITICAL <- c("Political_stab2000", "Rule_of_law2000", "state_cap2000", "Liberal2000")
}

#################################
### main sample #################
#################################
{
  cat("=== Moderator split diagnostics and alternative splits ===\n")
  if (!file.exists(IN_POLITY)) {
    stop("The Polity5 file is missing: ", IN_POLITY, ". Download p5v2018.xls from the ",
         "Center for Systemic Peace (see data/README.md) and place it there.")
  }
  if (unname(tools::md5sum(IN_POLITY)) != POLITY_MD5) {
    stop("The Polity5 file is not the vintage this script was written against.")
  }
  d <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "k", "y", "gap_ascm", "gid_0",
                                     "sd_pre", "nrmse_ascm", "flat_pre", names(FAMILY))) %>%
    filter(arm == 1L)
  u   <- d[!duplicated(d$pair_id), c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm")]
  scr <- papanel_pre_fit_screen(u, max_nrmse = MAX_NRMSE, require_pre_var = TRUE)
  d   <- d[d$pair_id %in% u$pair_id[scr$keep], ]
  d$cf <- d$y - d$gap_ascm; d$post <- d$k >= 0L

  ct <- d %>% group_by(gid_0) %>%
    summarise(n_pa = n_distinct(pair_id), across(all_of(names(FAMILY)), ~ first(.x)),
              .groups = "drop")

  # Polity5: the 2000 score. Two codes need a manual match for that year: Sudan,
  # and the Federal Republic of Yugoslavia, which covered Serbia and Montenegro.
  px <- read_excel(IN_POLITY)
  px <- px[px$year == POLITY_YEAR, c("ccode", "country", "polity2")]
  px$iso3 <- suppressWarnings(countrycode(px$ccode, "p5n", "iso3c",
                                          custom_match = c(`625` = "SDN", `347` = "SRB")))
  px <- rbind(px, transform(px[px$ccode == 347, ], iso3 = "MNE"))
  if (anyDuplicated(stats::na.omit(px$iso3))) stop("Polity5 maps two rows to one country.")
  ct$polity2 <- px$polity2[match(ct$gid_0, px$iso3)]
  cat(sprintf("  %s PAs in %d countries; Polity5 %d available for %d countries (%s PAs without)\n",
              fmt_n(sum(ct$n_pa)), nrow(ct), POLITY_YEAR, sum(!is.na(ct$polity2)),
              fmt_n(sum(ct$n_pa[is.na(ct$polity2)]))))

  # One split -> one ledger block. `g` is a country-level factor (NA drops the
  # country); every level is evaluated on the same country draws.
  split_rows <- function(analysis, moderator, g, cutoff_text, value = NULL) {
    keep <- !is.na(g)
    rg   <- g[match(d$gid_0, ct$gid_0)]
    rr   <- !is.na(rg)
    set.seed(SEED)
    sg <- pascm_summed_gap(d$gap_ascm[rr], d$cf[rr], d$post[rr], d$gid_0[rr],
                           group = droplevels(rg[rr]), boot = BOOT, joint = TRUE)
    bs  <- attr(sg, "boot_share")
    lev <- sg$group
    out <- data.frame(
      analysis = analysis, moderator = moderator, group = lev, cutoff = cutoff_text,
      n_countries = as.integer(table(droplevels(g[keep]))[lev]),
      n_pa = as.integer(tapply(ct$n_pa[keep], droplevels(g[keep]), sum)[lev]),
      group_median_value = if (is.null(value)) NA_real_ else
        as.numeric(tapply(value[keep], droplevels(g[keep]), stats::median)[lev]),
      share_pct = sg$share_pct, share_se_pct = sg$share_se_pct,
      share_ci_low_pct = sg$share_ci_low_pct, share_ci_high_pct = sg$share_ci_high_pct,
      p_value = sg$p_value, total_km2 = sg$total_m2 / 1e6,
      counterfactual_km2 = sg$cf_total_m2 / 1e6,
      contrast = NA_character_, contrast_pp = NA_real_, contrast_se_pp = NA_real_,
      contrast_p = NA_real_, stringsAsFactors = FALSE)
    if (length(lev) >= 2L) {
      hi <- lev[length(lev)]; lo <- lev[1L]
      dl <- sg$share_pct[length(lev)] - sg$share_pct[1L]
      se <- stats::sd(bs[, hi] - bs[, lo], na.rm = TRUE)
      out$contrast[length(lev)] <- sprintf("%s minus %s", hi, lo)
      out$contrast_pp[length(lev)] <- dl
      out$contrast_se_pp[length(lev)] <- se
      out$contrast_p[length(lev)] <- 2 * stats::pnorm(-abs(dl / se))
    }
    out
  }
}

#################################
### (a) distributions ###########
#################################
{
  diag <- bind_rows(lapply(names(FAMILY), function(m) {
    x <- ct[[m]]; ok <- is.finite(x); v <- x[ok]; med <- stats::median(v)
    data.frame(
      moderator = m, display_label = FAMILY[[m]], n_countries = sum(ok),
      n_countries_missing = sum(!ok), n_pa_missing = sum(ct$n_pa[!ok]),
      min = min(v), q25 = unname(stats::quantile(v, 0.25)), median = med,
      mean = mean(v), q75 = unname(stats::quantile(v, 0.75)), max = max(v),
      skewness = mean((v - mean(v))^3) / stats::sd(v)^3,
      share_at_median_pct = 100 * mean(v == med),
      share_at_minimum_pct = 100 * mean(v == min(v)),
      n_distinct_values = length(unique(v)),
      n_countries_low = sum(v <= med), n_countries_high = sum(v > med),
      n_pa_low = sum(ct$n_pa[ok][v <= med]), n_pa_high = sum(ct$n_pa[ok][v > med]),
      stringsAsFactors = FALSE)
  }))
  diag$pa_share_low_pct <- 100 * diag$n_pa_low / (diag$n_pa_low + diag$n_pa_high)
  write.csv(diag, OUT_DIAG, row.names = FALSE)

  show <- diag[, c("moderator", "n_countries", "median", "skewness", "share_at_median_pct",
                   "share_at_minimum_pct", "n_countries_low", "n_countries_high",
                   "n_pa_low", "n_pa_high")]
  num <- vapply(show, is.numeric, logical(1))
  show[num] <- lapply(show[num], function(z) signif(z, 3))
  cat("\n=== (a) Distributions and median-split support ===\n")
  write.table(show, sep = "\t", row.names = FALSE, quote = FALSE)

  long <- bind_rows(lapply(names(FAMILY), function(m) {
    data.frame(label = FAMILY[[m]], value = ct[[m]], median = stats::median(ct[[m]], na.rm = TRUE))
  }))
  # The country values the distributions figure draws, one row per country and
  # moderator, with the number of main-sample PAs of the country.
  write.csv(bind_rows(lapply(names(FAMILY), function(m) {
    data.frame(moderator = m, label = FAMILY[[m]], gid_0 = as.character(ct$gid_0),
               n_pa = ct$n_pa, value = ct[[m]],
               median = stats::median(ct[[m]], na.rm = TRUE))
  })), OUT_DISTR, row.names = FALSE)
  long$label <- factor(long$label, levels = unname(FAMILY))
  p <- ggplot(long[is.finite(long$value), ], aes(x = value)) +
    geom_histogram(bins = 25, fill = "grey70", colour = "grey45", linewidth = 0.2) +
    geom_vline(aes(xintercept = median), colour = "#D55E00", linewidth = 0.5) +
    facet_wrap(vars(label), scales = "free", ncol = 4) +
    labs(x = "Country value (median in orange)", y = "Countries") +
    theme_bw(base_size = 7.5) +
    theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 6.5),
          axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(paste0(FG, "distributions.pdf"), p, units = "cm", width = FIG_WIDTH_CM,
         height = 17, device = FIG_DEVICE)
}

#################################
### (b)-(e) alternative splits ##
#################################
{
  q_groups <- function(x, n, labels) {
    br <- unique(stats::quantile(x, seq(0, 1, length.out = n + 1L), na.rm = TRUE, names = FALSE))
    if (length(br) < 3L) return(factor(ifelse(is.na(x), NA, "all")))
    g <- cut(x, breaks = br, include.lowest = TRUE)
    lv <- if (nlevels(g) == n) labels else paste0("group ", seq_len(nlevels(g)), " of ", nlevels(g))
    factor(lv[as.integer(g)], levels = lv)
  }

  ter <- bind_rows(lapply(names(FAMILY), function(m) {
    g <- q_groups(ct[[m]], 3L, c("Low", "Middle", "High"))
    split_rows("terciles", m, g, "country terciles", ct[[m]])
  }))
  bin <- bind_rows(lapply(POLITICAL, function(m) {
    g <- q_groups(ct[[m]], 5L, paste0("Q", 1:5))
    split_rows("quintiles", m, g, "country quintiles", ct[[m]])
  }))

  two <- function(x, cut, lo, hi) factor(ifelse(is.na(x), NA, ifelse(x > cut, hi, lo)), levels = c(lo, hi))
  sd1 <- function(m) mean(ct[[m]], na.rm = TRUE) - stats::sd(ct[[m]], na.rm = TRUE)
  LIT <- list(
    Liberal2000 = list(cut = 0.5, text = "0.5 (V-Dem regime typology)"),
    Political_stab2000 = list(cut = -1, text = "-1 (fragility threshold)"),
    Rule_of_law2000 = list(cut = sd1("Rule_of_law2000"), text = "one SD below the country mean"),
    state_cap2000 = list(cut = sd1("state_cap2000"), text = "one SD below the country mean"))
  # the cutoff label carries the numeric value only where the text does not already state it
  lit_label <- function(m) if (grepl("^-?[0-9.]+ ", LIT[[m]]$text)) LIT[[m]]$text else
    sprintf("%s (%.3g)", LIT[[m]]$text, LIT[[m]]$cut)
  lit <- bind_rows(lapply(names(LIT), function(m) {
    split_rows("literature cutoff", m, two(ct[[m]], LIT[[m]]$cut, "At or below", "Above"),
               lit_label(m), ct[[m]])
  }))

  pm  <- stats::median(ct$polity2, na.rm = TRUE)
  pol <- bind_rows(
    split_rows("polity5", "polity2", two(ct$polity2, pm, "At or below median", "Above median"),
               sprintf("median %g, ties low", pm), ct$polity2),
    split_rows("polity5", "polity2", two(ct$polity2, 5, "Not a democracy (<= 5)", "Democracy (>= 6)"),
               "democracy at +6 or above", ct$polity2),
    split_rows("polity5", "polity2",
               factor(as.character(cut(ct$polity2, c(-11, -6, 5, 10),
                                       labels = c("Autocracy (<= -6)", "Anocracy (-5 to 5)", "Democracy (>= 6)"))),
                      levels = c("Autocracy (<= -6)", "Anocracy (-5 to 5)", "Democracy (>= 6)")),
               "autocracy / anocracy / democracy", ct$polity2),
    # The same three classes without Kazakhstan, the country that drives the
    # autocracy estimate (its gap alone exceeds the summed gap of that class).
    split_rows("polity5", "polity2",
               factor(ifelse(ct$gid_0 == "KAZ", NA, as.character(cut(
                 ct$polity2, c(-11, -6, 5, 10),
                 labels = c("Autocracy (<= -6)", "Anocracy (-5 to 5)", "Democracy (>= 6)")))),
                 levels = c("Autocracy (<= -6)", "Anocracy (-5 to 5)", "Democracy (>= 6)")),
               "autocracy / anocracy / democracy, without Kazakhstan", ct$polity2))
  splits <- bind_rows(ter, bin, lit, pol)
  splits$display_label <- ifelse(splits$moderator == "polity2", "Democracy score (2000)",
                                 FAMILY[splits$moderator])
  splits$uncertainty <- sprintf("joint country block bootstrap, %d replicates, seed %d", BOOT, SEED)
  write.csv(splits, OUT_SPLITS, row.names = FALSE)

  pr <- function(x, title) {
    cat(sprintf("\n=== %s ===\n", title))
    s <- x[, c("moderator", "group", "n_countries", "n_pa", "share_pct", "share_se_pct",
               "contrast_pp", "contrast_se_pp", "contrast_p")]
    num <- vapply(s, is.numeric, logical(1)); s[num] <- lapply(s[num], function(z) round(z, 2))
    write.table(s, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
  }
  pr(ter[!is.na(ter$contrast_pp), ], "(b) Terciles: High minus Low")
  pr(bin, "(c) Quintiles, political measures")
  pr(lit, "(d) Literature cutoffs")
  pr(pol, "(e) Polity5")
  cat(sprintf("\n  correlation of Polity5 with liberal institutions across countries: %.3f\n",
              stats::cor(ct$polity2, ct$Liberal2000, use = "complete.obs")))
}

#################################
### tables and figures ##########
#################################
{
  # "{,}" keeps the thousands separator tight inside math mode
  g3 <- function(x) gsub(",", "{,}", formatC(signif(x, 3), format = "fg", digits = 3, big.mark = ","),
                         fixed = TRUE)
  f1 <- function(x) formatC(x, format = "f", digits = 1, big.mark = ",")
  int <- function(x) formatC(x, format = "d", big.mark = ",")
  rows <- sprintf("%s & %d & $%s$ & $%s$ & %s & %s & %d / %d & %s / %s \\\\",
                  diag$display_label, diag$n_countries, g3(diag$median), f1(diag$skewness),
                  f1(diag$share_at_median_pct), f1(diag$share_at_minimum_pct),
                  diag$n_countries_low, diag$n_countries_high, int(diag$n_pa_low), int(diag$n_pa_high))
  rows[length(rows)] <- sub(" \\\\\\\\$", "", rows[length(rows)])
  writeLines(c(
    paste0("{\\shortstack{(1)\\\\Moderator}} & {\\shortstack{(2)\\\\Countries}} & {\\shortstack{(3)\\\\Median}}",
           " & {\\shortstack{(4)\\\\Skewness}} & {\\shortstack{(5)\\\\At the\\\\median (\\%)}}",
           " & {\\shortstack{(6)\\\\At the\\\\minimum (\\%)}} & {\\shortstack{(7)\\\\Countries\\\\Low / High}}",
           " & {\\shortstack{(8)\\\\PAs\\\\Low / High}} \\\\"),
    "\\midrule", rows), paste0(TB, "diagnostics.tex"))

  # Figure 5 and the Low/High figure show both median groups and the two regime endpoints.
  # The full numerical sensitivity results, including all these estimates, remain in OUT_SPLITS.
  regimes <- "autocracy / anocracy / democracy"
  democracy <- "Democracy (>= 6)"
  middle <- "Anocracy (-5 to 5)"
  cz <- bind_rows(lit, pol) %>%
    filter(cutoff != sprintf("median %g, ties low", pm),
           cutoff != regimes | group == middle)
  cz$display_label <- ifelse(cz$moderator == "polity2", "Democracy score (2000)", FAMILY[cz$moderator])
  repeated_share <- cz$moderator == "polity2" &
    (cz$group == democracy | (cz$cutoff == paste0(regimes, ", without Kazakhstan") & cz$group == middle))
  cz$share_text <- ifelse(repeated_share, "", sprintf("$%s$", f1(cz$share_pct)))
  # Excluding Kazakhstan changes the resampling distribution even for groups whose point estimate is fixed.
  cz$se_text <- ifelse(cz$group == democracy & cz$cutoff == "democracy at +6 or above",
                       "", sprintf("$(%s)$", f1(cz$share_se_pct)))
  key <- paste(cz$analysis, cz$moderator, cz$cutoff)
  body <- character(0)
  for (k in unique(key)) {
    o <- cz[key == k, ]
    body <- c(body, sprintf("\\multicolumn{6}{l}{\\textit{%s: %s}} \\\\", o$display_label[1L],
                            gsub("<=", "$\\\\leq$", gsub(">=", "$\\\\geq$", o$cutoff[1L]))))
    body <- c(body, sprintf("\\quad %s & %d & %s & %s & %s & %s \\\\",
                            gsub("<=", "$\\\\leq$", gsub(">=", "$\\\\geq$", o$group)),
                            o$n_countries, int(o$n_pa), o$share_text, o$se_text,
                            ifelse(is.na(o$contrast_pp), "",
                                   sprintf("$%s$ $(%s)$", f1(o$contrast_pp), f1(o$contrast_se_pp)))))
  }
  body[length(body)] <- sub(" \\\\\\\\$", "", body[length(body)])
  writeLines(c(
    paste0("{\\shortstack{(1)\\\\Group}} & {\\shortstack{(2)\\\\Countries}} & {\\shortstack{(3)\\\\PAs}}",
           " & {\\shortstack{(4)\\\\Share of\\\\counterfactual (\\%)}} & {\\shortstack{(5)\\\\Standard\\\\error}}",
           " & {\\shortstack{(6)\\\\Top minus bottom\\\\group (pp)}} \\\\"),
    "\\midrule", body), paste0(TB, "cutoffs.tex"))

  tp <- ter
  tp$display_label <- factor(FAMILY[tp$moderator], levels = rev(unname(FAMILY)))
  tp$group <- factor(tp$group, levels = unique(c("Low", "Middle", "High", tp$group)))
  p <- ggplot(tp, aes(x = share_pct, y = display_label, shape = group, colour = group)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.4) +
    geom_linerange(aes(xmin = share_ci_low_pct, xmax = share_ci_high_pct),
                   position = position_dodge(width = 0.6), linewidth = 0.4) +
    geom_point(position = position_dodge(width = 0.6), size = 1.8) +
    coord_cartesian(xlim = c(-100, 100)) +
    labs(x = "Change in settlement growth after designation (%)", y = NULL, shape = NULL, colour = NULL) +
    theme_minimal(base_size = 9) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          legend.position = "bottom", axis.text.y = element_text(colour = "black"))
  ggsave(paste0(FG, "terciles.pdf"), p, units = "cm", width = FIG_WIDTH_CM, height = 13,
         device = FIG_DEVICE)

  bp <- bin
  bp$display_label <- factor(FAMILY[bp$moderator], levels = FAMILY[POLITICAL])
  p <- ggplot(bp, aes(x = group_median_value, y = share_pct)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.4) +
    geom_linerange(aes(ymin = share_ci_low_pct, ymax = share_ci_high_pct), linewidth = 0.45) +
    geom_line(linewidth = 0.4, colour = "grey40") + geom_point(size = 2) +
    facet_wrap(vars(display_label), scales = "free_x", ncol = 2) +
    scale_x_continuous(expand = expansion(mult = 0.14)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
    labs(x = "Median value of the country quintile",
         y = "Change in settlement growth after designation (%)") +
    theme_bw(base_size = 8.5) + theme(panel.grid.minor = element_blank())
  ggsave(paste0(FG, "bins.pdf"), p, units = "cm", width = FIG_WIDTH_CM, height = 13,
         device = FIG_DEVICE)
  cat(sprintf("\n  Wrote %s\n  Wrote %s\n  Wrote 2 table fragments and 3 figures\n=== Done in %s ===\n",
              OUT_DIAG, OUT_SPLITS, elapsed_min(t_start)))
}
