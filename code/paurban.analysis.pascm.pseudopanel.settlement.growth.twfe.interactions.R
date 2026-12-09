###############################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.interactions.R ##
### COUNTRY-MEDIAN SUMMED-GAP MODERATOR CONTRASTS                           ##
###############################################################################
#
# Purpose: For each of the canonical 17 country fields carried by the
#          settlement-growth pseudopanel, split countries at the ordinary
#          median (ties assigned Low) and report the shared summed-gap estimand
#          (pascm_summed_gap() in the config) for the Low and High groups: each
#          group's summed post-designation gap as a percentage of its summed
#          post-designation augmented-synthetic outcome, plus the High-minus-Low
#          contrast in percentage points.
#
#          Two partitions on the Polity5 score for 2000 are estimated the same
#          way: its median split, and democracies against autocracies.
#
#          Both groups are evaluated on the same country block-bootstrap draws,
#          so the contrast's standard error carries their dependence. These
#          p-values are nominal: the family-wise test across the 15 displayed
#          contrasts is a separate step.
#
#          This is a fitted-counterfactual heterogeneity benchmark, not
#          independent causal validation. It treats the fitted ASCM weights as
#          known. The historical `twfe.interactions` basename is retained for
#          path compatibility.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#          data/external/polity5/p5v2018.xls
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.
#            twfe.interactions.csv
#          results/paurban.analysis.pascm.pseudopanel.settlement.growth.
#            twfe.interactions.html
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.
#            twfe.interactions.contrasts.pdf   (main text: High-minus-Low only)
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.
#            twfe.interactions.pdf             (supplement: Low and High effects)

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(fixest)
  library(ggplot2)
  library(readxl)
  library(countrycode)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  N_THREADS       <- 10L
  SEED            <- 20260728L
  BOOT            <- 1000L
  Z_95            <- qnorm(0.975)
  REQUIRE_PRE_VAR <- TRUE
  MAX_NRMSE       <- 1
  FIG_HEIGHT_CM   <- 14.2
  FIG_CONTRASTS_HEIGHT_CM <- 9.5

  MODERATORS <- countryvar_interface_names
  if (length(MODERATORS) != 17L || anyDuplicated(MODERATORS)) {
    stop("The moderator interface must contain 17 unique fields.")
  }

  paths$pascmg_panel <- file.path(
    paths$store_dir,
    "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  paths$interactions_csv <- file.path(
    paths$results_dir,
    "paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.interactions.csv")
  paths$interactions_html <- file.path(
    paths$results_dir,
    "paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.interactions.html")
  paths$interactions_fig <- file.path(
    paths$figures_dir,
    "fig.pascm.pseudopanel.settlement.growth.twfe.interactions.pdf")
  paths$interactions_fig_contrasts <- file.path(
    paths$figures_dir,
    "fig.pascm.pseudopanel.settlement.growth.twfe.interactions.contrasts.pdf")

  # Display order is conceptual rather than coefficient-ranked. Raw economic
  # and demographic measures come first, followed by governance and funding.
  # The four derived economic/policy indices are separated at the bottom.
  MODERATOR_DISPLAY_ORDER <- c(
    "GDP2000", "GDP_growth2000", "Pop_growth_rate2000", "Employ_agr2000",
    "PPP_avg", "Political_stab2000", "Rule_of_law2000", "state_cap2000",
    "Liberal2000", "Exp_env", "GBF_GEF", "Total_GBF_GEF", "Total_GEF",
    "DEV", "PRESS", "POL_cap", "POL_rule")
  MODERATOR_LABELS <- c(
    GDP2000 = "GDP (aggregate, 2000)",
    GDP_growth2000 = "GDP growth (2000)",
    Pop_growth_rate2000 = "Population growth (2000)",
    Employ_agr2000 = "Agricultural employment (2000)",
    PPP_avg = "Poverty rate (mean)",
    Political_stab2000 = "Political stability (2000)",
    Rule_of_law2000 = "Rule of law (2000)",
    state_cap2000 = "State capacity (2000)",
    Liberal2000 = "Liberal institutions (2000)",
    Exp_env = "Environmental-protection spending",
    GBF_GEF = "Any GBFF funding",
    Total_GBF_GEF = "Total GBFF funding",
    Total_GEF = "Total GEF funding",
    DEV = "Development index",
    PRESS = "Growth-pressure index",
    POL_cap = "Capacity/stability index",
    POL_rule = "Rule/rights index")
  if (!setequal(MODERATOR_DISPLAY_ORDER, MODERATORS) ||
      !setequal(names(MODERATOR_LABELS), MODERATORS)) {
    stop("Figure order and labels must cover the canonical 17 moderators exactly.")
  }

  # Both GBFF variables have a country median of zero in the live sample and
  # therefore induce the same positive-versus-zero partition. Preserve both in
  # the canonical ledger, but display that partition only once.
  DISPLAY_DUPLICATE_OF <- c(Total_GBF_GEF = "GBF_GEF")
  # The four conservation-funding fields are still estimated and kept in the
  # ledger, but they are neither displayed nor tested: the
  # paper focuses on the political and the economic context, and these fields
  # are measured during or after the study period, not at the 2000 baseline.
  DISPLAY_EXCLUDED <- c("Exp_env", "GBF_GEF", "Total_GBF_GEF", "Total_GEF")
  DISPLAY_MODERATORS <- setdiff(MODERATOR_DISPLAY_ORDER, DISPLAY_EXCLUDED)
  if (length(DISPLAY_MODERATORS) != 13L) {
    stop("The figure must contain 13 moderator partitions.")
  }

  # Two partitions on the Polity5 score for 2000 are estimated, displayed and
  # tested with those 13: its median split, and democracies (a
  # score of +6 or above, High) against autocracies (-6 or below, Low). The
  # score is not part of the pseudopanel's country interface, so it is read
  # from the Polity5 file, with the same country match as the splits script.
  POLITY_YEAR      <- 2000L
  POLITY_MD5       <- "036d1a3232478536fd763c9f329ee22a"
  POLITY_DEMOCRACY <- 6
  POLITY_AUTOCRACY <- -6
  paths$polity5    <- "data/external/polity5/p5v2018.xls"
  # The rows are labelled by what the score measures; Polity5 is the source.
  POLITY_LABELS <- c(
    polity2 = "Democracy score (2000)",
    polity2_regime = "Democracies vs autocracies (2000)")
  PARTITIONS   <- c(MODERATORS, names(POLITY_LABELS))
  ROW_LABELS   <- c(MODERATOR_LABELS, POLITY_LABELS)
  FIG_ECONOMIC  <- c("GDP2000", "GDP_growth2000", "Pop_growth_rate2000",
                     "Employ_agr2000", "PPP_avg")
  FIG_POLITICAL <- c("Political_stab2000", "Rule_of_law2000", "state_cap2000",
                     "Liberal2000")
  FIG_INDICES   <- c("DEV", "PRESS", "POL_cap", "POL_rule")
  # Row order of the supplementary figure, top to bottom.
  DISPLAY_ROWS <- c(FIG_ECONOMIC, FIG_POLITICAL, names(POLITY_LABELS), FIG_INDICES)
  if (!setequal(DISPLAY_ROWS, c(DISPLAY_MODERATORS, names(POLITY_LABELS))) ||
      anyDuplicated(DISPLAY_ROWS)) {
    stop("The figure rows must be the 13 moderator partitions and the two Polity5 partitions.")
  }

  setFixest_nthreads(N_THREADS)
}

#################################
### helpers #####################
#################################
{
  html_escape <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    x <- gsub('"', "&quot;", x, fixed = TRUE)
    gsub("'", "&#39;", x, fixed = TRUE)
  }

  fmt_num <- function(x, digits = 1L) {
    formatC(x, format = "f", digits = digits, big.mark = ",")
  }

  fmt_p <- function(x) {
    ifelse(x < 0.001, "&lt;0.001", formatC(x, format = "f", digits = 3))
  }
}

#################################
### pseudopanel #################
#################################
{
  cat("=== Country-median summed-gap moderator contrasts ===\n")
  t1 <- proc.time()

  if (!file.exists(paths$pascmg_panel)) {
    stop("Settlement-growth pseudopanel not found: ", paths$pascmg_panel,
         "\n  Run code/paurban.data.pascm.pseudopanel.settlement.growth.R first.")
  }

  # The shared helper validates two-arm pair-year balance, one fit vintage, and
  # identity of all 17 country fields across arms, years, pairs and country.
  pan <- read_fst(paths$pascmg_panel)
  pa <- pascm_settlement_growth_pa_arm(pan)

  req <- c(
    "pair_id", "year", "k", "gap_ascm", "treat_post", "gid_0",
    "sd_pre", "nrmse_ascm", "sample", "spec", "pair_spec", "fit_run_id",
    MODERATORS)
  miss <- setdiff(req, names(pa))
  if (length(miss)) {
    stop("The PA arm is missing: ", paste(miss, collapse = ", "), ".")
  }
  if (anyDuplicated(pa[c("pair_id", "year")])) {
    stop("The asserted PA arm has duplicate (pair_id, year) rows.")
  }
  if (anyNA(pa[c("pair_id", "year", "k", "gap_ascm", "treat_post", "gid_0")])) {
    stop("The asserted PA arm carries NA in a key, outcome or treatment field.")
  }
  if (any(pa$treat_post != as.integer(pa$k >= 0L))) {
    stop("On the PA arm, treat_post is not identical to k >= 0.")
  }

  provenance_fields <- c("sample", "spec", "pair_spec", "fit_run_id")
  provenance_n <- vapply(pa[provenance_fields], function(z) {
    length(unique(z))
  }, integer(1))
  if (any(provenance_n != 1L)) {
    stop("The pseudopanel carries more than one value for: ",
         paste(provenance_fields[provenance_n != 1L], collapse = ", "), ".")
  }
  SAMPLE_LABEL <- unique(pa$sample)
  SPEC_LABEL   <- unique(pa$spec)
  PAIR_LABEL   <- unique(pa$pair_spec)
  FIT_RUN_ID   <- unique(pa$fit_run_id)
  INPUT_MD5    <- unname(tools::md5sum(paths$pascmg_panel))

  pair_diag <- pa[!duplicated(pa$pair_id),
                  c("pair_id", "sd_pre", "nrmse_ascm"), drop = FALSE]
  scr <- papanel_pre_fit_screen(
    pair_diag, max_nrmse = MAX_NRMSE, require_pre_var = REQUIRE_PRE_VAR)
  keep_pair <- pair_diag$pair_id[scr$keep]
  pa <- pa[pa$pair_id %in% keep_pair, , drop = FALSE]
  syn <- pan[pan$pair_id %in% keep_pair & pan$arm == 0L, , drop = FALSE]
  rm(pan)
  gc(verbose = FALSE)

  n_pa <- length(unique(pa$pair_id))
  n_year <- length(unique(pa$year))
  if (nrow(pa) != n_pa * n_year || nrow(syn) != nrow(pa) ||
      anyDuplicated(syn[c("pair_id", "year")])) {
    stop("The screened PA and synthetic arms are not balanced rectangular panels.")
  }

  # Polity5: the 2000 score. Two codes need a manual match for that year: Sudan,
  # and the Federal Republic of Yugoslavia, which covered Serbia and Montenegro.
  if (!file.exists(paths$polity5)) {
    stop("The Polity5 file is missing: ", paths$polity5, ". Download p5v2018.xls from the ",
         "Center for Systemic Peace (see data/README.md) and place it there.")
  }
  if (unname(tools::md5sum(paths$polity5)) != POLITY_MD5) {
    stop("The Polity5 file is not the vintage this script was written against.")
  }
  px <- read_excel(paths$polity5)
  px <- px[px$year == POLITY_YEAR, c("ccode", "country", "polity2")]
  px$iso3 <- suppressWarnings(countrycode(
    px$ccode, "p5n", "iso3c", custom_match = c(`625` = "SDN", `347` = "SRB")))
  px <- rbind(px, transform(px[px$ccode == 347, ], iso3 = "MNE"))
  if (anyDuplicated(stats::na.omit(px$iso3))) stop("Polity5 maps two rows to one country.")
  pa$polity2 <- px$polity2[match(pa$gid_0, px$iso3)]
  if (any(!is.na(pa$polity2) & abs(pa$polity2) > 10)) {
    stop("A Polity5 score for the sample is outside -10 to 10.")
  }
  # The regime partition reads the same score; its groups are set in the loop.
  pa$polity2_regime <- pa$polity2

  cat(sprintf("  %s rows = %s good-pre-fit PAs x %d years; %s countries\n",
              fmt_n(nrow(pa)), fmt_n(n_pa), n_year,
              fmt_n(length(unique(pa$gid_0)))))
  cat(sprintf("  Polity5 %d available for %d of them\n", POLITY_YEAR,
              length(unique(pa$gid_0[!is.na(pa$polity2)]))))
  cat("  estimand: summed post-designation gap over summed counterfactual, Low and High\n")
  cat(sprintf(paste0(
    "  split: ordinary median across available countries; ties Low; ",
    "bootstrap blocks: gid_0 (%s)\n"), elapsed_min(t1)))
}

#################################
### fits ########################
#################################
{
  cat(sprintf("\n=== %d separate Low/High summed-gap contrasts ===\n", length(PARTITIONS)))
  t2 <- proc.time()

  fit_rows <- vector("list", length(PARTITIONS))
  names(fit_rows) <- PARTITIONS
  split_high_countries <- vector("list", length(PARTITIONS))
  names(split_high_countries) <- PARTITIONS
  split_low_countries <- split_high_countries

  # Group of a country value: 1 = High, 0 = Low, 2 = neither. Every partition is
  # a median split with ties Low, except the Polity5 regime classes, where the
  # countries between autocracy and democracy belong to neither group. Those
  # countries stay in the bootstrap draws, as in the appendix table of the
  # Polity5 splits, so that the two report the same standard error.
  split_group <- function(mod, x, cut) {
    if (mod == "polity2_regime") {
      ifelse(x >= POLITY_DEMOCRACY, 1L, ifelse(x <= POLITY_AUTOCRACY, 0L, 2L))
    } else {
      as.integer(x > cut)
    }
  }

  for (i in seq_along(PARTITIONS)) {
    mod <- PARTITIONS[i]

    # Missing country values define model-specific samples and always remove
    # complete PA pairs. The shared pseudopanel guard already requires each
    # field to be single-valued within country, which is rechecked here.
    pair_ref <- pa[!duplicated(pa$pair_id),
                   c("pair_id", "gid_0", mod), drop = FALSE]
    ok <- is.finite(pair_ref[[mod]])
    if (!any(ok)) stop(mod, " is missing for every good-pre-fit PA.")
    country_n <- tapply(
      pair_ref[[mod]][ok], pair_ref$gid_0[ok],
      function(z) length(unique(z)))
    if (any(country_n != 1L)) {
      stop(mod, " is not single-valued within country.")
    }

    country_ref <- pair_ref[ok, c("gid_0", mod), drop = FALSE]
    country_ref <- country_ref[!duplicated(country_ref$gid_0), , drop = FALSE]
    mod_cut <- stats::median(country_ref[[mod]])
    if (!is.finite(mod_cut) || length(unique(country_ref[[mod]])) < 2L) {
      stop(mod, " has no usable cross-country variation.")
    }

    pair_ref$moderator_high <- NA_integer_
    pair_ref$moderator_high[ok] <- split_group(mod, pair_ref[[mod]][ok], mod_cut)
    country_group <- split_group(mod, country_ref[[mod]], mod_cut)
    n_low  <- sum(pair_ref$moderator_high[ok] == 0L)
    n_high <- sum(pair_ref$moderator_high[ok] == 1L)
    c_low  <- sum(country_group == 0L)
    c_high <- sum(country_group == 1L)
    if (n_low == 0L || n_high == 0L || c_low == 0L || c_high == 0L) {
      stop(mod, " country-median split leaves an empty PA or country group.")
    }
    split_high_countries[[mod]] <- sort(country_ref$gid_0[country_group == 1L])
    split_low_countries[[mod]]  <- sort(country_ref$gid_0[country_group == 0L])

    keep_i <- pair_ref$pair_id[ok]
    d <- pa[pa$pair_id %in% keep_i,
            c("pair_id", "year", "k", "y", "gap_ascm", "treat_post", "gid_0"),
            drop = FALSE]
    pair_i <- match(d$pair_id, pair_ref$pair_id)
    if (anyNA(pair_i)) stop("PA alignment failed for ", mod, ".")
    d$moderator_high <- pair_ref$moderator_high[pair_i]

    d_syn <- syn[syn$pair_id %in% keep_i,
                 c("pair_id", "year", "k", "y"), drop = FALSE]
    syn_i <- match(d_syn$pair_id, pair_ref$pair_id)
    if (anyNA(syn_i)) stop("Synthetic-arm alignment failed for ", mod, ".")
    d_syn$moderator_high <- pair_ref$moderator_high[syn_i]
    if (nrow(d_syn) != nrow(d) || anyNA(d$moderator_high) ||
        anyNA(d_syn$moderator_high)) {
      stop(mod, " does not retain balanced PA and synthetic arms.")
    }

    group_has_pre_post <- vapply(0:1, function(g) {
      setequal(unique(d$treat_post[d$moderator_high == g]), c(0L, 1L))
    }, logical(1))
    if (!all(group_has_pre_post)) {
      stop(mod, " leaves a group without both pre- and post-designation rows.")
    }

    # The same seed for every moderator: identical country partitions then get
    # identical draws, which the GBFF duplicate check below relies on.
    set.seed(SEED)
    sg <- pascm_summed_gap(
      d$gap_ascm, d$y - d$gap_ascm, d$k >= 0L, d$gid_0,
      group = factor(c("Low", "High", "Neither")[d$moderator_high + 1L],
                     levels = c("Low", "High", "Neither")),
      boot = BOOT, joint = TRUE, z = Z_95)
    bs <- attr(sg, "boot_share")
    if (!identical(sg$group[1:2], c("Low", "High")) || any(sg$cf_total_m2 <= 0) ||
        any(!is.finite(sg$share_pct)) || anyNA(bs)) {
      stop(mod, " has a non-positive summed counterfactual or an undefined share.")
    }
    delta    <- sg$share_pct[2L] - sg$share_pct[1L]
    delta_se <- stats::sd(bs[, "High"] - bs[, "Low"])
    delta_p  <- 2 * stats::pnorm(-abs(delta / delta_se))

    fit_rows[[i]] <- data.frame(
      order = i,
      moderator = mod,
      display_label = unname(ROW_LABELS[mod]),
      country_median = if (mod == "polity2_regime") NA_real_ else mod_cut,
      split_rule = if (mod == "polity2_regime") {
        sprintf(paste0(
          "Polity5 regime classes: a score of %+d or above is High, %+d or below ",
          "is Low; countries in between are in neither group"),
          POLITY_DEMOCRACY, POLITY_AUTOCRACY)
      } else {
        "ordinary median across available countries; ties assigned Low"
      },
      n_obs = sum(d$moderator_high != 2L),
      n_pa = n_low + n_high,
      n_pa_low = n_low,
      n_pa_high = n_high,
      n_countries = c_low + c_high,
      n_countries_low = c_low,
      n_countries_high = c_high,
      low_counterfactual_post_total_m2 = sg$cf_total_m2[1L],
      high_counterfactual_post_total_m2 = sg$cf_total_m2[2L],
      low_total_gap_m2 = sg$total_m2[1L],
      high_total_gap_m2 = sg$total_m2[2L],
      low_estimate = sg$share_pct[1L],
      low_se = sg$share_se_pct[1L],
      low_p = sg$p_value[1L],
      low_ci_low = sg$share_ci_low_pct[1L],
      low_ci_high = sg$share_ci_high_pct[1L],
      high_estimate = sg$share_pct[2L],
      high_se = sg$share_se_pct[2L],
      high_p = sg$p_value[2L],
      high_ci_low = sg$share_ci_low_pct[2L],
      high_ci_high = sg$share_ci_high_pct[2L],
      interaction_estimate = delta,
      interaction_se = delta_se,
      interaction_p = delta_p,
      interaction_ci_low = delta - Z_95 * delta_se,
      interaction_ci_high = delta + Z_95 * delta_se,
      display_in_figure = TRUE,
      duplicate_of = "",
      sample = SAMPLE_LABEL,
      outcome = "annual observed-minus-augmented-synthetic settlement-growth gap",
      unit = "percent of the group's summed post-designation augmented-synthetic outcome",
      raw_unit = "m2, summed over the group's post-designation PA-years",
      normalization = paste0(
        "100 * summed post-designation gap / summed post-designation ",
        "augmented-synthetic settlement growth, Low and High separately"),
      specification = "pascm_summed_gap(); no regression",
      estimand = paste0(
        "Low and High summed-gap shares; interaction is High minus Low in ",
        "percentage points"),
      uncertainty = paste0(
        "joint country block bootstrap (", BOOT, " replicates, seed ", SEED,
        "); symmetric normal 95% CI; fitted SCM weights treated as fixed; ",
        "nominal p-values"),
      scm_spec = SPEC_LABEL,
      pair_spec = PAIR_LABEL,
      fit_run_id = FIT_RUN_ID,
      input_pseudopanel_md5 = INPUT_MD5,
      stringsAsFactors = FALSE)

    cat(sprintf(
      "  [%02d/%d] %-20s High-Low %+7.2f pp (se %6.2f, p %.3g); ",
      i, length(PARTITIONS), mod, delta, delta_se, delta_p))
    cat(sprintf("Low %s/%d, High %s/%d PAs/countries\n",
                fmt_n(n_low), c_low, fmt_n(n_high), c_high))
  }

  out <- do.call(rbind, fit_rows)
  row.names(out) <- NULL
  if (nrow(out) != 19L || !identical(out$moderator, PARTITIONS)) {
    stop("The model summary does not cover the canonical 17 fields and the two ",
         "Polity5 partitions exactly once.")
  }

  duplicate_name <- names(DISPLAY_DUPLICATE_OF)
  source_name <- unname(DISPLAY_DUPLICATE_OF)
  if (!identical(
        split_high_countries[[duplicate_name]],
        split_high_countries[[source_name]])) {
    stop("The two GBFF fields no longer induce the same country partition.")
  }
  duplicate_check <- c(
    "low_counterfactual_post_total_m2", "high_counterfactual_post_total_m2", "low_estimate",
    "high_estimate", "interaction_estimate", "interaction_se")
  source_row <- out[out$moderator == source_name, duplicate_check]
  duplicate_row <- out[out$moderator == duplicate_name, duplicate_check]
  if (!isTRUE(all.equal(
    source_row, duplicate_row, tolerance = 1e-10, check.attributes = FALSE))) {
    stop("The two GBFF fields share a split but not identical estimates.")
  }
  out$display_in_figure[out$moderator == duplicate_name] <- FALSE
  out$duplicate_of[out$moderator == duplicate_name] <- source_name
  out$display_in_figure[out$moderator %in% DISPLAY_EXCLUDED] <- FALSE

  if (sum(out$display_in_figure) != 15L ||
      !setequal(out$moderator[out$display_in_figure], DISPLAY_ROWS)) {
    stop("The figure-display ledger does not contain the 15 displayed partitions.")
  }
  cat(sprintf("  completed in %s\n", elapsed_min(t2)))
}

#########################################
### adjustment for the family ###########
#########################################
{
  # Adjustment of the displayed High-minus-Low contrasts for their number. The
  # p-values come from permuting whole country profiles (same statistic, seed
  # and number of permutations as the permutation script) and are adjusted with
  # the one rule of the paper, pascm_bh_family() in the config.
  ADJ_PERMS <- 5000L
  fam  <- out$moderator[out$display_in_figure]
  post <- pa$k >= 0L
  cty  <- sort(unique(pa$gid_0))
  Tc   <- as.numeric(tapply(pa$gap_ascm[post], pa$gid_0[post], sum)[cty])
  Cc   <- as.numeric(tapply((pa$y - pa$gap_ascm)[post], pa$gid_0[post], sum)[cty])
  # The country groups are the ones the contrasts above were estimated on.
  HIGH <- vapply(fam, function(m) cty %in% split_high_countries[[m]], logical(length(cty)))
  LOW  <- vapply(fam, function(m) cty %in% split_low_countries[[m]], logical(length(cty)))
  # Difference of the two shares and its country-level linearization standard
  # error, for country x replicate logical matrices (as in the permutation script).
  contrast_t <- function(high, low) {
    part <- function(g) {
      n  <- colSums(g); sC <- colSums(Cc * g); sT <- colSums(Tc * g)
      r  <- sT / sC
      ss <- colSums(Tc^2 * g) - 2 * r * colSums(Tc * Cc * g) + r^2 * colSums(Cc^2 * g)
      list(share = 100 * r, var = 100^2 * (n / (n - 1)) * ss / sC^2, ok = sC > 0 & n > 1)
    }
    h <- part(high); l <- part(low)
    ok <- h$ok & l$ok
    list(delta = ifelse(ok, h$share - l$share, NA_real_),
         t = ifelse(ok, (h$share - l$share) / sqrt(h$var + l$var), NA_real_))
  }
  obs_l <- lapply(seq_along(fam), function(j) contrast_t(matrix(HIGH[, j]), matrix(LOW[, j])))
  obs_d <- vapply(obs_l, function(z) z$delta, numeric(1))
  obs_t <- vapply(obs_l, function(z) z$t, numeric(1))
  i_fam <- match(fam, out$moderator)
  if (anyNA(obs_t) || max(abs(obs_d - out$interaction_estimate[i_fam])) > 1e-6) {
    stop("The contrasts recomputed from country sums do not reproduce the ledger.")
  }
  nc <- length(cty)
  set.seed(SEED)
  P <- vapply(seq_len(ADJ_PERMS), function(b) sample.int(nc), integer(nc))
  perm_t <- vapply(seq_along(fam), function(j) {
    contrast_t(matrix(HIGH[P, j], nrow = nc), matrix(LOW[P, j], nrow = nc))$t
  }, numeric(ADJ_PERMS))
  if (anyNA(perm_t)) stop("A permuted contrast has a non-positive group counterfactual.")
  # Permutation p-value of each contrast on the studentized statistic, adjusted
  # for the family with Benjamini-Hochberg, and the matching adjusted interval
  # on the bootstrap standard error that the figure uses.
  p_perm <- vapply(seq_along(fam), function(j) {
    (1 + sum(abs(perm_t[, j]) >= abs(obs_t[j]))) / (1 + ADJ_PERMS)
  }, numeric(1))
  bh <- pascm_bh_family(out$interaction_estimate[i_fam], out$interaction_se[i_fam], p_perm)
  out$interaction_p_permutation <- NA_real_
  out$interaction_p_bh <- NA_real_
  out$interaction_ci_low_adjusted <- NA_real_
  out$interaction_ci_high_adjusted <- NA_real_
  out$adjusted_ci_level <- NA_real_
  out$interaction_p_permutation[i_fam] <- p_perm
  out$interaction_p_bh[i_fam] <- bh$p_value_bh
  out$interaction_ci_low_adjusted[i_fam] <- bh$ci_low_bh
  out$interaction_ci_high_adjusted[i_fam] <- bh$ci_high_bh
  out$adjusted_ci_level[i_fam] <- bh$bh_ci_level
  out$adjusted_interval <- paste0(
    "Benjamini-Hochberg over the ", length(fam), " displayed contrasts, on permutation p-values of ",
    "the studentized contrast (", ADJ_PERMS, " country-profile permutations, seed ", SEED,
    "); interval at level 1 - R q / m on the bootstrap standard error")
  cat(sprintf("\n  adjusted for %d contrasts: %d significant after Benjamini-Hochberg; interval level %.4f\n",
              length(fam), bh$bh_n_significant[1L], bh$bh_ci_level[1L]))
  rm(P, perm_t, HIGH, LOW)
}

#################################
### machine-readable ledger #####
#################################
{
  atomic_write_csv(out, paths$interactions_csv)
  cat(sprintf("\n  -> %s (%d rows; %d displayed)\n",
              paths$interactions_csv, nrow(out), sum(out$display_in_figure)))
}

#################################
### one HTML table ##############
#################################
{
  cat("\n=== Writing relative-effect interaction table ===\n")
  t3 <- proc.time()

  body_rows <- vapply(seq_len(nrow(out)), function(i) {
    x <- out[i, ]
    duplicate_note <- if (nzchar(x$duplicate_of)) {
      sprintf("<br><span class=\"note\">same split as <code>%s</code></span>",
              html_escape(x$duplicate_of))
    } else {
      ""
    }
    sprintf(paste0(
      "<tr>",
      "<td class=\"moderator\"><code>%s</code>%s</td>",
      "<td class=\"num\">%s</td>",
      "<td class=\"num coefficient\">%s<br><span class=\"se\">(%s), p=%s</span></td>",
      "<td class=\"num coefficient\">%s<br><span class=\"se\">(%s), p=%s</span></td>",
      "<td class=\"num coefficient\">%s<br><span class=\"se\">(%s), p=%s</span></td>",
      "<td class=\"num support\">%s / %s<br><span class=\"se\">%s / %s PAs</span></td>",
      "</tr>"),
      html_escape(x$moderator), duplicate_note,
      if (is.na(x$country_median)) "regime classes" else fmt_num(x$country_median, 3L),
      fmt_num(x$low_estimate), fmt_num(x$low_se), fmt_p(x$low_p),
      fmt_num(x$high_estimate), fmt_num(x$high_se), fmt_p(x$high_p),
      fmt_num(x$interaction_estimate), fmt_num(x$interaction_se),
      fmt_p(x$interaction_p),
      fmt_n(x$n_countries_low), fmt_n(x$n_countries_high),
      fmt_n(x$n_pa_low), fmt_n(x$n_pa_high))
  }, character(1))

  html <- c(
    "<!doctype html>",
    "<html lang=\"en\">",
    "<head>",
    "<meta charset=\"utf-8\">",
    "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">",
    "<title>Settlement-growth national-moderator relative effects</title>",
    "<style>",
    "body{font-family:-apple-system,BlinkMacSystemFont,\"Segoe UI\",sans-serif;color:#1f2933;margin:32px;line-height:1.35}",
    "h1{font-size:22px;margin:0 0 6px}.subtitle{margin:0 0 18px;color:#52606d}",
    ".table-wrap{max-width:1180px}",
    "table{border-collapse:collapse;width:100%;font-size:13px}",
    "th,td{padding:7px 10px;vertical-align:middle;white-space:nowrap}",
    "thead th{border-top:2px solid #1f2933;border-bottom:2px solid #1f2933}",
    "th.num,td.num{text-align:right;font-variant-numeric:tabular-nums}",
    "th:first-child,td.moderator{text-align:left}",
    "tbody tr:nth-child(even){background:#f5f7fa}",
    ".se,.note{color:#616e7c;font-size:11px}",
    "tbody tr:last-child td{border-bottom:2px solid #1f2933}",
    ".legend{font-size:12px;color:#52606d;margin-top:8px}",
    "code{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:12px}",
    "</style>",
    "</head>",
    "<body>",
    "<h1>Settlement-growth national-moderator relative effects</h1>",
    paste0(
      "<p class=\"subtitle\">Summed post-designation gap as a share of the summed ",
      "counterfactual, Low and High; joint country block bootstrap</p>"),
    "<div class=\"table-wrap\">",
    "<table>",
    "<thead><tr>",
    "<th>Moderator</th>",
    "<th class=\"num\">Country median</th>",
    "<th class=\"num\">Low effect (%)</th>",
    "<th class=\"num\">High effect (%)</th>",
    "<th class=\"num\">High &minus; Low (pp)</th>",
    "<th class=\"num\">Low / High support</th>",
    "</tr></thead>",
    "<tbody>",
    body_rows,
    "</tbody>",
    "</table>",
    paste0(
      "<p class=\"legend\">Country medians use one finite value per country and assign ties Low. ",
      "The Polity5 regime row compares democracies (High) with autocracies (Low) and leaves out the countries in between. ",
      "Effects are each group's summed post-designation gap as a percentage of its summed post-designation augmented-synthetic outcome. ",
      "Parentheses contain country block-bootstrap standard errors. P-values are nominal and use a normal reference. ",
      "Fitted SCM weights are treated as fixed.</p>"),
    "</div>",
    "</body>",
    "</html>")

  atomic_write_lines(html, paths$interactions_html, useBytes = TRUE)
  cat(sprintf("  -> %s (%d moderator rows; %s)\n",
              paths$interactions_html, nrow(out), elapsed_min(t3)))
}

#################################
### coefficient figures #########
#################################
{
  cat("\n=== Writing the contrast figure and the Low/High figure ===\n")
  t4 <- proc.time()

  plot_out <- out[out$display_in_figure, ]
  if (any(!is.finite(plot_out$interaction_ci_low_adjusted)) ||
      any(!is.finite(plot_out$interaction_ci_high_adjusted))) {
    stop("A displayed contrast has no adjusted interval.")
  }
  INTERVAL_WIDTH  <- c("95% confidence interval" = 0.85,
                       "Adjusted for multiple comparisons" = 0.3)
  INTERVAL_COLOUR <- c("95% confidence interval" = "grey20",
                       "Adjusted for multiple comparisons" = "grey50")
  dir.create(dirname(paths$interactions_fig), recursive = TRUE,
             showWarnings = FALSE)

  # --- main text: the High-minus-Low differences, one panel per context ------
  # Each panel has its own axis. The thin intervals are the ones adjusted over
  # all 15 differences of the two panels together.
  contrast_panel <- function(blocks, title) {
    top_down <- unlist(blocks, use.names = FALSE)
    z <- plot_out[match(top_down, plot_out$moderator), ]
    if (anyNA(z$moderator)) stop("A row of the contrast figure is not in the ledger.")
    z$label <- factor(z$display_label, levels = rev(z$display_label))
    seps <- length(top_down) - cumsum(lengths(blocks))[-length(blocks)] + 0.5
    ggplot(z, aes(y = label)) +
      geom_hline(yintercept = seps, colour = "grey78", linewidth = 0.35) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45",
                 linewidth = 0.45) +
      geom_segment(
        aes(x = interaction_ci_low_adjusted, xend = interaction_ci_high_adjusted,
            yend = label, linewidth = "Adjusted for multiple comparisons",
            colour = "Adjusted for multiple comparisons")) +
      geom_segment(
        aes(x = interaction_ci_low, xend = interaction_ci_high, yend = label,
            linewidth = "95% confidence interval", colour = "95% confidence interval")) +
      geom_point(aes(x = interaction_estimate), shape = 23, fill = "black",
                 colour = "black", size = 2.5, stroke = 0.8) +
      scale_linewidth_manual(name = "Interval", values = INTERVAL_WIDTH) +
      scale_colour_manual(name = "Interval", values = INTERVAL_COLOUR) +
      scale_x_continuous(expand = expansion(mult = c(0.04, 0.05))) +
      labs(title = title, x = NULL, y = NULL) +
      theme_minimal(base_size = 9.5) +
      theme(
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.35),
        axis.text = element_text(colour = "black"),
        plot.title = element_text(face = "bold", size = 9.5),
        plot.title.position = "plot",
        legend.title = element_text(size = 8.5),
        legend.text = element_text(size = 8.5))
  }
  p_political <- contrast_panel(
    list(FIG_POLITICAL, names(POLITY_LABELS), c("POL_cap", "POL_rule")),
    "A  Political context")
  p_economic <- contrast_panel(
    list(FIG_ECONOMIC, c("DEV", "PRESS")), "B  Economic context")
  p_contrasts <- patchwork::wrap_plots(p_political, p_economic, nrow = 1,
                                       guides = "collect") +
    patchwork::plot_annotation(
      caption = paste0("Difference in the change in settlement growth between ",
                       "High and Low countries (percentage points)"),
      theme = theme(plot.caption = element_text(hjust = 0.5, size = 9.5))) &
    theme(legend.position = "bottom")
  ggsave(paths$interactions_fig_contrasts, plot = p_contrasts, units = "cm",
         width = FIG_WIDTH_CM, height = FIG_CONTRASTS_HEIGHT_CM, device = FIG_DEVICE)
  cat(sprintf("  -> %s\n", paths$interactions_fig_contrasts))

  # --- supplement: the Low and High effects beside their difference ----------
  fig <- bind_rows(
    plot_out %>% transmute(
      moderator, panel = "Low and High effects", coefficient = "Low",
      estimate = low_estimate, ci_low = low_ci_low, ci_high = low_ci_high,
      p_value = low_p, y_offset = -0.13),
    plot_out %>% transmute(
      moderator, panel = "Low and High effects", coefficient = "High",
      estimate = high_estimate, ci_low = high_ci_low, ci_high = high_ci_high,
      p_value = high_p, y_offset = 0.13),
    plot_out %>% transmute(
      moderator, panel = "High - Low", coefficient = "High - Low",
      estimate = interaction_estimate, ci_low = interaction_ci_low,
      ci_high = interaction_ci_high, p_value = interaction_p, y_offset = 0,
      adj_low = interaction_ci_low_adjusted, adj_high = interaction_ci_high_adjusted)
  ) %>%
    mutate(
      panel = factor(panel, levels = c("Low and High effects", "High - Low")),
      coefficient = factor(
        coefficient, levels = c("Low", "High", "High - Low")))

  axis_order <- rev(DISPLAY_ROWS)
  fig$y_base <- match(fig$moderator, axis_order)
  fig$y_position <- fig$y_base + fig$y_offset
  if (anyNA(fig$y_base) || any(!is.finite(fig$ci_low)) ||
      any(!is.finite(fig$ci_high)) || any(!is.finite(fig$p_value))) {
    stop("Invalid position or confidence interval in the coefficient figure.")
  }
  # Lines between the indices, the Polity5 rows, the political and the economic rows.
  block_seps <- cumsum(c(length(FIG_INDICES), length(POLITY_LABELS),
                         length(FIG_POLITICAL))) + 0.5

  p <- ggplot(fig) +
    geom_hline(yintercept = block_seps, colour = "grey78",
               linewidth = 0.35) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45",
               linewidth = 0.45) +
    # thin: interval adjusted for the family (contrasts only); thick: 95% interval
    geom_segment(
      data = function(z) z[is.finite(z$adj_low), , drop = FALSE],
      aes(x = adj_low, xend = adj_high, y = y_position, yend = y_position,
          linewidth = "Adjusted for multiple comparisons", colour = "Adjusted for multiple comparisons")) +
    geom_segment(
      aes(x = ci_low, xend = ci_high, y = y_position, yend = y_position,
          linewidth = "95% confidence interval", colour = "95% confidence interval")) +
    # Significance is read off the intervals; the fill only separates Low from High.
    geom_point(
      aes(x = estimate, y = y_position, shape = coefficient, fill = coefficient),
      colour = "black", size = 2.5, stroke = 0.8) +
    scale_shape_manual(
      name = "Estimate",
      values = c("Low" = 21, "High" = 24, "High - Low" = 23),
      labels = c("Low", "High", "High - Low"), drop = FALSE) +
    scale_fill_manual(
      name = "Estimate",
      values = c("Low" = "white", "High" = "black", "High - Low" = "black"),
      labels = c("Low", "High", "High - Low"), drop = FALSE) +
    scale_linewidth_manual(values = INTERVAL_WIDTH) +
    scale_colour_manual(values = INTERVAL_COLOUR) +
    scale_y_continuous(
      breaks = seq_along(axis_order),
      labels = unname(ROW_LABELS[axis_order]),
      expand = expansion(add = c(0.45, 0.45))) +
    scale_x_continuous(
      labels = function(x) paste0(
        format(x, big.mark = ",", scientific = FALSE, trim = TRUE), "%"),
      expand = expansion(mult = c(0.04, 0.05))) +
    facet_grid(. ~ panel, scales = "free_x", space = "free_x",
               labeller = as_labeller(c(
                 "Low and High effects" = "Low and High effects",
                 "High - Low" = "High - Low contrast"))) +
    labs(
      x = "Estimate (% for group effects; percentage points for High - Low)",
      y = NULL,
      linewidth = "Interval", colour = "Interval") +
    guides(
      shape = guide_legend(
        direction = "horizontal", title.position = "top", order = 1),
      fill = guide_legend(
        direction = "horizontal", title.position = "top", order = 1),
      linewidth = guide_legend(
        direction = "horizontal", title.position = "top", order = 2),
      colour = guide_legend(
        direction = "horizontal", title.position = "top", order = 2)) +
    theme_minimal(base_size = 9.5) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.35),
      axis.text.y = element_text(colour = "black", hjust = 1),
      axis.text.x = element_text(colour = "black"),
      axis.title.x = element_text(margin = margin(t = 8)),
      legend.position = "bottom",
      legend.box = "vertical",
      legend.spacing.y = grid::unit(0.05, "cm"),
      legend.justification = "center",
      legend.box.just = "center",
      legend.title = element_text(size = 8.5),
      legend.text = element_text(size = 8.5),
      legend.margin = margin(0, 0, 2, 0),
      strip.text = element_text(face = "bold", colour = "black"),
      strip.background = element_rect(fill = "grey94", colour = NA),
      panel.spacing.x = grid::unit(0.6, "cm"),
      plot.margin = margin(5.5, 8, 5.5, 5.5))

  ggsave(paths$interactions_fig, plot = p, units = "cm",
         width = FIG_WIDTH_CM, height = FIG_HEIGHT_CM, device = FIG_DEVICE)
  cat(sprintf("  -> %s (%s)\n", paths$interactions_fig, elapsed_min(t4)))
  cat(sprintf("\n=== Done in %s ===\n", elapsed_min(t_start)))
}
