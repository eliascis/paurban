##############################################################
### paurban.analysis.papanel.scm.settlement.growth.fig.R #####
### PA-LEVEL SCM on settlement growth: summaries + exhibit ###
##############################################################
#
# Purpose: Aggregate the PA arm of the settlement-growth pseudopanel into
#          event-time curves and draw the exhibit. The pseudopanel carries the
#          fitted gaps and per-PA diagnostics; this script never reads the donor
#          pool or refits an SCM. The plain sibling of
#          paurban.analysis.papanel.scm.settlement.fig.R, which does the same
#          for the stock the flow is differenced from.
#
#          Everything that DEFINES the estimator lives upstream in
#          paurban.analysis.papanel.scm.settlement.growth.R. Everything here is
#          a choice about how to report it, and every such choice is a constant
#          below.
#
#          THE TERMINAL-ANCHOR DIAGNOSTIC IS THE REASON TO READ THIS SCRIPT'S
#          LOG BEFORE ITS FIGURE. The 2013-2015 rise in WSF's flow is an
#          artifact this outcome shows and the stock hides, so the diagnostic
#          that measures it matters more here than on any sibling.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.papanel.scm.settlement.growth.csv
#          results/paurban.analysis.papanel.scm.settlement.growth.summed.csv
#          pub/figures/fig.papanel.scm.settlement.growth.pdf
#          pub/figures/fig.papanel.scm.settlement.growth.full.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(fixest)
  library(ggplot2)
  library(patchwork)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  SEED  <- 20260728L
  Z_95  <- qnorm(0.975)
  SIGNIFICANCE_LEVELS <- c("p >= 0.10", "p < 0.10", "p < 0.05")
  SIGNIFICANCE_FILL <- c(
    "p >= 0.10" = "white",
    "p < 0.10" = "grey70",
    "p < 0.05" = "black"
  )

  significance_level_of <- function(p) {
    factor(
      ifelse(p < 0.05, "p < 0.05",
             ifelse(p < 0.10, "p < 0.10", "p >= 0.10")),
      levels = SIGNIFICANCE_LEVELS
    )
  }

  # Report the complete realized event-time support in the fitted gap database.
  # This changes only downstream aggregation and drawing; no SCM is refitted.

  BOOT  <- 1000L

  # The first year of WSF's terminal-anchor window. Mean annual flow is roughly
  # flat through 2012 and rises from here to the record's close in 2015.
  ANCHOR_FIRST <- 2013L

  # THE CREDIBILITY SCREEN. Two exclusions on PRE-TREATMENT FIT, applied here
  # rather than upstream because a threshold is a reporting choice and belongs
  # with K_WIN and the weightings -- the gap database is written unscreened, so
  # moving either bar or the displayed support costs seconds instead of a refit. Set REQUIRE_PRE_VAR =
  # FALSE and MAX_NRMSE = Inf for the unrestricted sample.
  #
  # (1) A FLAT PRE-TREATMENT PATH CANNOT IDENTIFY WEIGHTS. sd_pre = 0 means the
  # PA gained no settlement in any pre-treatment year, so every weight vector
  # fits it equally well and rmspe_pre is ~0 BY CONSTRUCTION rather than by
  # merit. Its "synthetic control" is a static-donor mean, and no misfit rule
  # can catch it -- its fit is perfect. 42.9% of fitted PAs on this outcome.
  #
  # (2) A PRE-FIT THAT LOSES TO A CONSTANT IS NOT A FIT. nrmse_ascm =
  # rmspe_pre_ascm / sd_pre below 1 means the synthetic control beats predicting
  # the PA's own pre-treatment mean; at or above 1 it does not, and the
  # counterfactual carries no information the post-period could be read against.
  #
  # NEITHER CRITERION TOUCHES THE POST-PERIOD, which is what makes this
  # screening rather than fishing: both are functions of pre-treatment data
  # alone, so the rule cannot select on the estimand. DO NOT RELAX THAT -- a
  # screen on post-period fit, or on the gap itself, would.
  REQUIRE_PRE_VAR <- TRUE
  MAX_NRMSE       <- 1

  paths$pascmg_panel <- file.path(
    paths$store_dir,
    "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  paths$pscmg_csv  <- file.path(
    paths$results_dir, "paurban.analysis.papanel.scm.settlement.growth.csv")
  paths$pscmg_summed_csv <- file.path(
    paths$results_dir, "paurban.analysis.papanel.scm.settlement.growth.summed.csv")
  paths$pscmg_fig  <- file.path(paths$figures_dir,
                                "fig.papanel.scm.settlement.growth.pdf")
  paths$pscmg_fig_full <- file.path(
    paths$figures_dir, "fig.papanel.scm.settlement.growth.full.pdf")
  dir.create(paths$figures_dir, recursive = TRUE, showWarnings = FALSE)

  FIG_ESTIMATOR <- "ascm"
  FIG_GROUP     <- "all"
  FIG_BASIS     <- "pooled"
  FIG_K_MIN     <- -10L
  FIG_K_MAX     <- 10L
  # Round the main panel's data-driven y range to this interval. This keeps the
  # scale stable and readable without clipping the increasingly wide intervals
  # at the edge of the event-time window.
  FIG_Y_STEP    <- 5000

  # Totals and per-cell intensity have different units. Draw the primary total
  # only; retain intensity in the CSV.
  FIG_WEIGHTS   <- "equal"
}

#################################
### the gap database ############
#################################
{
  cat("=== PA-level SCM on settlement growth: summaries and exhibit ===\n")
  t1 <- proc.time()

  if (!file.exists(paths$pascmg_panel)) {
    stop("Settlement-growth pseudopanel not found: ", paths$pascmg_panel,
         "\n  Run code/paurban.data.pascm.pseudopanel.settlement.growth.R first.")
  }
  pan  <- read_fst(paths$pascmg_panel)
  gaps <- pascm_settlement_growth_pa_arm(pan)
  dg   <- gaps[!duplicated(gaps$pa_uid), , drop = FALSE]

  required_reporting_fields <- c("post", "stratum_id", "biome_raster")
  missing_reporting_fields <- setdiff(required_reporting_fields, names(gaps))
  if (length(missing_reporting_fields)) {
    stop("The settlement-growth pseudopanel is missing Figure 1 fields: ",
         paste(missing_reporting_fields, collapse = ", "), ". Rebuild its owning data stage.")
  }
  if (anyNA(gaps[required_reporting_fields])) {
    stop("Figure 1 post, matching-stratum, or biome fields contain missing values.")
  }
  stratum_key <- unique(gaps[c("stratum_id", "gid_0", "biome_raster")])
  if (anyDuplicated(stratum_key$stratum_id)) {
    stop("A matching stratum maps to more than one country or biome.")
  }

  # The provenance rides on every row rather than in a sidecar, so this script
  # reports a sample it never selected without being told what it was. Asserted
  # constant, because a database concatenated from two runs would otherwise be
  # reported under whichever label happened to land first. On this outcome the
  # label also records that the flow was DERIVED rather than read off the panel.
  SAMPLE_LABEL <- unique(gaps$sample)
  SPEC_LABEL   <- unique(gaps$spec)
  if (length(SAMPLE_LABEL) != 1L || length(SPEC_LABEL) != 1L) {
    stop("The gap database carries more than one sample or spec label, so it ",
         "is not one run's output. Rebuild it.")
  }
  n_fitted <- length(unique(gaps$pa_uid))
  cat(sprintf("  %s rows, %s fitted PAs, k %d..%d as written\n",
              fmt_n(nrow(gaps)), fmt_n(n_fitted), min(gaps$k), max(gaps$k)))
  cat(sprintf("  sample: %s\n", SAMPLE_LABEL))
  cat(sprintf("  spec:   %s\n", SPEC_LABEL))

  ### the credibility screen ###
  #
  # ONE DEFINITION, in paurban.config.R, shared with the three sibling outcomes,
  # the moderators scripts, the pair-panel stage and the TWFE consumer.
  dg_all <- dg
  scr    <- papanel_pre_fit_screen(dg, max_nrmse = MAX_NRMSE,
                                   require_pre_var = REQUIRE_PRE_VAR)
  dg     <- dg[scr$keep, ]

  gaps <- gaps[gaps$pa_uid %in% dg$pa_uid, ]
  SAMPLE_LABEL <- paste0(SAMPLE_LABEL,
                         " | good pre-fit: sd_pre > 0 & nrmse_ascm <= ",
                         MAX_NRMSE)
  n_pa_all <- length(unique(gaps$pa_uid))
  cat(sprintf("  pre-treatment years per kept PA: min %d, median %d, max %d\n",
              min(dg$n_pre), as.integer(stats::median(dg$n_pre)), max(dg$n_pre)))

  K_MIN <- min(gaps$k)
  K_MAX <- max(gaps$k)
  if (!identical(sort(unique(gaps$k)), seq.int(K_MIN, K_MAX))) {
    stop("The realized event-time support is not contiguous.")
  }

  # THE BALANCED-COMPOSITION SET. The panel is unbalanced in event time -- at
  # at the endpoints only one extreme cohort is observed -- so the pooled curve
  # changes population along the x axis. These are the PAs observed at every k
  # in the window, reported as a second basis rather than replacing the pooled
  # curve.
  cov_k   <- table(gaps$pa_uid)
  bal_ids <- names(cov_k)[cov_k == (K_MAX - K_MIN + 1L)]
  gaps$balanced <- as.integer(as.character(gaps$pa_uid) %in% bal_ids)
  cat(sprintf("  full realized support k %d..%+d; %s of %s PAs span it (%s)\n",
              K_MIN, K_MAX, fmt_n(length(bal_ids)), fmt_n(n_pa_all),
              elapsed_min(t1)))
}

#################################
### pooled summed-gap estimand ##
#################################
{
  cat("\n=== Panel B: pooled summed-gap estimand ===\n")
  t_post <- proc.time()

  if (!setequal(unique(gaps$post), c(0L, 1L))) {
    stop("The main sample does not contain both pre- and post-designation rows.")
  }
  if ("treat_post" %in% names(gaps) &&
      any(gaps$treat_post != gaps$post)) {
    stop("On the PA arm, treat_post must equal the post-designation indicator.")
  }

  if (!"y" %in% names(gaps) || anyNA(gaps$y)) {
    stop("The PA arm does not carry the observed outcome needed for the counterfactual.")
  }
  # The shared estimand (pascm_summed_gap() in the config), strata as blocks.
  # Panel B draws `sg`: the summed post-designation gap as a share of the summed
  # counterfactual. `sg_mean` divides the same total by post-designation
  # PA-years instead (a denominator of one per PA-year), which puts it on Panel
  # A's axis; the CSV header records both.
  set.seed(SEED)
  sg_mean <- pascm_summed_gap(gaps$gap_ascm, rep(1, nrow(gaps)), gaps$post == 1L,
                              gaps$stratum_id, boot = BOOT, z = Z_95)
  set.seed(SEED)
  sg <- pascm_summed_gap(gaps$gap_ascm, gaps$y - gaps$gap_ascm, gaps$post == 1L,
                         gaps$stratum_id, boot = BOOT, z = Z_95)
  post_estimate <- sg_mean$share_pct / 100
  post_se <- sg_mean$share_se_pct / 100
  post_mean_pre <- mean(gaps$gap_ascm[gaps$post == 0L])
  post_mean_post <- mean(gaps$gap_ascm[gaps$post == 1L])
  if (!isTRUE(all.equal(post_estimate, post_mean_post, tolerance = 1e-8)) ||
      !isTRUE(all.equal(sg$total_m2, sum(gaps$gap_ascm[gaps$post == 1L]), tolerance = 1e-10))) {
    stop("The Panel B estimate does not equal the mean post-designation gap identity.")
  }

  post_result <- data.frame(
    estimate = post_estimate,
    std_error = post_se,
    p_value = 2 * pnorm(-abs(post_estimate / post_se)),
    ci_low = post_estimate - Z_95 * post_se,
    ci_high = post_estimate + Z_95 * post_se,
    mean_pre_gap = post_mean_pre,
    mean_post_gap = post_mean_post,
    total_gap_km2 = sg$total_m2 / 1e6,
    total_gap_se_km2 = sg$total_se_m2 / 1e6,
    share_pct = sg$share_pct,
    share_se_pct = sg$share_se_pct,
    share_ci_low_pct = sg$share_ci_low_pct,
    share_ci_high_pct = sg$share_ci_high_pct,
    pre_designation_share_pct = sg$pre_share_pct,
    n_obs = nrow(gaps),
    n_pa = length(unique(gaps$pa_uid)),
    n_countries = length(unique(gaps$gid_0)),
    n_strata = length(unique(gaps$stratum_id)),
    specification = "pascm_summed_gap(); summed post-designation gap per post-designation PA-year",
    uncertainty = paste0(
      "matching-stratum block bootstrap; symmetric normal 95% CI; stratum is ",
      "country x biome with large-country administrative subdivision; ",
      "fitted SCM weights treated as fixed"),
    stringsAsFactors = FALSE
  )
  post_result$significance_level <- significance_level_of(post_result$p_value)
  if (any(!is.finite(unlist(post_result[c(
      "estimate", "std_error", "ci_low", "ci_high")])))) {
    stop("The Panel B coefficient or confidence interval is non-finite.")
  }
  cat(sprintf(paste0(
    "  mean post-designation gap: %+.2f m2/PA/year [95%% CI %+.2f, %+.2f]\n",
    "  summed gap %.1f km2 = %.2f%% of the summed counterfactual [%.2f, %.2f]\n",
    "  %s PAs, %s countries, %s matching strata (%s)\n"),
    post_result$estimate, post_result$ci_low, post_result$ci_high,
    post_result$total_gap_km2, post_result$share_pct,
    post_result$share_ci_low_pct, post_result$share_ci_high_pct,
    fmt_n(post_result$n_pa), fmt_n(post_result$n_countries),
    fmt_n(post_result$n_strata), elapsed_min(t_post)))
}

#################################
### aggregation #################
#################################
{
  cat("\n=== Aggregating gap paths ===\n")
  t2 <- proc.time()

  # Weighted mean gap per k. rowsum, not aggregate: this runs BOOT times per
  # series and aggregate() is orders of magnitude slower.
  wmean_by_k <- function(k, gap, w) {
    num <- rowsum(gap * w, k)
    den <- rowsum(w, k)
    setNames(as.vector(num / den), rownames(num))
  }

  # Matching-stratum block bootstrap: resample stratum_id with replacement and
  # take every complete PA gap path with the stratum. The matching stratum is
  # country x biome, with the pipeline's administrative subdivision inside large
  # countries. PA-level resampling would treat paths that share the matching and
  # donor environment as independent.
  block_boot_se <- function(long, kk, nboot, seed) {
    set.seed(seed)
    su  <- split(seq_len(nrow(long)), long$stratum_id)
    uu  <- names(su)
    key <- as.character(kk)
    bs  <- matrix(NA_real_, nrow = nboot, ncol = length(kk))
    for (b in seq_len(nboot)) {
      idx <- unlist(su[sample(uu, length(uu), replace = TRUE)], use.names = FALSE)
      bs[b, ] <- wmean_by_k(long$k[idx], long$gap[idx], long$w[idx])[key]
    }
    apply(bs, 2, sd, na.rm = TRUE)
  }

  kk <- seq.int(K_MIN, K_MAX)

  # One series per (estimator, group, basis, weighting). Everything here is
  # re-aggregation of stored gaps -- no refit.
  #
  # THE GROUP DIMENSION IS DERIVED, NOT DECLARED. The upstream exclusions drop
  # every PA with a flat pre-treatment path, and on this outcome those are
  # exactly the no_growth=1 PAs -- so the static group is EMPTY BY CONSTRUCTION
  # under the default rule and the split carries no information. Computing it
  # from the data means the grid collapses to group=all when the exclusions are
  # on and comes back if they are relaxed, rather than silently emitting series
  # that no longer exist.
  GROUPS <- if (any(gaps$no_growth == 1L)) c("all", "growing", "static") else "all"
  if (identical(GROUPS, "all")) {
    cat("  group split suppressed: the upstream exclusions removed every ",
        "no_growth=1 PA, so growing == all\n", sep = "")
  }
  BASES <- if (length(bal_ids)) c("pooled", "balanced") else "pooled"
  if (!length(bal_ids)) {
    cat("  balanced basis omitted: no PA spans the full realized k support\n")
  }
  series <- expand.grid(
    estimator = c("ascm", "scm"),
    group     = GROUPS,
    basis     = BASES,
    weight    = c("equal", "intensity"),
    stringsAsFactors = FALSE
  )

  one_series <- function(r) {
    g <- gaps
    if (r$group == "growing") g <- g[g$no_growth == 0L, ]
    if (r$group == "static")  g <- g[g$no_growth == 1L, ]
    if (r$basis == "balanced") g <- g[g$balanced == 1L, ]
    if (nrow(g) == 0L) return(NULL)

    total_gap <- if (r$estimator == "ascm") g$gap_ascm else g$gap_scm
    long <- data.frame(
      k     = g$k,
      gap   = if (r$weight == "intensity")
                total_gap / as.numeric(g$n_cells) else total_gap,
      w     = if (r$weight == "intensity") as.numeric(g$n_cells) else 1,
      gid_0 = g$gid_0,
      stratum_id = g$stratum_id,
      stringsAsFactors = FALSE
    )

    # THE RAW GAP, NOT NORMALISED TO A REFERENCE PERIOD. A synthetic-control gap
    # is already an absolute effect estimate, so unlike the pixel siblings'
    # regression event studies there is no reference period to drop for
    # identification and nothing to difference against. Subtracting the k = -1
    # value would force the pre-trend check to pass there BY CONSTRUCTION.
    #
    # The pre-trend check means MORE on this outcome than on the stock. The
    # stock is monotone, so its pre-period trend is mechanical and a synthetic
    # control that matches it has proved less than it appears; the flow has no
    # such guarantee, so a flat pre-period here is real evidence.
    est  <- unname(wmean_by_k(long$k, long$gap, long$w)[as.character(kk)])
    npa  <- as.vector(table(factor(g$k, levels = kk)))
    se   <- block_boot_se(long, kk, BOOT, SEED)
    nct  <- vapply(kk, function(z) length(unique(long$gid_0[long$k == z])),
                   integer(1))
    nst  <- vapply(kk, function(z) length(unique(long$stratum_id[long$k == z])),
                   integer(1))

    data.frame(
      estimator = r$estimator, group = r$group, basis = r$basis,
      weight = r$weight, k = kk, estimate = est, se = se,
      p_value = 2 * pnorm(-abs(est / se)),
      ci_lo = est - Z_95 * se, ci_hi = est + Z_95 * se,
      n_pa = npa, n_countries = nct, n_strata = nst,
      sample = SAMPLE_LABEL, stringsAsFactors = FALSE, row.names = NULL
    )
  }

  res <- do.call(rbind, lapply(seq_len(nrow(series)),
                               function(i) one_series(series[i, ])))
  rownames(res) <- NULL
  res$significance_level <- significance_level_of(res$p_value)
  cat(sprintf("  %s series x %d event times, %s bootstrap replicates each (%s)\n",
              fmt_n(nrow(series)), length(kk), fmt_n(BOOT), elapsed_min(t2)))

  ### the terminal-anchor diagnostic ###
  #
  # THE HEADLINE CAVEAT ON THIS OUTCOME, and the settlement counterpart of the
  # lights sibling's sensor seam. It occupies the same slot for the same reason:
  # an artifact on the CALENDAR axis enters EVENT time differentially by cohort,
  # so it must be measured where it lives rather than assumed to cancel.
  #
  # The artifact: WSF's mean annual flow is roughly flat through 2012 and rises
  # in 2013-2015, more in the treated arm than in the control. The inferred
  # cause is the WSF2015 anchor forcing pixels that cannot be confidently dated
  # earlier into the terminal years, which bites hardest where the signal is
  # weak -- exactly where protected-area cells sit. DLR's caveat list does not
  # mention it, so this is inference, not documentation. THE STOCK HIDES IT AND
  # THE FLOW DOES NOT, which is why this block matters more here than on any
  # sibling.
  #
  # SPLIT BY TREATMENT STATUS, WHICH IS THE WHOLE POINT. A step in 2013 in the
  # POST rows alone is consistent with either the artifact or a growing effect
  # and settles nothing. The same step in the PRE rows CANNOT be an effect --
  # those PAs are not yet designated -- so the pre-period column is the actual
  # tripwire, and the difference between the two columns is what a correction
  # would have to remove.
  anchor_of <- function(g, lab) {
    if (nrow(g) == 0L) return(NULL)
    yy <- sort(unique(g$year))
    data.frame(
      rows          = lab,
      year          = yy,
      mean_gap_ascm = as.vector(tapply(g$gap_ascm, g$year, mean))[order(order(yy))],
      mean_gap_scm  = as.vector(tapply(g$gap_scm,  g$year, mean))[order(order(yy))],
      n_pa          = as.vector(table(g$year)),
      window        = ifelse(yy >= ANCHOR_FIRST, "anchor", "stable"),
      stringsAsFactors = FALSE
    )
  }
  anchor <- rbind(anchor_of(gaps[gaps$k <  0L, ], "pre"),
                  anchor_of(gaps[gaps$k >= 0L, ], "post"))

  step_of <- function(lab) {
    s <- anchor[anchor$rows == lab, ]
    if (!all(c("stable", "anchor") %in% s$window)) return(NA_real_)
    mean(s$mean_gap_ascm[s$window == "anchor"]) -
      mean(s$mean_gap_ascm[s$window == "stable"])
  }
  step_pre  <- step_of("pre")
  step_post <- step_of("post")
  cat(sprintf(paste0("  terminal anchor, mean ASCM gap across %d: %+.2f ",
                     "m2/yr on PRE-designation rows, %+.2f on POST rows\n"),
              ANCHOR_FIRST, step_pre, step_post))
  # A step on rows that are not yet treated is the product, not the policy. Not
  # asserted away, because the correct response is a specification choice --
  # refitting with YEAR_END = 2012, which also drops the 2013-2015 cohorts --
  # and that is the reader's call, not this script's.
  pre_sd <- stats::sd(anchor$mean_gap_ascm[anchor$rows == "pre"])
  if (is.finite(step_pre) && is.finite(pre_sd) && pre_sd > 0 &&
      abs(step_pre) > pre_sd) {
    cat(sprintf(paste0("  *** WARNING: the PRE-designation gap steps by %+.2f ",
                       "m2/yr from %d, against a pre-row standard ",
                       "deviation of %.2f. These PAs are not yet designated, ",
                       "so this is the WSF terminal anchor, not an effect. Any ",
                       "k drawing on %d-2015 carries it. ***\n"),
                step_pre, ANCHOR_FIRST, pre_sd, ANCHOR_FIRST))
  }
}

#################################
### write #######################
#################################
{
  con <- file(paths$pscmg_csv, open = "wt")
  writeLines(sprintf(paste0(
    "# paurban.analysis.papanel.scm.settlement.growth.fig.R | PA-LEVEL ",
    "synthetic control on the WSF SETTLEMENT FLOW, m2 of newly settled area per ",
    "the PA, per year. Aggregated from ",
    "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst; the FITS ",
    "are paurban.analysis.papanel.scm.settlement.growth.R's and the per-PA ",
    "credibility diagnostics ride on the pseudopanel -- READ THOSE ",
    "BEFORE ANY COEFFICIENT HERE. | THE FLOW IS DERIVED, NOT READ: it is not a ",
    "column on the PA-level panel, and the fitting script differences ",
    "s_settlement within unit_id, which is exact because n_obs is ",
    "time-invariant within a unit. The series runs 1986-2015, one year shorter ",
    "than the stock's, because 1985 is the left-censored pre-record stock and ",
    "not a year of growth. | THE UNIT IS A PROTECTED AREA, not a pixel. ",
    "ONE FIT PER PA against ",
    "ITS OWN ~100 area-matched pseudo-PAs. | SPEC: %s. The weight ridge is ",
    "IDENTIFICATION, not tuning: with ~100 donors against a median %d ",
    "pre-treatment years the pre-optimal weights form a face of the simplex, so ",
    "unpenalised SCM has no unique answer and is not estimated. | STOCK OR FLOW ",
    "IS A CHOICE, NOT A ROBUSTNESS RUNG: this is the FLOW, the better object ",
    "for reading a trend, because the stock is monotone by construction and its ",
    "pre-period therefore carries a mechanically persistent trend that a ",
    "synthetic control matches rather than tests. A flat pre-period HERE is ",
    "real evidence in a way the stock sibling's is not. The stock ",
    "(paurban.analysis.papanel.scm.settlement.*) remains the better LEVEL ",
    "outcome. | THE TERMINAL YEARS ARE THE HEADLINE CAVEAT AND THEY BITE THIS ",
    "OUTCOME, NOT THE STOCK. WSF's mean annual flow is roughly flat through ",
    "2012 and rises in %d-2015, more in the treated arm -- inferred to be the ",
    "WSF2015 anchor forcing pixels that cannot be confidently dated earlier ",
    "into the terminal years. DLR's caveat list does not mention it, so it is ",
    "inference, not documentation. This script's terminal-anchor diagnostic ",
    "measures it SPLIT BY TREATMENT STATUS, which is the only version that can ",
    "distinguish the artifact from an effect, because pre-designation rows ",
    "cannot carry one. QUOTE THIS OUTCOME WITH AND WITHOUT %d-2015; the ",
    "without-run means refitting at YEAR_END = 2012, which ALSO drops the ",
    "2013-2015 cohorts and so changes the population as well as the window. | ",
    "TWO ESTIMATORS, one fit: estimator=ascm is the penalised weights plus the ",
    "ridge outcome-model augmentation and is the reported one; estimator=scm is ",
    "the same weights WITHOUT that augmentation -- it is NOT unpenalised Abadie ",
    "SCM. The difference is the part of the gap that is residual pre-treatment ",
    "imbalance rather than effect. | SAMPLE: %s | SCREENED ON PRE-TREATMENT FIT ",
    "BY THIS SCRIPT, not upstream: %s of %s fitted PAs are dropped -- those with ",
    "a flat pre-treatment path (sd_pre = 0, so every weight vector fits equally ",
    "well and rmspe_pre is ~0 by construction, and NO misfit rule can catch them ",
    "because their fit is perfect) and those whose pre-fit loses to predicting ",
    "the PA's own pre-treatment mean (nrmse_ascm > 1). Both criteria are ",
    "functions of PRE-TREATMENT DATA ALONE and so cannot select on the estimand; ",
    "a screen on post-period fit or on the gap itself would. The GAP DATABASE ",
    "and its embedded diagnostics are written UNSCREENED over every fitted PA, so the ",
    "threshold is a reporting choice here and costs seconds to move, not a ",
    "refit. Because the flat-pre PAs ARE the no_growth=1 PAs on this ",
    "outcome, the static group is empty under the default rule and the group ",
    "split collapses to group=all -- %s. | %s | weight=equal is the average TOTAL effect per PA ",
    "and is primary; weight=intensity is sum(total gap)/sum(observed cells), ",
    "an aggregate per-cell intensity in different units. It is written to the ",
    "CSV but not drawn beside the total. | k is calendar years ",
    "since designation, reported over full realized support %s and NOT binned. THE ESTIMATE IS THE ",
    "RAW SCM GAP, NOT normalised to a reference period: a synthetic-control gap ",
    "is already an absolute effect estimate, and normalising would force the ",
    "pre-trend check to pass at k=-1 by construction. | se = matching-stratum ",
    "block bootstrap over %s replicates, %s strata, resampling whole PA gap ",
    "paths with their stratum. A stratum is country x biome with the pipeline's ",
    "administrative subdivision inside large countries. This captures ",
    "cross-PA heterogeneity in the ESTIMATED ",
    "gaps and the reuse of donor cells across PAs, but NOT uncertainty in the ",
    "fitted counterfactual itself. CI = estimate +/- qnorm(0.975)*se. | PANEL B ",
    "(drawn): the shared summed-gap estimand, pascm_summed_gap(), the summed ",
    "post-designation gap as a share of the summed post-designation ",
    "augmented-synthetic outcome; share = %.8f%%, stratum-bootstrap se = %.8f, ",
    "95%% CI = [%.8f, %.8f], p = %.8f, summed gap = %.6f km2, n_pa = %s, ",
    "n_strata = %s. The same summed gap per post-designation PA-year is %.8f ",
    "m2 (stratum-bootstrap se %.8f, 95%% CI [%.8f, %.8f]). Fitted SCM weights ",
    "treated as fixed."),
    SPEC_LABEL, as.integer(stats::median(dg$n_pre)), ANCHOR_FIRST,
    ANCHOR_FIRST, SAMPLE_LABEL,
    fmt_n(nrow(dg_all) - nrow(dg)), fmt_n(nrow(dg_all)),
    if (identical(GROUPS, "all")) "which is the case here"
    else "the split is present, so the exclusions were relaxed",
    if (length(bal_ids))
      sprintf("basis=balanced restricts to the %s PAs observed at every k",
              fmt_n(length(bal_ids)))
    else sprintf("basis=balanced is omitted because no PA spans k %d..%+d",
                 K_MIN, K_MAX),
    sprintf("%d..%+d", K_MIN, K_MAX), fmt_n(BOOT),
    fmt_n(max(res$n_strata)), post_result$share_pct, post_result$share_se_pct,
    post_result$share_ci_low_pct, post_result$share_ci_high_pct,
    2 * pnorm(-abs(post_result$share_pct / post_result$share_se_pct)),
    post_result$total_gap_km2, fmt_n(post_result$n_pa),
    fmt_n(post_result$n_strata), post_result$estimate, post_result$std_error,
    post_result$ci_low, post_result$ci_high), con)
  write.csv(res, con, row.names = FALSE)
  close(con)
  cat(sprintf("\n  Wrote %s (%s rows)\n", paths$pscmg_csv, fmt_n(nrow(res))))

  # The estimate of Panel B as data: one row, the summed post-designation gap
  # and its share of the summed counterfactual with their intervals.
  write.csv(post_result, paths$pscmg_summed_csv, row.names = FALSE)
  cat(sprintf("  Wrote %s\n", paths$pscmg_summed_csv))

  cat(paste0("\n  Terminal-anchor diagnostic (mean gap by calendar year and ",
             "treatment status):\n"))
  print(anchor, row.names = FALSE, digits = 4)
}

#################################
### figure ######################
#################################
{
  # Figure 1 and its full-support supplementary counterpart share one visual
  # grammar: classic axes, black intervals and paths, significance-coded points,
  # and y-axis labels in thousands of square metres.
  main_theme <- function(sz = FIG_BASE_SIZE) {
    theme_classic(base_size = sz) +
      theme(
        panel.grid.major.y = element_line(linewidth = 0.25, colour = "grey90"),
        panel.grid.minor = element_blank(),
        axis.text = element_text(colour = "grey20"),
        axis.title = element_text(colour = "grey10"),
        plot.title = element_text(size = sz, face = "bold", hjust = 0,
                                  margin = margin(b = 5)),
        legend.position = "none"
      )
  }

  # The vline sits at -0.5, BETWEEN the last untreated year and the designation
  # year, which is treated (post is inclusive of it).
  guides_layer <- function() {
    list(
      geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey25"),
      geom_vline(xintercept = -0.5, linetype = "dashed", linewidth = 0.25,
                 colour = "grey45")
    )
  }

  fg <- res[res$estimator == FIG_ESTIMATOR & res$group == FIG_GROUP &
            res$basis == FIG_BASIS & res$weight %in% FIG_WEIGHTS &
            !is.na(res$estimate), ]
  if (!setequal(unique(fg$weight), FIG_WEIGHTS)) {
    stop("The figure's series are incomplete; one of FIG_ESTIMATOR / FIG_GROUP ",
         "/ FIG_BASIS / FIG_WEIGHTS does not name a series in `res`.")
  }

  fg_main <- fg[fg$k >= FIG_K_MIN & fg$k <= FIG_K_MAX, ]
  main_y_range <- range(
    c(fg_main$ci_lo, fg_main$ci_hi, post_result$ci_low, post_result$ci_high),
    na.rm = TRUE)
  main_y_lim <- c(floor(main_y_range[1] / FIG_Y_STEP) * FIG_Y_STEP,
                  ceiling(main_y_range[2] / FIG_Y_STEP) * FIG_Y_STEP)
  main_y_breaks <- seq(main_y_lim[1], main_y_lim[2], by = FIG_Y_STEP)
  full_y_range <- range(c(fg$ci_lo, fg$ci_hi), na.rm = TRUE)
  full_y_lim <- c(floor(full_y_range[1] / FIG_Y_STEP) * FIG_Y_STEP,
                  ceiling(full_y_range[2] / FIG_Y_STEP) * FIG_Y_STEP)
  full_y_breaks <- seq(full_y_lim[1], full_y_lim[2], by = FIG_Y_STEP)
  thousands_label <- function(x) {
    format(x / 1000, trim = TRUE, scientific = FALSE, big.mark = ",")
  }

  significance_fill_scale <- function(show_guide = TRUE) {
    scale_fill_manual(
      values = SIGNIFICANCE_FILL,
      labels = c(
        "p >= 0.10" = expression(italic(p) >= 0.10),
        "p < 0.10" = expression(italic(p) < 0.10),
        "p < 0.05" = expression(italic(p) < 0.05)
      ),
      drop = FALSE,
      name = "Significance level",
      guide = if (show_guide) {
        guide_legend(
          direction = "horizontal",
          title.position = "top",
          title.hjust = 0.5,
          override.aes = list(shape = 21L, size = 2.8)
        )
      } else {
        "none"
      }
    )
  }

  full_panel_of <- function(w) {
    p <- fg[fg$weight == w, ]
    p <- p[order(p$k), ]
    ggplot(p, aes(x = k, y = estimate)) +
      guides_layer() +
      geom_segment(aes(xend = k, y = ci_lo, yend = ci_hi),
                   linewidth = 0.55, colour = "black", na.rm = TRUE) +
      geom_line(linewidth = 0.55, colour = "black", na.rm = TRUE) +
      geom_point(aes(fill = significance_level), size = 2.8, shape = 21L,
                 stroke = 0.8, colour = "black", na.rm = TRUE) +
      significance_fill_scale() +
      scale_x_continuous(
        breaks = seq(ceiling(K_MIN / 5) * 5L,
                     floor(K_MAX / 5) * 5L, by = 5L)) +
      scale_y_continuous(breaks = full_y_breaks, labels = thousands_label) +
      coord_cartesian(xlim = c(K_MIN - 0.5, K_MAX + 0.5),
                      ylim = full_y_lim, expand = FALSE) +
      labs(
        x = "Years since designation",
        y = "Difference in newly settled area\n(1,000 m² per PA per year)",
        title = "Event-time effects") +
      main_theme() +
      theme(
        legend.position = "bottom",
        legend.direction = "horizontal",
        plot.margin = margin(5.5, 8, 5.5, 5.5)
      )
  }

  main_panel_of <- function(w) {
    p <- fg_main[fg_main$weight == w, ]
    p <- p[order(p$k), ]
    ggplot(p, aes(x = k, y = estimate)) +
      guides_layer() +
      geom_segment(aes(xend = k, y = ci_lo, yend = ci_hi),
                   linewidth = 0.55, colour = "black", na.rm = TRUE) +
      geom_line(linewidth = 0.55, colour = "black", na.rm = TRUE) +
      geom_point(aes(fill = significance_level), size = 2.8, shape = 21L,
                 stroke = 0.8, colour = "black", na.rm = TRUE) +
      significance_fill_scale() +
      scale_x_continuous(breaks = seq(FIG_K_MIN, FIG_K_MAX, by = 5L)) +
      scale_y_continuous(breaks = main_y_breaks, labels = thousands_label) +
      coord_cartesian(xlim = c(FIG_K_MIN - 0.5, FIG_K_MAX + 0.5),
                      ylim = main_y_lim, expand = FALSE) +
      labs(
        x = "Years since designation",
        y = "Difference in newly settled area\n(1,000 m² per PA per year)",
        title = "A  Event-time effects") +
      main_theme() +
      theme(
        legend.position = "bottom",
        legend.direction = "horizontal",
        plot.margin = margin(5.5, 8, 5.5, 5.5)
      )
  }

  # Panel B is the headline estimand on its own axis: the summed
  # post-designation gap as a share of the summed counterfactual.
  coefficient_panel <- function() {
    share <- data.frame(
      estimate = post_result$share_pct,
      ci_low = post_result$share_ci_low_pct,
      ci_high = post_result$share_ci_high_pct,
      significance_level = significance_level_of(
        2 * pnorm(-abs(post_result$share_pct / post_result$share_se_pct))))
    y_lim <- range(c(0, share$ci_low, share$ci_high)) + c(-3, 3)
    ggplot(share, aes(x = 1, y = estimate)) +
      geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey25") +
      geom_segment(aes(xend = 1, y = ci_low, yend = ci_high),
                   linewidth = 0.55, colour = "black") +
      geom_point(aes(fill = significance_level), size = 2.8, shape = 21L,
                 stroke = 0.8, colour = "black") +
      significance_fill_scale(show_guide = FALSE) +
      scale_x_continuous(breaks = NULL, limits = c(0.72, 1.28)) +
      scale_y_continuous(labels = function(v) paste0(v, "%")) +
      coord_cartesian(ylim = y_lim, expand = FALSE) +
      labs(x = NULL, y = NULL, title = "B  Summed effect") +
      main_theme() +
      theme(
        panel.grid.major.y = element_line(linewidth = 0.25, colour = "grey90"),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        plot.title = element_text(size = FIG_BASE_SIZE - 0.5, lineheight = 1.0),
        plot.margin = margin(5.5, 5.5, 5.5, 4)
      )
  }

  p <- wrap_plots(c(lapply(FIG_WEIGHTS, main_panel_of),
                    list(coefficient_panel())),
                  nrow = 1L, widths = c(rep(4.6, length(FIG_WEIGHTS)), 1.9))
  p_full <- wrap_plots(lapply(FIG_WEIGHTS, full_panel_of),
                       ncol = length(FIG_WEIGHTS))

  ggsave(paths$pscmg_fig, plot = p, units = "cm", width = FIG_WIDTH_CM,
         height = 9, device = FIG_DEVICE)
  ggsave(paths$pscmg_fig_full, plot = p_full, units = "cm",
         width = FIG_WIDTH_CM, height = 9, device = FIG_DEVICE)
  cat(sprintf("\n  Wrote %s (%s, group=%s, basis=%s, weightings: %s)\n",
              paths$pscmg_fig, FIG_ESTIMATOR, FIG_GROUP, FIG_BASIS,
              paste(FIG_WEIGHTS, collapse = " + ")))
  cat(sprintf("  Wrote %s (appendix, full k support)\n",
              paths$pscmg_fig_full))
}

cat(sprintf("\n=== PA-level SCM summaries on settlement growth complete (%s) ===\n",
            elapsed_min(t_start)))
cat("Table:  ", paths$pscmg_csv, "\n", sep = "")
cat("Figure: ", paths$pscmg_fig, "\n", sep = "")
cat("Full:   ", paths$pscmg_fig_full, "\n", sep = "")
