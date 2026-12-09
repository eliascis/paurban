#####################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.avoided.R ##
### Signed net avoided settlement expansion from fitted PA pairs ####
#####################################################################
#
# Purpose: Sum the ridge-augmented SCM counterfactual-minus-observed
#          settlement FLOW over post-designation PA-years in the branch's main
#          good-pre-fit sample. The result is a SAMPLE TOTAL, not a global
#          extrapolation and not an average treatment effect.
#
#          THE SIGN IS DELIBERATE. gap_ascm is observed minus counterfactual,
#          so avoided expansion is -gap_ascm. Positive and negative PA-year
#          contributions are both retained: clipping at zero would discard
#          estimated increases and mechanically overstate avoidance.
#
#          THE WSF 2013-2015 TERMINAL-ANCHOR YEARS REMAIN IN THE TOTAL. They
#          are explicitly stamped in the output because dropping those rows is
#          not the documented sensitivity; that requires refitting with
#          YEAR_END = 2012, which also changes the fitted cohort population.
#
#          UNCERTAINTY follows the settlement-growth figure: resample countries
#          with replacement, carrying every PA-year contribution in a selected
#          country as one block. The reported 95% interval is estimate +/-
#          1.96 times the bootstrap standard error. It captures cross-country
#          heterogeneity in the ESTIMATED gaps, not uncertainty in the fitted
#          synthetic-control weights themselves.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.avoided.csv

source("code/paurban.config.R")

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  # The main reporting sample, identical to the settlement-growth figure and
  # the main_prefit TWFE rung. These are pre-treatment fit criteria only.
  REQUIRE_PRE_VAR <- TRUE
  MAX_NRMSE       <- 1

  # Match the settlement-growth figure's country-block-bootstrap convention.
  SEED <- 20260728L
  BOOT <- 1000L
  CI_MULTIPLIER <- 1.96

  TERMINAL_ANCHOR_FIRST <- 2013L

  paths$pascmg_panel <- file.path(
    paths$store_dir,
    "paurban.data.pascm.pseudopanel.settlement.growth.fst"
  )
  paths$pascmg_avoided <- file.path(
    paths$results_dir,
    "paurban.analysis.pascm.pseudopanel.settlement.growth.avoided.csv"
  )

  PANEL_COLUMNS <- c(
    "unit_id", "arm", "pair_id", "year", "k", "cohort", "post", "y",
    "gap_ascm", "gap_scm", "fit_run_id", "gid_0", "own_type",
    "own_type_lookup_md5", "n_cells", "no_growth", "sd_pre", "nrmse_ascm",
    "sample", "spec", "pair_spec",
    countryvar_interface_names
  )

  one_label <- function(x, label) {
    value <- unique(trimws(as.character(x)))
    if (length(value) != 1L || is.na(value) || !nzchar(value)) {
      stop("The pseudopanel does not carry one nonblank ", label, ".")
    }
    value
  }
}

#################################
### fitted pair panel ###########
#################################
{
  cat("=== Total avoided settlement expansion ===\n")
  t1 <- proc.time()

  if (!file.exists(paths$pascmg_panel)) {
    stop("Settlement-growth pseudopanel not found: ", paths$pascmg_panel,
         "\n  Run code/paurban.data.pascm.pseudopanel.settlement.growth.R first.")
  }

  pan <- read_fst(paths$pascmg_panel,
                  columns = pascm_optional_ownership_cols(paths$pascmg_panel,
                                                          PANEL_COLUMNS))
  pa  <- pascm_settlement_growth_pa_arm(pan)

  # The shared helper validates the complete current pseudopanel contract.
  # Tighten the local check to require BOTH arms on every pair-year rather than
  # merely equal arm totals over the whole artifact.
  pair_year <- pan %>%
    count(pair_id, year, name = "n_rows")
  if (any(pair_year$n_rows != 2L)) {
    stop("The pseudopanel does not contain exactly two rows per pair-year.")
  }
  pair_year_arm <- pan %>%
    count(pair_id, year, arm, name = "n_rows")
  if (any(pair_year_arm$n_rows != 1L) ||
      any(!pair_year_arm$arm %in% c(0L, 1L))) {
    stop("The pseudopanel does not contain one row per arm in every pair-year.")
  }

  if (anyNA(pan[c("unit_id", "arm", "pair_id", "year", "k", "post", "y",
                  "gap_ascm", "fit_run_id", "gid_0")]) ||
      any(!is.finite(pan$y)) || any(!is.finite(pan$gap_ascm))) {
    stop("The pseudopanel carries missing or non-finite keys, axes or outcomes.")
  }
  if (any(!pan$post %in% c(0L, 1L)) ||
      any(pan$post != as.integer(pan$k >= 0L))) {
    stop("The stored post indicator does not equal k >= 0.")
  }

  FIT_RUN_ID  <- one_label(pan$fit_run_id, "fit_run_id")
  SAMPLE_BASE <- one_label(pan$sample, "sample label")
  invisible(one_label(pan$spec, "spec label"))
  invisible(one_label(pan$pair_spec, "pair_spec label"))

  # Diagnostics define a PA-level reporting screen and therefore must be
  # single-valued within PA before one row is selected for the helper.
  diag_const <- pa %>%
    group_by(pa_uid) %>%
    summarise(
      across(c(sd_pre, nrmse_ascm, gid_0, cohort, fit_run_id),
             ~ n_distinct(.x, na.rm = FALSE)),
      .groups = "drop"
    )
  if (any(as.matrix(diag_const[-1L]) != 1L)) {
    stop("A fit diagnostic or PA attribute varies within pa_uid.")
  }

  dg <- pa %>%
    distinct(pa_uid, .keep_all = TRUE)
  scr <- papanel_pre_fit_screen(
    dg,
    max_nrmse     = MAX_NRMSE,
    require_pre_var = REQUIRE_PRE_VAR
  )
  keep_ids <- dg$pa_uid[scr$keep]
  if (!length(keep_ids)) stop("The good-pre-fit screen excludes every PA.")

  cat(sprintf("  %s fitted pairs; %s pass the main pre-fit screen (%s)\n",
              fmt_n(nrow(dg)), fmt_n(length(keep_ids)), elapsed_min(t1)))
}

#################################
### signed net total ############
#################################
{
  t2 <- proc.time()

  # Build the two-arm contrast explicitly. This gives the total a second route
  # from the stored artifact and proves that it is the negative of gap_ascm,
  # rather than relying on the sign convention alone.
  pair_post <- pan %>%
    filter(pair_id %in% keep_ids, k >= 0L) %>%
    select(pair_id, year, k, arm, y) %>%
    pivot_wider(names_from = arm, values_from = y, names_prefix = "arm_")

  gap_post <- pa %>%
    filter(pa_uid %in% keep_ids, k >= 0L) %>%
    transmute(pair_id = pa_uid, year, k, cohort, gid_0, gap_ascm)

  post <- gap_post %>%
    inner_join(pair_post, by = c("pair_id", "year", "k"))

  if (nrow(post) != nrow(gap_post) ||
      !all(c("arm_0", "arm_1") %in% names(post)) ||
      anyNA(post[c("arm_0", "arm_1")])) {
    stop("The screened post-period rows cannot be paired one-to-one by arm.")
  }

  identity_error <- max(abs((post$arm_1 - post$arm_0) - post$gap_ascm))
  if (!is.finite(identity_error) || identity_error > 1e-8) {
    stop(sprintf(paste0("Observed minus synthetic does not reproduce gap_ascm ",
                        "(maximum absolute error %.3g)."), identity_error))
  }

  total_from_gap  <- -sum(post$gap_ascm)
  total_from_arms <- sum(post$arm_0 - post$arm_1)
  total_tolerance <- max(1e-6, 1e-10 * max(abs(total_from_gap),
                                           abs(total_from_arms)))
  if (!is.finite(total_from_gap) || !is.finite(total_from_arms) ||
      abs(total_from_gap - total_from_arms) > total_tolerance) {
    stop("The gap-based and two-arm avoided-expansion totals disagree.")
  }

  # THE POOLED ESTIMAND THROUGH THE SHARED DEFINITION (pascm_summed_gap() in the
  # config): every PA-year of the main sample, the synthetic arm as the
  # counterfactual, countries as bootstrap blocks.
  est <- pa %>%
    filter(pa_uid %in% keep_ids) %>%
    transmute(pair_id = pa_uid, year, k, gid_0, gap_ascm) %>%
    inner_join(pan %>% filter(arm == 0L) %>% select(pair_id, year, cf = y),
               by = c("pair_id", "year"))
  n_country <- n_distinct(est$gid_0)
  if (nrow(est) != sum(pa$pa_uid %in% keep_ids) || n_country < 2L || BOOT < 2L) {
    stop("The main-sample PA-years do not pair one-to-one with the synthetic arm, ",
         "or the country block bootstrap has too few clusters/replicates.")
  }

  set.seed(SEED)
  sg <- pascm_summed_gap(est$gap_ascm, est$cf, est$k >= 0L, est$gid_0,
                         boot = BOOT, z = CI_MULTIPLIER)
  if (abs(-sg$total_m2 - total_from_gap) > total_tolerance) {
    stop("The shared summed-gap estimand disagrees with the two-arm total.")
  }
  bootstrap_se_m2 <- sg$total_se_m2
  ci_low_m2  <- total_from_gap - CI_MULTIPLIER * bootstrap_se_m2
  ci_high_m2 <- total_from_gap + CI_MULTIPLIER * bootstrap_se_m2
  if (!all(is.finite(c(bootstrap_se_m2, ci_low_m2, ci_high_m2, sg$share_pct,
                       sg$share_se_pct))) ||
      bootstrap_se_m2 <= 0 || ci_low_m2 > total_from_gap ||
      ci_high_m2 < total_from_gap) {
    stop("The country-block-bootstrap uncertainty interval is invalid.")
  }

  terminal_years <- sort(unique(
    post$year[post$year >= TERMINAL_ANCHOR_FIRST]
  ))
  terminal_included <- length(terminal_years) > 0L

  SAMPLE_LABEL <- paste0(
    SAMPLE_BASE,
    " | good pre-fit: sd_pre > 0 & nrmse_ascm <= ", MAX_NRMSE
  )

  out <- data.frame(
    estimand = paste0(
      "signed net counterfactual minus observed settlement expansion over ",
      "post-designation PA-years"
    ),
    estimator = "ridge-augmented SCM (ASCM)",
    sign_convention = "positive means counterfactual expansion exceeds observed",
    fit_run_id = FIT_RUN_ID,
    sample = SAMPLE_LABEL,
    post_rule = "k >= 0",
    cohort_min = min(post$cohort),
    cohort_max = max(post$cohort),
    year_min = min(post$year),
    year_max = max(post$year),
    k_min = min(post$k),
    k_max = max(post$k),
    n_pa = n_distinct(post$pair_id),
    n_pa_years = nrow(post),
    n_countries = n_distinct(post$gid_0),
    total_avoided_settlement_expansion_m2 = total_from_gap,
    total_avoided_settlement_expansion_km2 = total_from_gap / 1e6,
    uncertainty_method = paste0(
      "country block bootstrap of signed country totals; ",
      "normal 95% CI = estimate +/- 1.96*se"
    ),
    bootstrap_seed = SEED,
    bootstrap_replicates = BOOT,
    bootstrap_clusters = n_country,
    bootstrap_standard_error_m2 = bootstrap_se_m2,
    bootstrap_ci_low_m2 = ci_low_m2,
    bootstrap_ci_high_m2 = ci_high_m2,
    bootstrap_standard_error_km2 = bootstrap_se_m2 / 1e6,
    bootstrap_ci_low_km2 = ci_low_m2 / 1e6,
    bootstrap_ci_high_km2 = ci_high_m2 / 1e6,
    counterfactual_settlement_expansion_km2 = sg$cf_total_m2 / 1e6,
    relative_change_pct = sg$share_pct,
    relative_change_se_pct = sg$share_se_pct,
    relative_change_ci_low_pct = sg$share_ci_low_pct,
    relative_change_ci_high_pct = sg$share_ci_high_pct,
    relative_change_p_value = sg$p_value,
    pre_designation_relative_gap_pct = sg$pre_share_pct,
    pre_designation_relative_gap_se_pct = sg$pre_share_se_pct,
    terminal_anchor_first_year = TERMINAL_ANCHOR_FIRST,
    terminal_anchor_years_included = terminal_included,
    terminal_anchor_years = if (terminal_included) {
      paste(terminal_years, collapse = ",")
    } else {
      "none"
    },
    stringsAsFactors = FALSE
  )

  if (out$n_pa != length(keep_ids)) {
    stop("A main-sample PA has no post-designation observation.")
  }

  cat(sprintf(paste0("  %s PA-years over %s PAs and %s countries\n",
                     "  signed net avoided expansion: %.6f m2 (%.6f km2)\n",
                     "  country-block 95%% CI: [%.6f, %.6f] m2 ",
                     "([%.6f, %.6f] km2); se %.6f m2\n"),
              fmt_n(out$n_pa_years), fmt_n(out$n_pa),
              fmt_n(out$n_countries),
              out$total_avoided_settlement_expansion_m2,
              out$total_avoided_settlement_expansion_km2,
              out$bootstrap_ci_low_m2, out$bootstrap_ci_high_m2,
              out$bootstrap_ci_low_km2, out$bootstrap_ci_high_km2,
              out$bootstrap_standard_error_m2))
  cat(sprintf(paste0("  relative to the summed counterfactual (%.1f km2): %.2f%% ",
                     "(se %.2f; 95%% CI %.2f to %.2f; p = %.4f)\n",
                     "  pre-designation placebo: %.2f%% (se %.2f)\n"),
              out$counterfactual_settlement_expansion_km2, out$relative_change_pct,
              out$relative_change_se_pct, out$relative_change_ci_low_pct,
              out$relative_change_ci_high_pct, out$relative_change_p_value,
              out$pre_designation_relative_gap_pct,
              out$pre_designation_relative_gap_se_pct))
  if (terminal_included) {
    cat("  WARNING: includes the unresolved WSF 2013-2015 terminal-anchor years.\n")
  }
  cat(sprintf("  pair identity verified (max absolute error %.3g; %s)\n",
              identity_error, elapsed_min(t2)))
}

#################################
### write #######################
#################################
{
  header <- paste0(
    "# paurban.analysis.pascm.pseudopanel.settlement.growth.avoided.R | ",
    "ONE-ROW SAMPLE TOTAL conditional on the stored ASCM counterfactuals, with ",
    "the same summed gap as a share of the summed post-designation counterfactual ",
    "(relative_change_pct; negative means less growth than the counterfactual). ",
    "Positive means less observed settlement expansion than the fitted ",
    "counterfactual; negative PA-year contributions are retained. This is not ",
    "a global extrapolation. Uncertainty is a 1,000-replicate country block ",
    "bootstrap with CI = estimate +/- 1.96*se; it captures cross-country ",
    "heterogeneity in the estimated gaps but not uncertainty in the fitted ",
    "synthetic-control weights. The current ",
    "total includes the unresolved WSF 2013-2015 terminal-anchor years."
  )
  atomic_write_csv(out, paths$pascmg_avoided, header = header)

  check <- read.csv(paths$pascmg_avoided, comment.char = "#",
                    stringsAsFactors = FALSE, check.names = FALSE)
  value_col <- "total_avoided_settlement_expansion_m2"
  if (nrow(check) != 1L || !value_col %in% names(check) ||
      !is.finite(check[[value_col]]) ||
      abs(check[[value_col]] - total_from_gap) > total_tolerance ||
      any(!is.finite(unlist(check[c(
        "bootstrap_standard_error_m2", "bootstrap_ci_low_m2",
        "bootstrap_ci_high_m2"
      )]))) ||
      abs(check$bootstrap_standard_error_m2 - bootstrap_se_m2) >
        total_tolerance ||
      check$bootstrap_replicates != BOOT ||
      check$bootstrap_clusters != n_country ||
      check$bootstrap_ci_low_m2 > check[[value_col]] ||
      check$bootstrap_ci_high_m2 < check[[value_col]]) {
    stop("The written avoided-expansion CSV failed read-back validation.")
  }

  cat(sprintf("  one row -> %s\n", paths$pascmg_avoided))
  cat(sprintf("=== Done in %s ===\n", elapsed_min(t_start)))
}
