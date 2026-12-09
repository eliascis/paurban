##################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.R ##
### TWFE on the PA / SYNTHETIC-CONTROL PAIR PANEL ################
##################################################################
#
# Purpose: Regression robustness for the appendix. The headline is the summed
#          gap (pascm_summed_gap() in the config); this script estimates the
#          post-designation change in each PA's treated-minus-synthetic gap by
#          regression, on the pair-local gap. Nine models: (1) every fitted PA
#          in the positive-2000-settlement universe; (2) good pre-treatment
#          fit; (3) PA size > 10 cells; (4) at least 20 fitted donors; then,
#          on the column-2 main sample, (5) calendar-year, (6) country x year
#          and (7) country x year plus biome x year fixed effects; and, in
#          place of calendar-year effects, (8) one indicator for 2013-2015 and
#          (9) the same indicator plus its interaction with the
#          post-designation indicator. The table fragment shows (2), (5), (6)
#          and (9).
#
#          WHAT IDENTIFIES EACH. With PA-pair effects alone, each PA's own
#          pre-designation gap is its baseline. Once calendar-year effects
#          enter, `post` is identified by comparing already-designated with
#          not-yet-designated PAs in the same year, and with country x year
#          effects only within the same country and year, so countries without
#          staggered designations no longer contribute.
#
#          THE PAIR PANEL IS THE ONLY PLACE ON THIS BRANCH WHERE treat_post IS
#          A REAL REGRESSOR. Every row of every gap database is a treated PA --
#          the fitting script admits exactly one treated unit and writes only
#          the gap -- so there treat_post would degenerate to k >= 0. Here arm 0
#          carries the synthetic control and the contrast exists.
#
#          In the primary regression the synthetic control enters directly via
#          gap_ascm, one series per PA with pair fixed effects.
#
#          TWO THINGS TO CARRY WITH THE NUMBER, neither of them a defect to fix
#          here. (1) THE CLUSTERED SE IS OPTIMISTIC: the synthetic control is a
#          FITTED object entering as if it were data, so this ignores the
#          uncertainty in the weights, which the branch's in-space placebos and
#          the fig sibling's paired country bootstrap do not. (2) THE
#          COEFFICIENT IS APPROXIMATELY THE MEAN POST-PERIOD GAP rather than an
#          independent contrast: the weights are chosen to minimise
#          pre-treatment error, so the pre-period gap is near zero BY
#          CONSTRUCTION and the pre/post difference is nearly its post half
#          alone.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.html
#          results/paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.csv
#          pub/tables/tab.pascm.pseudopanel.settlement.growth.twfe.tex

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(fixest)
  library(texreg)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  N_THREADS <- 10L

  # The pair panel's unit is unit_id; the fixed effects are named here.
  FE_PAIR   <- "pair_id"
  FE_GLOBAL <- "unit_id + year"

  # THE CREDIBILITY SCREEN, TAKEN VERBATIM FROM
  # paurban.analysis.papanel.scm.settlement.growth.fig.R, so the screened rungs
  # use the published gap curve's rule and not a second rule that
  # merely resembles it. Both criteria use PRE-TREATMENT information only, which
  # is what makes this screening rather than fishing: neither can select on the
  # estimand. DO NOT relax that -- a screen on the post-period, or on the gap
  # itself, would.
  #
  # (1) A FLAT PRE-TREATMENT PATH CANNOT IDENTIFY WEIGHTS. sd_pre = 0 means the
  # PA gained no settlement in any pre-treatment year, so every weight vector
  # fits it equally well and rmspe_pre is ~0 BY CONSTRUCTION rather than by
  # merit. Its synthetic control is a static-donor mean and no misfit rule can
  # catch it -- its fit is perfect. Carried on the panel as flat_pre, which is
  # threshold-free.
  #
  # (2) A PRE-FIT THAT LOSES TO A CONSTANT IS NOT A FIT. nrmse_ascm below 1 means
  # the synthetic control beats predicting the PA's own pre-treatment mean; at or
  # above 1 it does not, and the counterfactual carries no information the
  # post-period could be read against.
  REQUIRE_PRE_VAR <- TRUE
  MAX_NRMSE       <- 1

  # Models 8 and 9 replace the calendar-year effects with one indicator for the
  # last three years of the record, in which measured settlement growth rises.
  INDICATOR_FIRST <- 2013L

  # ONE PAIR PANEL, and it is the branch's own. It contains every technically
  # fitted PA with positive settlement in 2000; all reporting screens below are
  # applied to pairs and never trigger an SCM refit.
  paths$pascm_g <- file.path(
    paths$store_dir, "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  paths$twfe_html <- file.path(
    paths$results_dir,
    "paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.html")
  paths$twfe_csv <- file.path(
    paths$results_dir,
    "paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.csv")
  paths$twfe_tex <- file.path(
    paths$tables_dir,
    "tab.pascm.pseudopanel.settlement.growth.twfe.tex")

  setFixest_nthreads(N_THREADS)

  # A model that silently dropped a collinear column is not estimating the
  # contrast it appears to. Fatal here: with one regressor a drop means there
  # is no estimate at all, and in the indicator models it means the indicator
  # or the post-designation coefficient is not the one the table names.
  assert_no_collin <- function(m, tag) {
    k <- length(m$collin.var)
    if (k) {
      stop(sprintf("%s dropped %d collinear term(s): %s", tag, k,
                   paste(m$collin.var, collapse = ", ")))
    }
    invisible(0L)
  }
}

#################################
### the pair panel ##############
#################################
{
  cat("=== TWFE on the PA / synthetic-control pair panel ===\n")
  t1 <- proc.time()

  if (!file.exists(paths$pascm_g)) {
    stop("Pair panel not found: ", paths$pascm_g,
         "\n  Run code/paurban.data.pascm.pseudopanel.settlement.growth.R ",
         "first.")
  }
  pan <- read_fst(paths$pascm_g,
                  columns = c("unit_id", "arm", "pair_id", "year", "k", "post",
                              "y", "treat_post", "gid_0", "stratum_id",
                              "biome_raster", "gap_ascm",
                              "flat_pre", "sd_pre", "nrmse_ascm",
                              "n_cells", "n_donors_fit",
                              "settlement_2000",
                              "sample", "spec", "pair_spec"))

  # The provenance rides on every row rather than in a sidecar, so this script
  # reports a sample it never selected without being told what it was. Asserted
  # constant, because a panel concatenated from two vintages would otherwise be
  # reported under whichever label happened to land first.
  SAMPLE_LABEL <- unique(pan$sample)
  SPEC_LABEL   <- unique(pan$spec)
  PAIR_LABEL   <- unique(pan$pair_spec)
  if (length(SAMPLE_LABEL) != 1L || length(SPEC_LABEL) != 1L ||
      length(PAIR_LABEL) != 1L) {
    stop("The pair panel carries more than one sample, spec or pair_spec ",
         "label, so it is not one build's output. Rebuild it.")
  }

  if (sum(pan$arm == 1L) != sum(pan$arm == 0L)) {
    stop("The two arms are not of equal height; the panel is not paired.")
  }
  if (any(pan$treat_post == 1L & pan$arm == 0L)) {
    stop("treat_post is set on a synthetic-control row.")
  }
  if (anyNA(pan$y) || anyNA(pan$gap_ascm) || anyNA(pan$treat_post) ||
      anyNA(pan$unit_id) || anyNA(pan$pair_id) || anyNA(pan$year) ||
      anyNA(pan$k) || anyNA(pan$post) || anyNA(pan$gid_0) ||
      anyNA(pan$stratum_id) || anyNA(pan$biome_raster) ||
      anyNA(pan$settlement_2000)) {
    stop("The pair panel carries NA in the outcome, the regressor or a key.")
  }
  if (any(pan$post != as.integer(pan$k >= 0L))) {
    stop("The pair panel's post indicator disagrees with event time.")
  }
  if (any(!is.finite(pan$settlement_2000)) ||
      any(pan$settlement_2000 <= 0)) {
    stop("The pair panel violates the upstream positive-settlement rule in 2000.")
  }

  n_pair <- length(unique(pan$pair_id))
  cat(sprintf("  %s rows = %s pairs x 2 arms x %d years, %s countries\n",
              fmt_n(nrow(pan)), fmt_n(n_pair), length(unique(pan$year)),
              fmt_n(length(unique(pan$gid_0)))))
  cat(sprintf("  sample:    %s\n", SAMPLE_LABEL))
  cat(sprintf("  spec:      %s\n", SPEC_LABEL))
  cat(sprintf("  pair spec: %s (%s)\n", PAIR_LABEL, elapsed_min(t1)))

  ### sequential reporting samples ###
  #
  # Applied to PAIRS, not rows, and through pair_id, so a screened-out PA leaves
  # WITH its synthetic control. Pre-fit defines the main sample. Size and donor
  # count are cumulative sensitivity rungs; the FE columns return to the main
  # sample. The pair panel carries flat_pre already derived; the helper works
  # off sd_pre, which rides beside it, so both routes give the same pairs.
  u_all <- pan[!duplicated(pan$pair_id),
               c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm")]
  scr <- papanel_pre_fit_screen(u_all, max_nrmse = MAX_NRMSE,
                                require_pre_var = REQUIRE_PRE_VAR)
  keep_prefit <- u_all$pair_id[scr$keep]
  if (!identical(scr$flat, u_all$flat_pre == 1L)) {
    stop("The helper's flat_pre disagrees with the column the pair panel ",
         "carries; the two are not the same rule.")
  }
  pan_prefit <- pan[pan$pair_id %in% keep_prefit, ]

  ps_input <- pan[!duplicated(pan$pair_id),
                  c("pair_id", "n_cells", "n_donors_fit")]
  ps_input$pa_uid <- ps_input$pair_id
  ps_input$n_donors <- ps_input$n_donors_fit
  ps <- papanel_scm_structural_screen(ps_input)
  pan_size <- pan_prefit[
    pan_prefit$pair_id %in% ps$pa_uid[ps$keep_cells], ]
  pan_donor <- pan_size[
    pan_size$pair_id %in% ps$pa_uid[ps$keep_donors], ]
  balanced <- vapply(list(pan_prefit, pan_size, pan_donor), function(d) {
    sum(d$arm == 1L) == sum(d$arm == 0L)
  }, logical(1))
  if (!all(balanced)) {
    stop("A pre-fit/size/donor restriction broke the pairing.")
  }

}

#################################
### the fit #####################
#################################
{
  cat("\n=== Fitting ===\n")
  t2 <- proc.time()

  fit_one <- function(d, estimand = c("pair_gap", "global_year"), tag,
                      extra_fe = NULL, extra_rhs = NULL) {
    estimand <- match.arg(estimand)
    if (estimand == "pair_gap") {
      # gap_ascm is pair-level and repeated on the two arm rows. Keep one copy --
      # the treated arm -- so duplicating the same gap cannot double the weight.
      d <- d[d$arm == 1L, ]
      fe_text <- paste(c(FE_PAIR, extra_fe), collapse = " + ")
      # DID_REGRESSOR stays the first term, so row 1 of the coefficient table is
      # the post-designation coefficient in every model.
      fml <- as.formula(sprintf("gap_ascm ~ %s | %s",
                                paste(c(DID_REGRESSOR, extra_rhs), collapse = " + "),
                                fe_text))
    } else {
      fml <- as.formula(sprintf("y ~ %s | %s", DID_REGRESSOR, FE_GLOBAL))
      fe_text <- "unit + global year"
    }
    m <- feols(fml, data = d, cluster = ~gid_0, notes = FALSE)
    assert_no_collin(m, sprintf("settlement growth / pair panel / %s / %s",
                                fe_text, tag))
    used <- seq_len(nrow(d))
    removed <- m$obs_selection$obsRemoved
    if (length(removed)) used <- used[!used %in% -removed]
    if (length(used) != nobs(m)) {
      stop("Could not reconstruct the actual estimation rows for ", tag, ".")
    }
    if (estimand == "pair_gap") {
      # On the PA arm, y - gap_ascm is exactly the augmented-synthetic path.
      # Compute the mean only over rows actually used by the regression.
      scm_values <- d$y[used] - d$gap_ascm[used]
    } else {
      used_arm0 <- used[d$arm[used] == 0L]
      if (!length(used_arm0)) {
        stop("The global-year model retained no synthetic-control observations.")
      }
      scm_values <- d$y[used_arm0]
    }
    if (any(!is.finite(scm_values))) {
      stop("The estimation-sample SCM outcome contains non-finite values.")
    }
    scm_mean <- mean(scm_values)
    n_pair_used <- length(unique(d$pair_id[used]))
    n_clus_used <- length(unique(d$gid_0[used]))
    ct <- coeftable(m); ci <- confint(m)
    cat(sprintf("  [%s]\n", tag))
    cat(sprintf("    %s = %.4f  (se %.4f)  t %.2f  p %.3g  95%% CI [%.4f, %.4f]\n",
                DID_REGRESSOR, ct[1, 1], ct[1, 2], ct[1, 3], ct[1, 4],
                ci[1, 1], ci[1, 2]))
    if ("late" %in% rownames(ct)) {
      cat(sprintf("    indicator %d-2015 = %.4f  (se %.4f)  p %.3g\n", INDICATOR_FIRST,
                  ct["late", 1], ct["late", 2], ct["late", 4]))
    }
    if ("post_late" %in% rownames(ct)) {
      cat(sprintf("    post-designation x %d-2015 = %.4f  (se %.4f)  p %.3g\n",
                  INDICATOR_FIRST, ct["post_late", 1], ct["post_late", 2],
                  ct["post_late", 4]))
    }
    cat(sprintf("    n = %s | FE: %s | clusters: %s countries\n",
                fmt_n(nobs(m)), fe_text,
                fmt_n(n_clus_used)))
    cat(sprintf("    SCM mean = %.4f m2/PA/year over estimation rows\n",
                scm_mean))
    list(m = m, ct = ct, estimand = estimand,
         n_pair = n_pair_used, n_clus = n_clus_used,
         scm_mean = scm_mean)
  }

  cat(sprintf("  PRIMARY: gap_ascm ~ %s | %s, cluster = gid_0\n",
              DID_REGRESSOR, FE_PAIR))
  cat("  m2 newly settled per year, summed over the PA\n")
  f1 <- fit_one(pan, "pair_gap", "(1) fitted baseline-settled universe")
  f2 <- fit_one(pan_prefit, "pair_gap", "(2) + good pre-treatment fit")
  f3 <- fit_one(pan_size, "pair_gap", "(3) + PA size > 10 cells")
  f4 <- fit_one(pan_donor, "pair_gap", "(4) + fitted donors >= 20")
  f_year <- fit_one(pan_prefit, "pair_gap", "(5) main sample + calendar-year FE",
                    extra_fe = "year")
  f5 <- fit_one(pan_prefit, "pair_gap", "(6) main sample + country x year FE",
                extra_fe = "gid_0^year")
  f6 <- fit_one(pan_prefit, "pair_gap",
                "(7) main sample + biome x year FE on top of country x year FE",
                extra_fe = c("gid_0^year", "biome_raster^year"))

  ### one indicator for the last three years in place of calendar-year effects ###
  #
  # Model 8: the indicator is common to all PA-years (ledger only). Model 9 adds
  # its interaction with the post-designation indicator, so the post-designation
  # coefficient is the change up to 2012, the interaction the additional change
  # in 2013-2015, and the indicator is identified only from PA-years that are
  # not yet designated.
  pan_prefit$late      <- as.integer(pan_prefit$year >= INDICATOR_FIRST)
  pan_prefit$post_late <- pan_prefit[[DID_REGRESSOR]] * pan_prefit$late
  f_ind <- fit_one(pan_prefit, "pair_gap",
                   sprintf("(8) main sample + indicator for %d-2015", INDICATOR_FIRST),
                   extra_rhs = "late")
  f_int <- fit_one(pan_prefit, "pair_gap",
                   sprintf("(9) main sample + indicator for %d-2015 x post-designation",
                           INDICATOR_FIRST),
                   extra_rhs = c("late", "post_late"))

  tr  <- pan_prefit[pan_prefit$arm == 1L, ]
  und <- tr$late == 1L & tr[[DID_REGRESSOR]] == 0L
  und_support <- c(pa = length(unique(tr$pair_id[und])), pa_years = sum(und),
                   countries = length(unique(tr$gid_0[und])))
  cat(sprintf("    undesignated from %d on: %s PA-years of %s PAs in %s countries\n",
              INDICATOR_FIRST, fmt_n(und_support[["pa_years"]]), fmt_n(und_support[["pa"]]),
              fmt_n(und_support[["countries"]])))
  rm(tr); invisible(gc())

  cat("  THE CLUSTER COUNT GOVERNS THE SE, not the row count.\n")

  # THE DESCRIPTIVE CROSS-CHECK. The table carries no notes by construction, so
  # this log is the only place the estimate can be read against anything. A
  # coefficient far from the raw post-minus-pre gap, or of the other sign, means
  # the fixed effects are not absorbing what the spec says they are.
  gap_check <- function(d, tag) {
    tr <- d[d$arm == 1L, ]
    g_post <- mean(tr$gap_ascm[tr$k >= 0L])
    g_pre  <- mean(tr$gap_ascm[tr$k < 0L])
    cat(sprintf("  raw mean gap [%s]: post %.4f, pre %.4f, difference %.4f\n",
                tag, g_post, g_pre, g_post - g_pre))
  }
  gap_check(pan, "fitted baseline-settled universe")
  gap_check(pan_prefit, "+ good pre-treatment fit")
  gap_check(pan_size, "+ PA size > 10 cells")
  gap_check(pan_donor, "+ fitted donors >= 20")
  # THE POOLED PRE-PERIOD MEAN GAP IS NOT ZERO, AND EXPECTING IT TO BE IS THE
  # MISTAKE THIS LINE EXISTS TO PREVENT. The weights minimise pre-treatment
  # RMSPE PER PA; the mean gap pooled over PAs is a different quantity and the
  # two do not coincide -- especially with many PAs carrying no pre-treatment
  # growth at all, where the ridge fits around an identically zero path. So the
  # pre-period is doing real work in the coefficient and is worth reading on its
  # own before the estimate is called an effect.
  cat(sprintf(paste0("  the pre-period gap is NOT zero -- the weights minimise ",
                     "pre-treatment RMSPE per PA, not the pooled mean (%s)\n"),
              elapsed_min(t2)))

}

#################################
### the table ###################
#################################
{
  cat("\n=== Writing the table ===\n")
  t3 <- proc.time()

  fit_objects <- list(f1, f2, f3, f4, f_year, f5, f6, f_ind, f_int)
  model_keys <- c("fit_universe", "main_prefit", "size_sensitivity",
                  "donor_sensitivity", "main_year_fe", "main_country_year_fe",
                  "main_country_biome_year_fe", "main_indicator_2013_2015",
                  "main_indicator_2013_2015_interaction")
  model_labels <- c("Fit universe", "Main: pre-fit", "Size sensitivity",
                    "Donor sensitivity", "Main + calendar-year FE",
                    "Main + country x year FE",
                    "Main + country x year + biome x year FE",
                    "Main + indicator for 2013-2015",
                    "Main + indicator for 2013-2015 x post-designation (estimate: to 2012)")
  twfe_out <- do.call(rbind, lapply(seq_along(fit_objects), function(i) {
    x <- fit_objects[[i]]
    ci <- confint(x$m)
    data.frame(
      model = i,
      model_key = model_keys[i],
      model_label = model_labels[i],
      estimate = unname(x$ct[1, 1]),
      std_error = unname(x$ct[1, 2]),
      p_value = unname(x$ct[1, 4]),
      ci_low = unname(ci[1, 1]),
      ci_high = unname(ci[1, 2]),
      scm_mean = x$scm_mean,
      n_obs = nobs(x$m),
      n_pa = x$n_pair,
      n_countries = x$n_clus,
      sample = SAMPLE_LABEL,
      stringsAsFactors = FALSE
    )
  }))
  # The indicator models add columns at the end, so the existing columns of the
  # ledger keep their names and order. NA where a column does not apply.
  term_or_na <- function(x, term, j) {
    if (term %in% rownames(x$ct)) unname(x$ct[term, j]) else NA_real_
  }
  twfe_out$indicator_estimate    <- vapply(fit_objects, term_or_na, numeric(1), term = "late", j = 1L)
  twfe_out$indicator_std_error   <- vapply(fit_objects, term_or_na, numeric(1), term = "late", j = 2L)
  twfe_out$indicator_p_value     <- vapply(fit_objects, term_or_na, numeric(1), term = "late", j = 4L)
  twfe_out$interaction_estimate  <- vapply(fit_objects, term_or_na, numeric(1), term = "post_late", j = 1L)
  twfe_out$interaction_std_error <- vapply(fit_objects, term_or_na, numeric(1), term = "post_late", j = 2L)
  twfe_out$interaction_p_value   <- vapply(fit_objects, term_or_na, numeric(1), term = "post_late", j = 4L)
  is_ind <- !is.na(twfe_out$indicator_estimate)
  twfe_out$undesignated_pa           <- ifelse(is_ind, und_support[["pa"]], NA_integer_)
  twfe_out$undesignated_pa_years     <- ifelse(is_ind, und_support[["pa_years"]], NA_integer_)
  twfe_out$undesignated_countries    <- ifelse(is_ind, und_support[["countries"]], NA_integer_)
  write.csv(twfe_out, paths$twfe_csv, row.names = FALSE)
  cat(sprintf("  -> %s (%d models)\n", paths$twfe_csv, nrow(twfe_out)))

  # Manuscript table fragment, following the Pathreat integration convention:
  # this producer owns only the tabular body. The manuscript owns the float,
  # caption, label, notes, tabular declaration and horizontal rules. Shown: the
  # main sample with PA-pair effects, plus calendar-year effects, plus
  # country-by-year effects, and, in place of calendar-year effects, one
  # indicator for 2013-2015 with its interaction with the post-designation
  # indicator.
  # `term` is a row of the coefficient table; a model without it leaves the
  # cell empty.
  tex_estimate <- function(x, term = 1L) {
    if (is.character(term) && !term %in% rownames(x$ct)) return("")
    p <- x$ct[term, 4]
    stars <- if (p < 0.01) {
      "^{***}"
    } else if (p < 0.05) {
      "^{**}"
    } else if (p < 0.10) {
      "^{*}"
    } else {
      ""
    }
    sprintf("$%.3f%s$", x$ct[term, 1], stars)
  }
  tex_se <- function(x, term = 1L) {
    if (is.character(term) && !term %in% rownames(x$ct)) return("")
    sprintf("$(%.3f)$", x$ct[term, 2])
  }
  tex_n <- function(x) format(x, big.mark = ",", scientific = FALSE,
                              trim = TRUE)
  tex_mean <- function(x) formatC(x, format = "f", digits = 3,
                                  big.mark = ",")
  shown <- list(f2, f_year, f5, f_int)
  row_shown <- function(f, ...) {
    paste(vapply(shown, f, character(1), ...), collapse = " & ")
  }
  tex_lines <- c(
    paste0(" & {\\shortstack{(1)\\\\PA-pair\\\\effects}}",
           " & {\\shortstack{(2)\\\\+ calendar-year\\\\effects}}",
           " & {\\shortstack{(3)\\\\+ country-by-year\\\\effects}}",
           " & {\\shortstack{(4)\\\\+ indicator for\\\\2013--2015}} \\\\"),
    "\\midrule",
    sprintf("Post-designation & %s \\\\", row_shown(tex_estimate)),
    sprintf(" & %s \\\\", row_shown(tex_se)),
    sprintf("Years %d--2015 & %s \\\\", INDICATOR_FIRST, row_shown(tex_estimate, term = "late")),
    sprintf(" & %s \\\\", row_shown(tex_se, term = "late")),
    sprintf("Post-designation $\\times$ years %d--2015 & %s \\\\", INDICATOR_FIRST,
            row_shown(tex_estimate, term = "post_late")),
    sprintf(" & %s \\\\", row_shown(tex_se, term = "post_late")),
    "\\midrule",
    "PA-pair fixed effects & Yes & Yes & Yes & Yes \\\\",
    "Calendar-year fixed effects & No & Yes & Yes & No \\\\",
    "Country-by-year fixed effects & No & No & Yes & No \\\\",
    sprintf("Protected areas & %s \\\\", row_shown(function(x) tex_n(x$n_pair))),
    sprintf("Observations & %s \\\\", row_shown(function(x) tex_n(nobs(x$m)))),
    sprintf("Countries (clusters) & %s \\\\", row_shown(function(x) tex_n(x$n_clus))),
    sprintf("SCM mean & %s", row_shown(function(x) tex_mean(x$scm_mean)))
  )
  dir.create(dirname(paths$twfe_tex), recursive = TRUE, showWarnings = FALSE)
  writeLines(tex_lines, paths$twfe_tex)
  cat(sprintf(paste0("  -> %s (main sample: pair, + year, + country x year effects, ",
                     "+ indicator x post-designation)\n"),
              paths$twfe_tex))

  # BARE BY REQUEST: no caption, no note. custom.note = "" is what removes
  # texreg's significance-stars footnote; the include.* arguments belong to
  # extract.fixest and reach it through htmlreg's `...`. What remains is the
  # coefficient, its SE, Num. obs. and the two FE group counts.
  #
  # The table is self-describing despite having no caption: estimand, screening,
  # upstream sample label, pair count, and inference dimension are explicit.
  htmlreg(lapply(fit_objects, function(x) x$m),
          file               = paths$twfe_html,
          custom.model.names = c("(1) Fit universe", "(2) Main: pre-fit",
                                 "(3) Size sensitivity",
                                 "(4) Donor sensitivity",
                                 "(5) Main + calendar-year FE",
                                 "(6) Main + country x year FE",
                                 "(7) Main + biome x year FE",
                                 "(8) Main + indicator 2013-2015",
                                 "(9) Main + indicator x post-designation"),
          custom.coef.map    = setNames(
            list("Post-designation", sprintf("Years %d-2015", INDICATOR_FIRST),
                 sprintf("Post-designation x %d-2015", INDICATOR_FIRST)),
            c(DID_REGRESSOR, "late", "post_late")),
          custom.gof.rows    = list(
            "Estimand" = rep("Pair-local gap", 9L),
            "Settlement extent in 2000 > 0" = rep("Yes", 9L),
            "Good pre-treatment fit" = c("No", rep("Yes", 8L)),
            "PA size > 10 cells" = c("No", "No", "Yes", "Yes", rep("No", 5L)),
            "Fitted donors >= 20" = c("No", "No", "No", "Yes", rep("No", 5L)),
            "Calendar-year FE" = c(rep("No", 4L), "Yes", "Yes", "Yes", "No", "No"),
            "Country x year FE" = c(rep("No", 5L), "Yes", "Yes", "No", "No"),
            "Biome x year FE" = c(rep("No", 6L), "Yes", "No", "No"),
            "Indicator for 2013-2015" = c(rep("No", 7L), "All PA-years",
                                          "x post-designation"),
            "Upstream sample" = rep(SAMPLE_LABEL, 9L),
            "Protected areas" = vapply(fit_objects, function(x) x$n_pair, integer(1)),
            "SCM mean" = vapply(fit_objects, function(x) x$scm_mean, numeric(1)),
            # THE EFFECTIVE SAMPLE SIZE FOR INFERENCE. The se is governed by the
            # number of clusters, not by Num. obs. -- these rows are a few
            # thousand pairs seen twice over thirty years.
            "Countries (clusters)" = vapply(fit_objects, function(x) x$n_clus,
                                            integer(1))),
          digits             = 3,
          # Economics convention: *** p<0.01, ** p<0.05, * p<0.10.
          # Explicit because texreg defaults to 0.001/0.01/0.05.
          stars              = c(0.01, 0.05, 0.10),
          caption            = "",
          caption.above      = TRUE,
          custom.note        = "",
          doctype            = TRUE,
          include.rsquared   = FALSE,
          include.adjrs      = FALSE,
          include.proj.stats = FALSE)

  cat(sprintf("  -> %s (%s)\n", paths$twfe_html, elapsed_min(t3)))
  cat(sprintf("\n=== Done in %s ===\n", elapsed_min(t_start)))
}
