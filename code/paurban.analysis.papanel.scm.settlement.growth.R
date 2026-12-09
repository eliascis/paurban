##############################################################
### paurban.analysis.papanel.scm.settlement.growth.R #########
### PA-LEVEL SYNTHETIC CONTROL: settlement flow, one/PA ######
##############################################################
#
# Purpose: FITS the PA-level synthetic controls on the WSF SETTLEMENT FLOW --
#          new settled area per year -- and writes the gap database. The plain
#          sibling of paurban.analysis.papanel.scm.settlement.R, which does the
#          same on the stock the flow is differenced from; nothing is
#          aggregated, summarised or drawn here -- that is
#          paurban.analysis.papanel.scm.settlement.growth.fig.R.
#
#          ESTIMATOR: ridge-augmented synthetic control (Ben-Michael, Feller &
#          Rothstein 2021, JASA), one fit per protected area against its own
#          ~100 area-matched pseudo-PAs. Identical to all three siblings'.
#
#          OUTCOME: settlement GROWTH, m2 of newly settled area per year,
#          summed over the PA. A FLOW, non-negative because the stock is a
#          ratchet.
#
#          THE FLOW IS DERIVED HERE, NOT READ. It is deliberately not a column
#          on the PA-level panel -- load_papanel_sample("settlement_growth")
#          errors by name -- because it is one line off the stock and a reader
#          would otherwise compute it on every call. This script loads
#          "settlement" and differences s_settlement within unit_id, which is
#          exact rather than approximate for the reason asserted below, and
#          says so in the spec label it writes onto every row.
#
#          STOCK OR FLOW IS A REAL CHOICE, NOT A ROBUSTNESS RUNG. The stock is
#          the better LEVEL outcome and the flow the better object for anything
#          that reads a trend: the stock is monotone, so its pre-period carries
#          a mechanically persistent trend that a synthetic control has to
#          match rather than test. Run both and report both.
#
# Input:   data/store/paurban.data.papanel.parquet   (via load_papanel_sample())
#
# Output:  results/paurban.analysis.papanel.scm.settlement.growth.gaps.fst
#          (annual gaps plus embedded per-PA fit diagnostics)
#          results/paurban.analysis.papanel.scm.settlement.growth.placebos.fst
#          (one row per PA x finite donor-placebo post-designation gap)
#          results/paurban.analysis.papanel.scm.settlement.growth.weights.fst
#          (one row per fitted PA x donor, including zero-weight donors)

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(quadprog)
  library(parallel)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  SEED  <- 20260728L
  RUN_ID <- sprintf("%s-%d", format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC"),
                    Sys.getpid())

  # Recompute every observed and placebo fit, validate the observed results
  # against the currently published gap database, and publish ONLY the auxiliary
  # placebo and donor-weight ledgers under that database's existing run_id. This
  # is the safe recovery path for adding a ledger to an already verified fit
  # vintage. A normal run writes every artifact under a new run_id.
  PLACEBO_ONLY <- identical(Sys.getenv("PSCMG_PLACEBO_ONLY", "0"), "1")

  # NOT a normalisation reference and NOT an event-time window -- the gap
  # database is written over the FULL realised k range and pinned to no period.
  REF   <- -1L

  # Comprehensive estimator population. The good-pre-fit reporting restriction
  # is applied downstream; technical estimator gates (full support, a usable
  # donor, pre/post coverage and valid solves) remain.
  MIN_PA_CELLS <- NA_integer_
  MIN_DONORS   <- NA_integer_

  ACCESS_Q  <- NA_integer_
  ACCESS_NQ <- 3L

  # The frame. NULL takes load_papanel_sample()'s defaults on the STOCK, which
  # are 1985-2015. The FLOW is one year shorter at the opening: 1985 is the
  # left-censored stock of everything settled before the record begins, not a
  # year of growth, so differencing yields 1986-2015 and the first row is
  # dropped rather than invented.
  YEAR_MIN <- NULL

  # 2012 IS THE DOCUMENTED SENSITIVITY AND THIS IS THE OUTCOME IT BITES. Mean
  # annual flow is roughly flat through 2012 and rises in 2013-2015, more in the
  # treated arm than in the control -- inferred to be the WSF2015 anchor forcing
  # pixels that cannot be confidently dated earlier into the terminal years.
  # DLR's caveat list does not mention it, so it is inference, not
  # documentation. The STOCK hides this; the flow is where it shows.
  #
  # Setting this to 2012L DOES NOT MERELY DROP THREE YEARS OF ROWS. It drops the
  # 2013-2015 cohorts entirely, through load_papanel_sample()'s rule that a PA
  # is eligible only if it reaches k >= 0 inside the frame -- so the sensitivity
  # run answers a question about a different population as well as a different
  # window, and the two must be quoted together. The fig sibling's
  # terminal-anchor diagnostic is the cheaper first look and needs no refit.
  YEAR_END <- NULL

  # THE WEIGHT PENALTY IS NOT TUNING -- IT IS WHAT MAKES THE ESTIMAND EXIST.
  # ~100 donors against a median of 21 pre-treatment flow years leaves an
  # optimal FACE of the simplex, not an optimal point; the ridge restores strict
  # convexity and makes the problem a positive-definite QP solve.QP answers
  # exactly. Held at the siblings' value so the outcomes are not separated by a
  # tuning choice as well as by an outcome.
  LAMBDA_W  <- 0.003

  LAMBDA_A  <- c(0.001, 0.01, 0.05, 0.1, 0.5, 1, 5)
  LAM_HOLD  <- 2L
  LAM_FLOOR <- 1e-8

  # FRANK-WOLFE DUALITY GAP above which a solve is not trusted. solve.QP is an
  # exact active-set method, so this is a tripwire on a pathological input, not
  # a convergence tolerance.
  #
  # THIS IS NOT THE RELATIVE KKT RESIDUAL THE LIGHTS AND BUILT-UP SIBLINGS USE,
  # AND THE DIFFERENCE IS A BUG FIX, NOT A PREFERENCE. It was THIS OUTCOME that
  # exposed it. That measure divides the gradient spread on the support by
  # mean(abs(g)); at the optimum of a simplex-constrained QP the gradient on the
  # support IS the multiplier on sum(w) = 1, so the denominator is |mu|, and
  # when the unconstrained minimiser happens to sit nearly on the simplex
  # mu -> 0 and the ratio explodes however exact the solve. Measured here: one
  # PA of 8,266 (pa_uid 2541) reported 0.538 against a 1e-3 tolerance while its
  # true suboptimality was 1.8e-11 -- no vertex, no random simplex point and no
  # local perturbation improved its objective, and its condition number was a
  # benign 3e4. The old gate halted a correct run on a correct fit.
  #
  # The Frank-Wolfe gap, g'w - min(g), has no vanishing denominator: for a
  # convex QP over the simplex it EXACTLY upper-bounds f(w) - f(w*). Because the
  # QP is md-scaled the objective is O(1), so an absolute tolerance is already a
  # relative one.
  #
  # CALIBRATED, NOT GUESSED. Worst gap over an exact solve of every PA is 6.0e-8
  # here and 6.8e-7 on the stock; a first-order method stopped early -- the
  # failure this gate exists for -- leaves a gap of order the objective itself,
  # ~1e-2. 1e-4 sits ~150x above the former and ~100x below the latter.
  QP_GAP_TOL <- 1e-4

  # Minimum pre-treatment years for a PA to be fitted. One year of pre-period is
  # spent on the differencing, so the shortest realised pre-period is 15 rather
  # than the stock sibling's 16; this is still a guard rather than a filter.
  MIN_T0 <- 6L

  # THE CREDIBILITY SCREEN IS NOT HERE -- IT IS IN THE .fig SIBLING, and this
  # script only supplies the two columns it needs.
  #
  # sd_pre and nrmse_ascm cannot be computed downstream: rmspe_pre_ascm is a
  # property of the fit, so the screen's INPUTS have to be produced here even
  # though the screen's THRESHOLD is a reporting choice. The split follows the
  # same line as K_WIN and the weightings -- what the estimator computed lives
  # in the gap database, what a reader decides to do with it lives in the fig --
  # so moving the bar costs seconds instead of a refit.
  #
  # THE GAP DATABASE IS THEREFORE WRITTEN OVER EVERY FITTED PA, unscreened, in
  # the same spirit as it is written unwindowed. See the .fig sibling's
  # REQUIRE_PRE_VAR / MAX_NRMSE for what the screen is and why both criteria use
  # pre-treatment information only.

  # PER-PA INFERENCE: IN-SPACE PLACEBOS (Abadie, Diamond & Hainmueller 2010).
  # The whole procedure is mirrored, lambda_a cross-validation included.
  PLACEBO_N   <- 100L
  PLACEBO_MIN <- 20L

  CORES <- 10L

  paths$pscmg_gaps <- file.path(
    paths$results_dir,
    "paurban.analysis.papanel.scm.settlement.growth.gaps.fst")
  paths$pscmg_placebos <- file.path(
    paths$results_dir,
    "paurban.analysis.papanel.scm.settlement.growth.placebos.fst")
  paths$pscmg_weights <- file.path(
    paths$results_dir,
    "paurban.analysis.papanel.scm.settlement.growth.weights.fst")
}

#################################
### solver ######################
#################################
{
  # RIDGE-PENALISED SCM weights:
  #
  #   argmin  ||Y1 - Y0 w||^2 + lam * mean(diag(Y0'Y0)) * ||w||^2
  #   subject to  sum(w) = 1,  w >= 0
  #
  # V = I on the pre-treatment path. Solved exactly; DO NOT REPLACE IT WITH A
  # FIRST-ORDER METHOD.
  #
  # THE QP IS SCALED BY md, as on the stock sibling and on built-up but not on
  # lights. Exact rather than a tolerance workaround: the objective is
  # homogeneous of degree 2 in the outcome and the constraint set carries no
  # outcome, so dividing Dmat and dvec by a positive constant leaves argmin w
  # unchanged. The flow is smaller than the stock but still in m2, and
  # the scaling costs nothing where it is not needed.
  scm_weights <- function(Y1, Y0, lam) {
    J  <- ncol(Y0)
    G0 <- crossprod(Y0)
    md <- mean(diag(G0))
    # Every donor static in every pre-treatment year: the objective is
    # identically zero and NO weighting is better than any other. Uniform
    # weights are the honest answer and the flag says so.
    if (!is.finite(md) || md <= 0) {
      return(list(w = rep(1 / J, J), qp_gap = 0, degenerate = TRUE))
    }
    G <- (G0 + lam * md * diag(J)) / md
    b <- as.numeric(crossprod(Y0, Y1)) / md
    s <- solve.QP(Dmat = G, dvec = b,
                  Amat = cbind(rep(1, J), diag(J)),
                  bvec = c(1, rep(0, J)), meq = 1L)
    w <- pmax(s$solution, 0)
    w <- w / sum(w)
    # FRANK-WOLFE DUALITY GAP: the largest first-order improvement any feasible
    # point offers, which over the simplex is attained at a vertex. Zero exactly
    # at the optimum, and it upper-bounds f(w) - f(w*), so it certifies the
    # SOLUTION rather than describing the gradient. See QP_GAP_TOL.
    g   <- as.numeric(G %*% w - b)
    list(w = w, qp_gap = sum(g * w) - min(g), degenerate = FALSE)
  }

  # Ridge augmentation. Regress the donors' outcome on their CENTRED
  # pre-treatment paths, then move the SCM counterfactual by the fitted response
  # to the residual pre-treatment imbalance.
  ascm_counterfactual <- function(Y0_pre, Dall, w, Y1_pre, lam_mult) {
    X   <- t(Y0_pre)                       # J x T_pre
    Xc  <- sweep(X, 2, colMeans(X))
    p   <- ncol(Xc)
    lam <- max(lam_mult * sum(diag(crossprod(Xc))) / p, LAM_FLOOR)
    A   <- solve(crossprod(Xc) + lam * diag(p), t(Xc))          # T_pre x J
    imb <- Y1_pre - as.numeric(Y0_pre %*% w)                    # T_pre
    as.numeric(Dall %*% w) + as.numeric(crossprod(A %*% t(Dall), imb))
  }
}

#################################
### one unit ####################
#################################
{
  # THE WHOLE ESTIMATOR FOR ONE TREATED UNIT against one donor matrix, including
  # the lambda_a cross-validation. Factored out so that a PLACEBO GOES THROUGH
  # EXACTLY THIS PATH -- a placebo fitted by a cheaper rule is not a draw from
  # the null the real fit came from.
  fit_unit <- function(y, Dall, pre, post) {
    Y1_pre <- y[pre]
    Y0_pre <- Dall[pre, , drop = FALSE]

    # LAMBDA_A BY CROSS-VALIDATION INSIDE THE PRE-PERIOD. THE POST-PERIOD NEVER
    # ENTERS -- it is the estimand.
    inner_h <- tail(pre, LAM_HOLD)
    inner_t <- setdiff(pre, inner_h)
    can_cv  <- length(inner_t) >= 3L

    if (can_cv) {
      Y1i  <- y[inner_t]; Y0i <- Dall[inner_t, , drop = FALSE]
      wi   <- scm_weights(Y1i, Y0i, LAMBDA_W)$w
      cv_a <- vapply(LAMBDA_A, function(L) {
        s <- ascm_counterfactual(Y0i, Dall, wi, Y1i, L)
        sqrt(mean((y[inner_h] - s[inner_h])^2))
      }, numeric(1))
      lam_a <- LAMBDA_A[which.min(cv_a)]
    } else {
      lam_a <- stats::median(LAMBDA_A)
    }

    fit    <- scm_weights(Y1_pre, Y0_pre, LAMBDA_W)
    w      <- fit$w
    cf_scm <- as.numeric(Dall %*% w)
    cf_asc <- ascm_counterfactual(Y0_pre, Dall, w, Y1_pre, lam_a)

    gap_scm <- y - cf_scm
    gap_asc <- y - cf_asc
    rp <- sqrt(mean(gap_asc[pre]^2))

    list(w = w, qp_gap = fit$qp_gap, degenerate = fit$degenerate,
         lam_a = lam_a, can_cv = can_cv,
         gap_scm = gap_scm, gap_asc = gap_asc, cf_asc = cf_asc,
         rmspe_pre_scm  = sqrt(mean(gap_scm[pre]^2)),
         rmspe_pre_ascm = rp,
         rmspe_post_scm = sqrt(mean(gap_scm[post]^2)),
         rmspe_post_ascm = sqrt(mean(gap_asc[post]^2)),
         gap_post_scm  = mean(gap_scm[post]),
         gap_post_ascm = mean(gap_asc[post]),
         ratio = if (rp > 1e-10) sqrt(mean(gap_asc[post]^2)) / rp else NA_real_)
  }

  # Fit both estimators for a single PA and return its gap paths plus the
  # diagnostics that say whether they can be read.
  fit_one_pa <- function(di) {
    des  <- di$pa_year_designated[1L]
    yrs  <- sort(unique(di$year))
    us   <- unique(di$unit_id)
    ny   <- length(yrs); nu <- length(us)
    if (nu < 2L || !identical(di$year, rep(yrs, times = nu))) return(NULL)

    M   <- matrix(di$y, nrow = ny, ncol = nu)          # years x units
    arm <- di$arm[match(us, di$unit_id)]
    tr  <- which(arm == 1L)
    if (length(tr) != 1L) return(NULL)

    kk   <- di$k[di$unit_id == us[tr]][order(di$year[di$unit_id == us[tr]])]
    pre  <- which(kk < 0L)
    post <- which(kk >= 0L)
    if (length(pre) < MIN_T0 || length(post) < 1L) return(NULL)

    Dall   <- M[, -tr, drop = FALSE]
    if (anyNA(Dall) || anyNA(M[, tr])) return(NULL)
    Y1_pre <- M[pre, tr]
    Y0_pre <- Dall[pre, , drop = FALSE]

    f   <- fit_unit(M[, tr], Dall, pre, post)
    w   <- f$w
    lam_a   <- f$lam_a
    can_cv  <- f$can_cv
    gap_scm <- f$gap_scm
    gap_asc <- f$gap_asc
    donor_us <- us[-tr]
    donor_idx <- as.integer(donor_us - di$pa_uid[1L] * 101L)
    if (anyNA(donor_idx) || any(donor_idx <= 0L) || anyDuplicated(donor_idx) ||
        any(donor_us != di$pa_uid[1L] * 101L + donor_idx)) {
      stop("The fitted donor unit IDs do not invert to unique donor_idx values.")
    }

    ### IN-SPACE PLACEBOS ###
    n_plc <- 0L; p_ratio <- NA_real_; p_pos <- NA_real_; plc_med <- NA_real_
    plc <- data.frame(
      pa_uid = integer(), gid_0 = character(), placebo_rank = integer(),
      placebo_unit_id = character(), gap_post_ascm = numeric(),
      ratio = numeric(), ratio_valid = integer(), stringsAsFactors = FALSE)
    if (PLACEBO_N > 0L && ncol(Dall) >= 3L && is.finite(f$ratio)) {
      jj <- seq_len(ncol(Dall))
      if (length(jj) > PLACEBO_N) jj <- jj[seq_len(PLACEBO_N)]
      pr <- vapply(jj, function(j) {
        pf <- fit_unit(Dall[, j], Dall[, -j, drop = FALSE], pre, post)
        c(pf$ratio, pf$gap_post_ascm)
      }, numeric(2))
      keep_gap <- is.finite(pr[2, ])
      if (any(keep_gap)) {
        plc <- data.frame(
          pa_uid = di$pa_uid[1L],
          gid_0 = as.character(
            di$gid_0[di$unit_id == us[tr]][1L]),
          placebo_rank = as.integer(seq_along(jj)[keep_gap]),
          placebo_unit_id = as.character(donor_us[jj[keep_gap]]),
          gap_post_ascm = as.numeric(pr[2, keep_gap]),
          ratio = as.numeric(pr[1, keep_gap]),
          ratio_valid = as.integer(is.finite(pr[1, keep_gap])),
          stringsAsFactors = FALSE
        )
      }
      keep    <- is.finite(pr[1, ])
      n_plc   <- sum(keep)
      if (n_plc >= PLACEBO_MIN) {
        p_ratio <- (1 + sum(pr[1, keep] >= f$ratio)) / (1 + n_plc)
        # ONE-SIDED, IN THE DIRECTION THE HYPOTHESIS NAMES: a protected area is
        # effective if it gains settlement more SLOWLY than its counterfactual.
        p_pos   <- (1 + sum(pr[2, keep] <= f$gap_post_ascm)) / (1 + n_plc)
        plc_med <- stats::median(pr[1, keep])
      }
    }

    pre_lvl <- mean(Y1_pre)
    dn_pre  <- colMeans(Y0_pre)

    # THE PRE-TREATMENT VARIATION THE FIT HAD TO TRACK, and the fit's error
    # against it. THE TWO INPUTS TO THE .fig SIBLING'S CREDIBILITY SCREEN, which
    # is where the threshold lives -- computed here because rmspe_pre_ascm is a
    # property of the fit and cannot be recovered downstream.
    #
    # sd_pre = 0 means a flat pre-path: no weighting is better than any other
    # and rmspe_pre is ~0 BY CONSTRUCTION rather than by merit. nrmse is NA
    # there rather than Inf, because the quantity is undefined and not merely
    # large -- and NA is what makes the screen's two cases distinguishable
    # downstream instead of collapsing into one.
    sd_pre <- stats::sd(Y1_pre)
    nrmse  <- if (is.finite(sd_pre) && sd_pre > 0) f$rmspe_pre_ascm / sd_pre
              else NA_real_

    # THE COUNTERFACTUAL IS NOT CONSTRAINED TO BE NON-NEGATIVE AND THE OUTCOME
    # IS. The flow of a ratchet cannot fall below zero, so a negative
    # counterfactual is not a possible settlement path. Not an error -- nothing
    # in the estimator promises otherwise -- but a credibility fact about that
    # PA's fit, recorded rather than asserted away.
    #
    # IT IS THE AUGMENTATION THAT DOES THIS, NEVER THE WEIGHTS. The weights are
    # on the simplex and every donor flow is non-negative, so the convex
    # combination is non-negative too. These columns measure how far the ridge
    # correction pushes the counterfactual outside the feasible set, and nothing
    # else.
    #
    # TWO COLUMNS, BECAUSE THE COUNT ALONE MISLEADS -- see the stock sibling.
    # cf_worst_neg is named for what is violated here (negativity, not a fall)
    # and is ABSOLUTE, in m2 of newly settled area per year: scaling by the PA's
    # own flow would divide by zero on exactly the static PAs where the
    # violation lives. Compare it against pre_level in the same row.
    #
    # THE THRESHOLD IS ABSOLUTE ON THE TOTAL, like the outcome itself and like
    # cf_worst_neg beside it. -1e-6 is only a float-noise filter: the noise floor
    # is of order eps * |y|, which the largest PA in this sample puts near 1e-9,
    # three orders below the cut, so nothing trips it on arithmetic alone. Do not
    # reintroduce a per-cell divisor here -- the pair-panel stage recomputes this
    # column off the reconstructed counterfactual and compares the two, so a
    # divisor on one side only makes the two disagree and halts that build.
    cf_neg      <- sum(f$cf_asc < -1e-6)
    cf_worst_ng <- if (cf_neg > 0L) -min(f$cf_asc) else 0

    list(
      gaps = data.frame(
        pa_uid = di$pa_uid[1L], k = kk,
        year   = yrs,
        gap_ascm = gap_asc, gap_scm = gap_scm,
        stringsAsFactors = FALSE
      ),
      diag = data.frame(
        pa_uid   = di$pa_uid[1L],
        run_id   = RUN_ID,
        gid_0    = di$gid_0[di$unit_id == us[tr]][1L],
        cohort   = des,
        n_cells  = di$n_obs[di$unit_id == us[tr]][1L],
        n_donors = nu - 1L,
        n_pre    = length(pre), n_post = length(post),
        pre_level     = pre_lvl,
        sd_pre        = sd_pre,
        nrmse_ascm    = nrmse,
        # The flow's analogue of the stock sibling's `unsettled`: a PA that
        # gained NO settlement in any pre-treatment year. Under a fourth name,
        # so a flow row cannot be read as a stock, lights or built-up row.
        no_growth     = as.integer(pre_lvl == 0),
        base_1985_per_cell =
          di$s_settlement_1985[di$unit_id == us[tr]][1L] /
          di$n_obs[di$unit_id == us[tr]][1L],
        lambda_a_cv   = lam_a,
        cv_ok         = as.integer(can_cv),
        qp_gap        = f$qp_gap,
        donors_static = as.integer(f$degenerate),
        rmspe_pre_scm  = f$rmspe_pre_scm,
        rmspe_pre_ascm = f$rmspe_pre_ascm,
        rmspe_post_scm = f$rmspe_post_scm,
        gap_post_scm   = f$gap_post_scm,
        gap_post_ascm  = f$gap_post_ascm,
        cf_negative    = cf_neg,
        cf_worst_neg   = cf_worst_ng,
        ratio             = f$ratio,
        n_placebo         = n_plc,
        placebo_ratio_med = plc_med,
        p_ratio           = p_ratio,
        p_pos             = p_pos,
        eff_donors     = 1 / sum(w^2),
        w_max          = max(w),
        hull      = as.integer(pre_lvl > max(dn_pre)) -
                    as.integer(pre_lvl < min(dn_pre)),
        n_donor_below = sum(dn_pre <= pre_lvl),
        stringsAsFactors = FALSE
      ),
      placebos = plc,
      weights = data.frame(
        pa_uid = di$pa_uid[1L],
        donor_unit_id = as.integer(donor_us),
        donor_idx = as.integer(donor_idx),
        weight = as.numeric(w),
        stringsAsFactors = FALSE
      )
    )
  }
}

#################################
### the sample ##################
#################################
{
  cat("=== PA-level synthetic control: settlement growth (flow) ===\n")
  t1 <- proc.time()

  # THE STOCK IS LOADED AND THE FLOW IS DERIVED. load_papanel_sample() owns the
  # restrictions, the frame and the cohort exclusion; nothing here re-implements
  # any filter it owns, and the differencing below adds no filter of its own
  # beyond dropping the panel's opening year, which is not a year of growth.
  baseline <- papanel_settlement_growth_baseline_sample()
  fit_pa_ids <- baseline$pa_uid[baseline$baseline_settled]
  d <- load_papanel_sample(
    "settlement",
    year_min     = YEAR_MIN,
    year_end     = YEAR_END,
    min_pa_cells = MIN_PA_CELLS,
    min_donors   = MIN_DONORS,
    access_q     = ACCESS_Q,
    access_nq    = ACCESS_NQ,
    pa_ids       = fit_pa_ids,
    pa_ids_label = PA_SETTLEMENT_BASELINE_LABEL,
    ref          = REF
  )
  RS <- attr(d, "restrictions")   # `[` drops attributes, so read it here

  d <- d[order(d$pa_uid, d$unit_id, d$year), ]

  ### the flow ###
  #
  # RECTANGULARITY FIRST. The differencing below is a matrix operation that
  # assumes every unit contributes the same year vector in the same order; on a
  # ragged frame it would silently difference one unit's last year against the
  # next unit's first. Settlement is observed on 100% of the union cells so this
  # holds by construction today, which is why it is asserted rather than
  # handled.
  yrs <- sort(unique(d$year))
  ny  <- length(yrs)
  if (nrow(d) %% ny != 0L ||
      !identical(d$year, rep(yrs, times = nrow(d) %/% ny))) {
    stop("The settlement sample is not rectangular in (unit, year); the flow ",
         "cannot be differenced as a matrix.")
  }
  nu <- nrow(d) %/% ny

  # n_obs MUST BE TIME-INVARIANT WITHIN A UNIT. The outcome is the unit TOTAL,
  # so differencing y is exact whatever n_obs does -- but n_cells rides onto the
  # gap database and the pair panel as a UNIT ATTRIBUTE, single-valued per unit,
  # and every consumer reads it that way. A unit whose cell count moved with the
  # year would silently be described by whichever year landed first. It does not
  # move: settlement observes every cell in every year. Do not relax this.
  if (!identical(d$n_obs, rep(d$n_obs[seq(1L, nrow(d), by = ny)], each = ny))) {
    stop("n_obs is time-varying within a unit, so n_cells is not a well-defined ",
         "unit attribute for the gap database and the pair panel.")
  }

  # THE FLOW. Column-major fill puts one unit per column, years ascending, so a
  # row-wise diff() is the within-unit year-on-year change and nothing crosses a
  # unit boundary.
  y_flow <- rbind(NA_real_, diff(matrix(d$y, nrow = ny, ncol = nu)))
  s_flow <- rbind(NA_real_, diff(matrix(d$s, nrow = ny, ncol = nu)))
  d$y <- as.vector(y_flow)
  d$s <- as.vector(s_flow)

  # The dropped rows are exactly the panel's opening year and nothing else.
  drop <- is.na(d$y)
  if (!all(d$year[drop] == yrs[1L]) || sum(drop) != nu) {
    stop("The flow is undefined somewhere other than the opening year.")
  }
  d <- d[!drop, ]

  # NON-NEGATIVE BY CONSTRUCTION. The stock is a one-way ratchet -- the source
  # encodes the year of FIRST detection -- so a negative flow means the layers
  # behind it are a single-year flow rather than a cumulative stock, or the
  # years are mislabelled. Every other check in this script would pass.
  if (any(d$s < -1e-6)) {
    stop(sprintf(paste0("%s unit-years carry a NEGATIVE settlement flow. The ",
                        "stock is monotone by construction, so the panel's ",
                        "s_settlement is not cumulative."),
                 fmt_n(sum(d$s < -1e-6))))
  }
  cat(sprintf("  flow derived: %d-%d, %s rows over %s units, all non-negative\n",
              min(d$year), max(d$year), fmt_n(nrow(d)), fmt_n(nu)))

  # The provenance the reader handed back describes the STOCK it read. Correct
  # it here rather than downstream: the frame really is one year shorter and the
  # outcome really is a different quantity, and the label rides onto every row
  # of the gap database as the only record of either.
  SAMPLE_LABEL <- sprintf("%s | FLOW derived by differencing s_settlement, %d-%d",
                          RS$label, min(d$year), max(d$year))

  pa_ids <- unique(d$pa_uid)
  cat(sprintf("  sample: %s\n", SAMPLE_LABEL))
  cat(sprintf("  %s PAs, %s units, %s rows, %s countries (%s)\n",
              fmt_n(RS$n_pa), fmt_n(RS$n_units), fmt_n(nrow(d)),
              fmt_n(length(unique(d$gid_0[d$arm == 1L]))), elapsed_min(t1)))
}

#################################
### fits ########################
#################################
{
  cat("\n=== Fitting one synthetic control per protected area ===\n")
  t2 <- proc.time()
  set.seed(SEED)

  by_pa <- split(seq_len(nrow(d)), d$pa_uid)
  by_pa <- by_pa[as.character(pa_ids)]

  fit_idx <- function(i) fit_one_pa(d[by_pa[[i]], , drop = FALSE])

  res_list <- if (CORES > 1L) {
    mclapply(seq_along(pa_ids), fit_idx, mc.cores = CORES, mc.preschedule = TRUE)
  } else {
    lapply(seq_along(pa_ids), fit_idx)
  }

  errs <- vapply(res_list, function(x) inherits(x, "try-error"), logical(1))
  if (any(errs)) {
    stop(sprintf("%s of %s fits errored in the workers. First: %s",
                 fmt_n(sum(errs)), fmt_n(length(errs)),
                 as.character(res_list[[which(errs)[1L]]])))
  }

  ok       <- !vapply(res_list, is.null, logical(1))
  n_unfit  <- sum(!ok)
  res_list <- res_list[ok]
  if (length(res_list) == 0L) stop("No protected area was fittable.")

  gaps <- do.call(rbind, lapply(res_list, `[[`, "gaps"))
  dg   <- do.call(rbind, lapply(res_list, `[[`, "diag"))
  placebos <- do.call(rbind, lapply(res_list, `[[`, "placebos"))
  weights  <- do.call(rbind, lapply(res_list, `[[`, "weights"))
  row.names(placebos) <- NULL
  row.names(weights)  <- NULL

  if (nrow(weights) == 0L ||
      anyNA(weights[c("pa_uid", "donor_unit_id", "donor_idx", "weight")]) ||
      any(!is.finite(weights$weight)) || any(weights$weight < 0) ||
      any(weights$weight > 1 + 1e-12) ||
      anyDuplicated(weights[c("pa_uid", "donor_unit_id")]) ||
      any(weights$donor_unit_id != weights$pa_uid * 101L + weights$donor_idx)) {
    stop("The donor-weight ledger is empty, invalid, or not unique on ",
         "(pa_uid, donor_unit_id).")
  }
  weight_sum <- rowsum(weights$weight, weights$pa_uid)
  weight_sq  <- rowsum(weights$weight^2, weights$pa_uid)
  weight_max <- tapply(weights$weight, weights$pa_uid, max)
  weight_n   <- table(weights$pa_uid)
  wkey <- as.character(dg$pa_uid)
  if (anyNA(match(wkey, rownames(weight_sum))) ||
      max(abs(weight_sum[wkey, 1L] - 1)) > 1e-10 ||
      !identical(as.integer(weight_n[wkey]), as.integer(dg$n_donors)) ||
      !isTRUE(all.equal(as.numeric(1 / weight_sq[wkey, 1L]), dg$eff_donors,
                        tolerance = 1e-12, check.attributes = FALSE)) ||
      !isTRUE(all.equal(as.numeric(weight_max[wkey]), dg$w_max,
                        tolerance = 1e-12, check.attributes = FALSE))) {
    stop("The donor-weight ledger does not reconstruct the fit diagnostics.")
  }

  if (nrow(placebos) == 0L ||
      anyNA(placebos[c("pa_uid", "gid_0", "placebo_rank",
                       "placebo_unit_id", "gap_post_ascm")]) ||
      any(!is.finite(placebos$gap_post_ascm)) ||
      anyDuplicated(placebos[c("pa_uid", "placebo_rank")])) {
    stop("The donor-placebo ledger is empty, non-finite, or not unique on ",
         "(pa_uid, placebo_rank).")
  }
  plc_pair <- match(placebos$pa_uid, dg$pa_uid)
  if (anyNA(plc_pair) ||
      any(as.character(placebos$gid_0) != as.character(dg$gid_0[plc_pair]))) {
    stop("The donor-placebo ledger does not align with the fitted PA and ",
         "country diagnostics.")
  }

  # The existing per-PA p-values use only placebos with a finite RMSPE ratio.
  # The country-level mean-gap test can also use a placebo whose pre-period
  # RMSPE is zero, provided its post gap is finite. Keep both sets explicit and
  # prove that the ratio-valid subset reconstructs the existing diagnostics.
  ratio_count <- rowsum(placebos$ratio_valid, placebos$pa_uid)
  ratio_n <- setNames(as.integer(ratio_count[, 1L]), rownames(ratio_count))
  got_ratio_n <- unname(ratio_n[as.character(dg$pa_uid)])
  got_ratio_n[is.na(got_ratio_n)] <- 0L
  if (!identical(as.integer(got_ratio_n), as.integer(dg$n_placebo))) {
    stop("The placebo ledger's ratio-valid counts do not reproduce n_placebo.")
  }

  plc_by_pa <- split(seq_len(nrow(placebos)), placebos$pa_uid)
  recompute_p <- function(i) {
    idx <- plc_by_pa[[as.character(dg$pa_uid[i])]]
    z <- placebos[idx[placebos$ratio_valid[idx] == 1L], , drop = FALSE]
    if (nrow(z) < PLACEBO_MIN) return(c(NA_real_, NA_real_))
    c(
      (1 + sum(z$ratio >= dg$ratio[i])) / (1 + nrow(z)),
      (1 + sum(z$gap_post_ascm <= dg$gap_post_ascm[i])) / (1 + nrow(z))
    )
  }
  p_check <- t(vapply(seq_len(nrow(dg)), recompute_p, numeric(2)))
  same_p <- isTRUE(all.equal(p_check[, 1L], dg$p_ratio, tolerance = 0,
                             check.attributes = FALSE)) &&
            isTRUE(all.equal(p_check[, 2L], dg$p_pos, tolerance = 0,
                             check.attributes = FALSE))
  if (!same_p) {
    stop("The placebo ledger does not exactly reconstruct p_ratio and p_pos.")
  }

  cat(sprintf("  %s PAs fitted, %s not fittable (< %d pre-treatment years, no ",
              fmt_n(nrow(dg)), fmt_n(n_unfit), MIN_T0))
  cat("post period, or a ragged unit x year block)\n")
  cat(sprintf("  pre-treatment years per PA: min %d, median %d, max %d\n",
              min(dg$n_pre), as.integer(stats::median(dg$n_pre)), max(dg$n_pre)))
  cat(sprintf("  %s (%.1f%%) gained no settlement in any pre-treatment year\n",
              fmt_n(sum(dg$no_growth == 1L)), 100 * mean(dg$no_growth == 1L)))
  cat(sprintf("  fitted in %s on %d cores\n", elapsed_min(t2), CORES))

  ### the optimality gate ###
  kv   <- dg$qp_gap[dg$donors_static == 0L]
  nbad <- sum(!is.finite(kv) | kv > QP_GAP_TOL)
  if (nbad > 0L) {
    stop(sprintf(paste0("solve.QP returned a non-optimal point on %s of %s ",
                        "fits (worst Frank-Wolfe duality gap %.3g against ",
                        "%.3g). The gap upper-bounds f(w) - f(w*), so this is ",
                        "real suboptimality and not a scaling artifact; the ",
                        "quadratic form is probably not positive definite. ",
                        "Check LAMBDA_W and the donor block."),
                 fmt_n(nbad), fmt_n(length(kv)), max(kv[is.finite(kv)]),
                 QP_GAP_TOL))
  }
  cat(sprintf("  [ok] every fit solved exactly (worst duality gap %.2g)\n",
              max(kv)))

  n_dd <- sum(dg$donors_static == 1L)
  if (n_dd > 0L) {
    cat(sprintf(paste0("  %s PAs have EVERY donor static in every ",
                       "pre-treatment year: no weighting beats any other and ",
                       "they take uniform weights\n"), fmt_n(n_dd)))
  }

  n_nocv <- sum(dg$cv_ok == 0L)
  if (n_nocv > 0L) {
    cat(sprintf(paste0("  %s PAs have too short a pre-period to cross-validate ",
                       "lambda_a and take the grid median\n"), fmt_n(n_nocv)))
  }

  worse <- sum(dg$rmspe_pre_ascm > dg$rmspe_pre_scm + 1e-9)
  cat(sprintf("  augmentation improves the pre-fit on %s of %s PAs (%.1f%%)\n",
              fmt_n(nrow(dg) - worse), fmt_n(nrow(dg)),
              100 * (nrow(dg) - worse) / nrow(dg)))

  ### the sign diagnostic ###
  #
  # UNIQUE TO THIS OUTCOME, and the flow's counterpart to the stock sibling's
  # falling-counterfactual count. Reported, never enforced.
  #
  # SPLIT BY no_growth, BECAUSE THE POOLED RATE IS NOT THE FINDING -- it
  # concentrates in the PAs whose pre-treatment flow is identically zero, whose
  # weights are unidentified anyway, and a pooled percentage reads as a property
  # of the estimator when it is a property of that group.
  n_ng <- sum(dg$cf_negative > 0L)
  cat(sprintf(paste0("  counterfactual goes negative somewhere on %s of %s PAs ",
                     "(%.1f%%) -- the flow cannot, and the estimator does not ",
                     "know it. BY GROUP:\n"),
              fmt_n(n_ng), fmt_n(nrow(dg)), 100 * n_ng / nrow(dg)))
  for (g in c(0L, 1L)) {
    s <- dg[dg$no_growth == g, ]
    if (nrow(s) == 0L) next
    v <- s[s$cf_negative > 0L, ]
    cat(sprintf("    no_growth=%d: %s of %s (%.1f%%)", g, fmt_n(nrow(v)),
                fmt_n(nrow(s)), 100 * nrow(v) / nrow(s)))
    if (nrow(v) > 0L) {
      cat(sprintf(", median %d years negative, worst value median %.2f / ",
                  as.integer(stats::median(v$cf_negative)),
                  stats::median(v$cf_worst_neg)))
      cat(sprintf("p90 %.2f / max %.2f m2 per year",
                  stats::quantile(v$cf_worst_neg, 0.9), max(v$cf_worst_neg)))
      cat(sprintf(" (median pre_level %.2f)", stats::median(v$pre_level)))
    }
    cat("\n")
  }

  ### the screen's inputs, DESCRIBED but neither applied nor anticipated ###
  #
  # THIS BLOCK DELIBERATELY DOES NOT NAME A THRESHOLD. A boundary comparison
  # belongs in exactly one place, papanel_pre_fit_screen(), whose machine-scale
  # equality tolerance also makes the result invariant to the artifact format.
  # Report the DISTRIBUTION here; let each reporting consumer draw the line.
  n_flat <- sum(!is.finite(dg$sd_pre) | dg$sd_pre <= 0)
  cat(sprintf("\n  PRE-TREATMENT CREDIBILITY (inputs to the .fig screen):\n"))
  cat(sprintf("    flat pre-treatment path (sd_pre = 0), nrmse undefined: %s (%.1f%%)\n",
              fmt_n(n_flat), 100 * n_flat / nrow(dg)))
  nq <- stats::quantile(dg$nrmse_ascm, c(0.5, 0.75, 0.9, 0.95, 0.99),
                        na.rm = TRUE)
  cat(sprintf("    nrmse_ascm over the %s PAs where it is defined:\n",
              fmt_n(sum(!is.na(dg$nrmse_ascm)))))
  cat(sprintf("      p50 %.3f | p75 %.3f | p90 %.3f | p95 %.3f | p99 %.3f\n",
              nq[1], nq[2], nq[3], nq[4], nq[5]))

  ### per-PA inference ###
  #
  # OVER EVERY FITTED PA, matching the unscreened gap database this script
  # writes. The .fig sibling re-reports these on whatever sample its screen
  # leaves. ALWAYS AGAINST THE NULL EXPECTATION: at alpha over N tests, alpha*N
  # come back significant when nothing is happening at all.
  if (PLACEBO_N > 0L) {
    ok_p <- !is.na(dg$p_pos)
    cat(sprintf("\n  in-space placebos: %s of %s PAs carry a p-value ",
                fmt_n(sum(ok_p)), fmt_n(nrow(dg))))
    cat(sprintf("(>= %d placebos; median %s per PA)\n", PLACEBO_MIN,
                fmt_n(stats::median(dg$n_placebo[ok_p]))))
    for (a in c(0.10, 0.05)) {
      n_eff <- sum(dg$p_pos[ok_p] <= a)
      n_brt <- sum(dg$p_ratio[ok_p] <= a)
      cat(sprintf(paste0("    p_pos <= %.2f : %s PAs growing more slowly than ",
                         "their own donors (%.1f%%), against %s expected by ",
                         "chance\n"),
                  a, fmt_n(n_eff), 100 * n_eff / sum(ok_p),
                  fmt_n(round(a * sum(ok_p)))))
      cat(sprintf(paste0("    p_ratio <= %.2f: %s PAs moved more than their ",
                         "own donors in EITHER direction (%.1f%%), against %s ",
                         "expected\n"),
                  a, fmt_n(n_brt), 100 * n_brt / sum(ok_p),
                  fmt_n(round(a * sum(ok_p)))))
    }
    cat(sprintf("    mean p_pos = %.3f (0.500 under the global null of no ",
                mean(dg$p_pos[ok_p])))
    cat("effect anywhere)\n")
  }
}

#################################
### write the gap database ######
#################################
{
  cat("\n=== Writing the gap database ===\n")
  t3 <- proc.time()

  # EVERY FITTED PA, UNSCREENED, exactly as the k range is unwindowed. The
  # credibility screen is the .fig sibling's, so restricting here would cap what
  # any downstream exhibit could ever show and would make the threshold cost a
  # refit. Annual paths and per-PA diagnostics therefore travel in one artifact;
  # consumers extract one row per pa_uid when they need the latter.
  #
  gaps <- merge(gaps, dg, by = "pa_uid", sort = FALSE)

  gaps$sample <- SAMPLE_LABEL
  gaps$spec   <- sprintf(paste0("ridge-augmented SCM (Ben-Michael/Feller/",
                                "Rothstein 2021) on the settlement FLOW, m2 ",
                                "summed over the PA, per year, DERIVED by ",
                                "differencing s_settlement within unit_id ",
                                "(not a panel column), lambda_w=%g fixed, ",
                                "lambda_a cross-validated per PA, exact QP ",
                                "(solve.QP, scaled)"), LAMBDA_W)

  gap_front <- c("pa_uid", "run_id", "gid_0", "cohort", "n_cells", "no_growth",
                 "n_pre", "year", "k", "gap_ascm", "gap_scm", "sample", "spec")
  gaps <- gaps[order(gaps$pa_uid, gaps$year),
               c(gap_front, setdiff(names(dg), gap_front)), drop = FALSE]

  dg_check <- validate_papanel_scm_gap_artifact(gaps)
  dg_ref   <- dg[match(dg_check$pa_uid, dg$pa_uid), names(dg_check), drop = FALSE]
  if (!isTRUE(all.equal(dg_check, dg_ref, tolerance = 0,
                        check.attributes = FALSE))) {
    stop("Embedded diagnostics do not reproduce the one-row fit diagnostics.")
  }

  output_run_id <- RUN_ID
  if (PLACEBO_ONLY) {
    if (!file.exists(paths$pscmg_gaps)) {
      stop("PSCMG_PLACEBO_ONLY=1 requires the existing verified gap artifact: ",
           paths$pscmg_gaps)
    }
    old <- read_fst(paths$pscmg_gaps)
    invisible(validate_papanel_scm_gap_artifact(old))
    old_run <- unique(trimws(as.character(old$run_id)))
    if (length(old_run) != 1L || !nzchar(old_run) || anyNA(old$run_id)) {
      stop("The existing gap artifact does not identify one nonblank run_id.")
    }
    same_keys <- identical(as.integer(old$pa_uid), as.integer(gaps$pa_uid)) &&
      identical(as.integer(old$year), as.integer(gaps$year))
    if (!identical(names(old), names(gaps)) || !same_keys) {
      stop("The placebo-only refit and published gap artifact differ in schema ",
           "or keys.")
    }
    cmp <- setdiff(names(gaps), "run_id")
    same_fit <- isTRUE(all.equal(old[cmp], gaps[cmp], tolerance = 1e-9,
                                 check.attributes = FALSE))
    if (!same_fit) {
      stop("The placebo-only refit does not reproduce the published observed ",
           "gaps and diagnostics within 1e-9. The auxiliary placebo and ",
           "donor-weight ledgers were not published.")
    }
    output_run_id <- old_run
    cat(sprintf(paste0("  PASS: placebo-only refit exactly reproduces %s ",
                       "published PA-years; leaving %s untouched\n"),
                fmt_n(nrow(old)), paths$pscmg_gaps))
    rm(old)
  } else {
    atomic_write_fst(gaps, paths$pscmg_gaps)
    cat(sprintf("  Wrote %s (%s rows, %s PAs, k %d..%d)\n",
                paths$pscmg_gaps, fmt_n(nrow(gaps)),
                fmt_n(length(unique(gaps$pa_uid))), min(gaps$k), max(gaps$k)))
  }

  weights$run_id <- output_run_id
  weight_front <- c("pa_uid", "run_id", "donor_unit_id", "donor_idx", "weight")
  weights <- weights[order(weights$pa_uid, weights$donor_idx),
                     weight_front, drop = FALSE]
  atomic_write_fst(weights, paths$pscmg_weights)
  cat(sprintf(paste0("  Wrote %s (%s donor weights for %s PAs, ",
                     "run_id %s)\n"),
              paths$pscmg_weights, fmt_n(nrow(weights)),
              fmt_n(length(unique(weights$pa_uid))), output_run_id))

  placebos$run_id <- output_run_id
  placebo_front <- c("pa_uid", "run_id", "gid_0", "placebo_rank",
                     "placebo_unit_id", "gap_post_ascm", "ratio",
                     "ratio_valid")
  placebos <- placebos[order(placebos$pa_uid, placebos$placebo_rank),
                       placebo_front, drop = FALSE]
  atomic_write_fst(placebos, paths$pscmg_placebos)
  cat(sprintf(paste0("  Wrote %s (%s donor placebos for %s PAs, ",
                     "run_id %s) (%s)\n"),
              paths$pscmg_placebos, fmt_n(nrow(placebos)),
              fmt_n(length(unique(placebos$pa_uid))), output_run_id,
              elapsed_min(t3)))

  # Kept here as the artifact's interpretation contract. This prose formerly
  # rode in a separate diagnostics CSV header; the diagnostics now ride in the
  # FST itself and the durable explanation belongs in source and project docs.
  diagnostic_contract <- paste0(
    "# paurban.analysis.papanel.scm.settlement.growth.R | PER-PA CREDIBILITY ",
    "DIAGNOSTICS -- READ BEFORE ANY COEFFICIENT. One row per fitted protected ",
    "area. The ESTIMATES are not here: this script only fits, and the curves ",
    "live in results/paurban.analysis.papanel.scm.settlement.growth.csv. | THE ",
    "OUTCOME IS THE WSF SETTLEMENT FLOW, m2 of newly settled area per year, ",
    "summed over the PA, DERIVED HERE by differencing s_settlement within ",
    "unit_id. It is not a panel column and load_papanel_sample rejects the name ",
    "'settlement_growth' deliberately. The derivation is EXACT because it ",
    "differences unit totals within unit_id. n_obs invariance is asserted ",
    "separately because n_cells is stored as a unit attribute. | NOTHING IS ",
    "SCREENED OUT HERE. The gap database carries EVERY FITTED PA and its ",
    "embedded per-PA diagnostics, unscreened, exactly as the k ",
    "range is unwindowed; the credibility screen and its threshold live in the ",
    ".fig sibling, so moving the bar costs seconds instead of a refit. | ",
    "sd_pre AND nrmse_ascm ARE THE SCREEN'S INPUTS and are computed here ",
    "because rmspe_pre_ascm is a property of the fit and cannot be recovered ",
    "downstream. sd_pre is the PA's own pre-treatment standard deviation; ",
    "sd_pre = 0 is a pre-treatment path that never moves, so every weight ",
    "vector fits it equally well and rmspe_pre is ~0 BY CONSTRUCTION rather ",
    "than by merit -- 42.9% of PAs on this outcome. nrmse_ascm = ",
    "rmspe_pre_ascm / sd_pre is the pre-fit error against that variation: below ",
    "1 the synthetic control beats predicting the PA's own pre-treatment mean, ",
    "at or above 1 it does not. It is NA where sd_pre = 0, because the quantity ",
    "is undefined there and not merely large, and that NA is what keeps the two ",
    "failure modes distinguishable downstream. BOTH ARE FUNCTIONS OF ",
    "PRE-TREATMENT DATA ALONE, which is what makes a screen on them screening ",
    "rather than fishing -- neither can select on the estimand, and a screen on ",
    "post-period fit or on the gap itself would. | THE SERIES RUNS 1986-2015, one year shorter than the ",
    "stock's, because 1985 is the left-censored stock of everything settled ",
    "before the record opens and is not a year of growth. | STOCK OR FLOW IS A ",
    "CHOICE, NOT A ROBUSTNESS RUNG. The stock is the better LEVEL outcome; the ",
    "flow is the better object for anything reading a trend, because the stock ",
    "is monotone and its pre-period therefore carries a mechanically ",
    "persistent trend the synthetic control has to match rather than test. | ",
    "THE TERMINAL YEARS ARE THE HEADLINE CAVEAT ON THIS OUTCOME AND NOT ON THE ",
    "STOCK. Mean annual flow is roughly flat through 2012 and rises in ",
    "2013-2015, more in the treated arm -- inferred to be the WSF2015 anchor ",
    "forcing pixels that cannot be confidently dated earlier into the terminal ",
    "years. DLR's caveat list does not mention it, so it is inference, not ",
    "documentation. The .fig sibling's terminal-anchor diagnostic measures it ",
    "SPLIT BY TREATMENT STATUS, which is the only version that can distinguish ",
    "the artifact from an effect. Refitting with YEAR_END = 2012 also drops the ",
    "2013-2015 cohorts, so it changes the population as well as the window. | ",
    "rmspe_pre_scm / rmspe_pre_ascm are how closely each counterfactual tracks ",
    "the PA before designation, in m2 per year; compare against ",
    "pre_level. base_1985_per_cell is the left-censored pre-record STOCK per cell, a ",
    "covariate and never an outcome. no_growth=1 means the PA gained NO ",
    "settlement in any pre-treatment year: rmspe_pre is then trivially ~0 and ",
    "NO PART OF THAT IS EVIDENCE THE COUNTERFACTUAL IS RIGHT. ",
    "donors_static=1 marks PAs whose donors ALL gained nothing pre-treatment, ",
    "where the weights are uniform by construction rather than by fit. ",
    "eff_donors is 1/sum(w^2). hull is -1 if the PA's pre-treatment level is ",
    "below every donor's and +1 if above. | cf_negative AND cf_worst_neg ARE ",
    "SPECIFIC TO THIS OUTCOME: how many years the augmented counterfactual is ",
    "NEGATIVE, and how far below zero it goes. The flow of a ratchet cannot be ",
    "negative, so a non-zero value means the synthetic unit is not a possible ",
    "settlement path. IT IS THE AUGMENTATION THAT DOES THIS AND NEVER THE ",
    "WEIGHTS -- the weights are on the simplex and every donor flow is ",
    "non-negative, so their convex combination is too. READ THE TWO TOGETHER ",
    "AND READ THEM BY GROUP: the count alone cannot separate a float-scale ",
    "wobble from a substantial excursion, and the violation concentrates in ",
    "no_growth=1, whose weights are unidentified anyway. cf_worst_neg is ",
    "ABSOLUTE, in m2 per year, deliberately not scaled by the PA's own ",
    "flow, because that denominator is ZERO for exactly the PAs where the ",
    "violation lives; compare it against pre_level in the same row. Reported, ",
    "never enforced -- clipping the counterfactual would destroy the signal ",
    "that the augmentation is doing implausible work where the weights carry no ",
    "information. | qp_gap ",
    "is the FRANK-WOLFE DUALITY GAP of the exact QP solve -- it upper-bounds ",
    "f(w) - f(w*) and the run halts rather than writing a fit that fails it. It ",
    "is the same certificate the lights and built-up siblings report, ",
    "and THIS OUTCOME is what exposed why: that measure divides by ",
    "mean(abs(g)), which at a simplex optimum is the multiplier on sum(w)=1 and ",
    "collapses toward zero whenever the unconstrained minimiser sits near the ",
    "simplex. It reported 0.538 on pa_uid 2541, whose true suboptimality was ",
    "1.8e-11, and halted a correct run. Compare qp_gap only with qp_gap. | The ",
    "QP is SCALED, as on the stock and ",
    "built-up siblings and not on lights. | PER-PA INFERENCE, IN-SPACE ",
    "PLACEBOS (Abadie, Diamond & Hainmueller 2010): each of the PA's own ",
    "pseudo-PAs is refitted as if designated at the same date against the ",
    "remaining donors, through the identical procedure. p_pos is ONE-SIDED IN ",
    "THE DIRECTION THE HYPOTHESIS NAMES -- the share of placebos growing at ",
    "least as slowly relative to their counterfactual -- and is the column to ",
    "read for 'is this PA effective'. p_ratio is the two-sided magnitude test ",
    "and counts a PA that ACCELERATED as extreme. | THREE CAUTIONS. (1) COUNT ",
    "AGAINST THE NULL: at alpha over N protected areas, alpha*N come back ",
    "significant when nothing is happening -- compare with 0.05*N and read ",
    "mean(p_pos), which is 0.5 under the global null. (2) The smallest ",
    "attainable p-value is 1/(n_placebo+1). (3) DONORS ARE NOT EXCHANGEABLE ",
    "WITH PROTECTED AREAS -- matched on stratum and area only, and markedly ",
    "more developed -- so this is an approximate randomisation test, not an ",
    "exact permutation test.")
  invisible(diagnostic_contract)
}

cat(sprintf("\n=== PA-level SCM fits on settlement growth complete (%s) ===\n",
            elapsed_min(t_start)))
cat("Gaps: ", paths$pscmg_gaps, "\n", sep = "")
cat("Placebos: ", paths$pscmg_placebos, "\n", sep = "")
cat("Weights: ", paths$pscmg_weights, "\n", sep = "")
cat("\nNext: Rscript code/paurban.data.pascm.pseudopanel.settlement.growth.R\n")
