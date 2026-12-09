##############################################################
### paurban.analysis.papanel.scm.built.R #####################
### PA-LEVEL SYNTHETIC CONTROL: built-up area, one fit per PA #
##############################################################
#
# Purpose: FITS the PA-level synthetic controls on GHSL BUILT-UP AREA and writes
#          the gap database. The plain sibling of
#          paurban.analysis.papanel.scm.lights.R, which does the same on
#          nighttime lights; nothing is aggregated, summarised or drawn here --
#          that is paurban.analysis.papanel.scm.built.fig.R, which reads this
#          script's output and never the panel.
#
#          ESTIMATOR: ridge-augmented synthetic control (Ben-Michael, Feller &
#          Rothstein 2021, JASA), one fit per protected area against its own
#          ~100 area-matched pseudo-PAs. Identical to the lights sibling's.
#
#          OUTCOME: built-up surface, m2, summed over the PA.
#
#          THE AXIS IS EPOCHS, NOT YEARS, and that is the whole difference from
#          the lights sibling. Built-up is observed at 7 GHSL epochs against
#          lights' 27 annual years, so a protected area carries 2 to 5
#          pre-treatment periods where the lights branch had a median of 17,
#          with the count fixed by cohort: designations in 2001-2005 get 2,
#          2006-2010 get 3, 2011-2015 get 4 and 2016-2020 get 5. Three
#          constants move with that (MIN_T0, LAM_HOLD, and the CV rule inside
#          fit_unit) and the solver is scaled; everything else is the sibling's.
#
# Input:   data/store/paurban.data.papanel.parquet   (via load_papanel_sample())
#
# Output:  results/paurban.analysis.papanel.scm.built.gaps.fst  THE GAP DATABASE
#          results/paurban.analysis.papanel.scm.built.diag.csv  per-PA diagnostics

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

  # NOT a normalisation reference and NOT an event-time window -- the gap
  # database is written over the FULL realised k range and pinned to no period.
  # REF is passed to load_papanel_sample(), whose assertion is that every
  # eligible PA actually reaches this k inside the frame.
  REF   <- -1L

  # THE SAMPLE. Same cuts as the lights sibling, so the two outcomes are read on
  # comparable populations -- they are NOT the same population, because the
  # frames differ (built-up runs to 2025, lights stop in 2018), and the sample
  # label on every row says so.
  MIN_PA_CELLS <- 10L
  MIN_DONORS   <- 20L

  # NO ACCESSIBILITY CUT on this branch, as on the lights sibling.
  ACCESS_Q  <- NA_integer_
  ACCESS_NQ <- 3L

  # The frame. NULL takes load_papanel_sample()'s defaults, the widest window
  # built-up supports: the seven epochs 1995-2025.
  YEAR_MIN <- NULL
  YEAR_END <- NULL

  # THE WEIGHT PENALTY IS NOT TUNING -- IT IS WHAT MAKES THE ESTIMAND EXIST, and
  # on this outcome it carries MORE of the identification than it does on
  # lights, not less. Each PA has ~100 donors against 2 to 5 pre-treatment
  # epochs, so rank(Y0_pre) <= 5 and the set of weights minimising pre-treatment
  # error is a face of the simplex of dimension >= 95. Unpenalised SCM has no
  # unique answer here; the ridge restores strict convexity and makes the
  # problem a positive-definite QP that solve.QP answers exactly.
  #
  # HELD AT THE LIGHTS SIBLING'S VALUE so the two outcomes are not separated by
  # a tuning choice as well as by an outcome. It is a multiple of
  # mean(diag(Y0'Y0)), so it means the same thing on an outcome in m2 as on one
  # in DN. Sensitivity is not assumed away: LAMBDA_W_LO / LAMBDA_W_HI below
  # refit every PA at the ends of the grid and the gaps ride on the diagnostics.
  LAMBDA_W  <- 0.003

  # The ends of the weight-ridge grid, refitted per PA for the sensitivity
  # columns. Not a tuning grid -- nothing selects on them.
  LAMBDA_W_LO <- 0.001
  LAMBDA_W_HI <- 0.03

  # Ridge grid for the OUTCOME-MODEL augmentation, cross-validated per PA where
  # the pre-period is long enough to hold anything out.
  LAMBDA_A  <- c(0.001, 0.01, 0.05, 0.1, 0.5, 1, 5)

  # ONE held-out epoch, against the lights sibling's two. Two would leave a
  # 3-epoch PA training on a single period and a 2-epoch PA on none, so the
  # cross-validation would be unavailable for the majority of the sample rather
  # than for its short tail. At 1 the rule (>= 2 training epochs, in fit_unit)
  # runs for every PA with 3 or more pre-treatment epochs -- roughly 70% -- and
  # the 2-epoch cohorts take the grid median, flagged by cv_ok.
  LAM_HOLD  <- 1L
  LAM_FLOOR <- 1e-8    # a wholly undeveloped donor pool makes the centred
                       # design EXACTLY singular, not merely ill-conditioned

  # Frank-Wolfe duality gap above which a solve is not trusted. It upper-bounds
  # objective suboptimality for this simplex-constrained convex QP.
  QP_GAP_TOL <- 1e-4

  # Minimum pre-treatment epochs for a PA to be fitted. 2 is the STRUCTURAL
  # FLOOR of this axis, not a chosen cut: the earliest cohort in the sample
  # (2001) has its first epoch at or after designation in 2005 and so carries
  # 1995 and 2000, and no eligible PA carries fewer. Setting it here rather than
  # at the lights sibling's 6 is what the short pre-period costs -- with 2
  # periods and 100 donors the pre-fit is very nearly an interpolation, so
  # rmspe_pre is close to zero BY CONSTRUCTION and is not evidence that the
  # counterfactual is right. Read hull, eff_donors and the lambda_w sensitivity
  # columns instead.
  MIN_T0 <- 2L

  # PER-PA INFERENCE: IN-SPACE PLACEBOS (Abadie, Diamond & Hainmueller 2010).
  # Each of the PA's own pseudo-PAs is refitted AS IF designated, against the
  # remaining donors, through the identical procedure including the lambda_a
  # cross-validation. 0 disables.
  PLACEBO_N   <- 100L
  PLACEBO_MIN <- 20L

  CORES <- 10L

  paths$pscmb_gaps <- file.path(paths$results_dir,
                                "paurban.analysis.papanel.scm.built.gaps.fst")
  paths$pscmb_diag <- file.path(paths$results_dir,
                                "paurban.analysis.papanel.scm.built.diag.csv")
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
  # V = I on the pre-treatment path: every pre-treatment epoch weighted equally.
  # Solved exactly -- the ridge makes the quadratic form positive definite, so
  # this is a small dense PD quadratic programme and solve.QP's active-set
  # method returns the optimum in a finite number of pivots. DO NOT REPLACE IT
  # WITH A FIRST-ORDER METHOD; see the lights sibling for what that cost.
  #
  # THE QP IS SCALED BY md AND THE LIGHTS SIBLING'S IS NOT. This is exact rather
  # than a tolerance workaround: the objective is homogeneous of degree 2 in the
  # outcome and the constraint set carries no outcome at all, so dividing Dmat
  # and dvec by any positive constant leaves argmin w unchanged. It is required
  # here because of the outcome's UNITS -- built-up is m2 of built surface and
  # an unscaled Dmat has entries far past 1e10, on which solve.QP's
  # absolute-tolerance active-set check reports "constraints are inconsistent,
  # no solution" for a problem whose condition number is ~3e4. Measured on this
  # sample in the per-cell era: 15% of PAs failed unscaled and
  # every one of them solved scaled, to a relative KKT residual of 1e-7. The
  # outcome is now a unit TOTAL, larger again by the cell count, so the margin
  # is wider still.
  #
  # EVERY SIBLING NOW CARRIES THIS. Lights ran unscaled for as long as its
  # outcome was mean DN on [0, 63]; it is now summed DN and acquired the same
  # normalisation. Do not cite this block as a reason one of them can omit it.
  scm_weights <- function(Y1, Y0, lam) {
    J  <- ncol(Y0)
    G0 <- crossprod(Y0)
    md <- mean(diag(G0))
    # Every donor undeveloped in every pre-treatment epoch: the objective is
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
    # Frank-Wolfe duality gap over the simplex.
    g   <- as.numeric(G %*% w - b)
    list(w = w, qp_gap = sum(g * w) - min(g), degenerate = FALSE)
  }

  # Ridge augmentation. Regress the donors' outcome on their CENTRED
  # pre-treatment paths, then move the SCM counterfactual by the fitted response
  # to the residual pre-treatment imbalance. lam is a multiple of the mean
  # diagonal of the centred cross-product, so it means the same thing at every
  # PA regardless of how developed it is.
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
  #
  # y    : outcome for the treated unit, all epochs
  # Dall : donors x all epochs
  # pre / post : row indices into both
  # lam_w: the weight ridge, an argument rather than a constant so the
  #        sensitivity refits go down this same path
  fit_unit <- function(y, Dall, pre, post, lam_w = LAMBDA_W) {
    Y1_pre <- y[pre]
    Y0_pre <- Dall[pre, , drop = FALSE]

    # LAMBDA_A BY CROSS-VALIDATION INSIDE THE PRE-PERIOD, where it fits. Hold
    # out the last LAM_HOLD epochs and score on them; THE POST-PERIOD NEVER
    # ENTERS. The training requirement is 2 epochs rather than the lights
    # sibling's 3 for the same reason LAM_HOLD is 1: at 3 the rule would be
    # unavailable to every cohort designated before 2016.
    inner_h <- tail(pre, LAM_HOLD)
    inner_t <- setdiff(pre, inner_h)
    can_cv  <- length(inner_t) >= 2L

    if (can_cv) {
      Y1i  <- y[inner_t]; Y0i <- Dall[inner_t, , drop = FALSE]
      wi   <- scm_weights(Y1i, Y0i, lam_w)$w
      cv_a <- vapply(LAMBDA_A, function(L) {
        s <- ascm_counterfactual(Y0i, Dall, wi, Y1i, L)
        sqrt(mean((y[inner_h] - s[inner_h])^2))
      }, numeric(1))
      lam_a <- LAMBDA_A[which.min(cv_a)]
    } else {
      lam_a <- stats::median(LAMBDA_A)
    }

    fit    <- scm_weights(Y1_pre, Y0_pre, lam_w)
    w      <- fit$w
    cf_scm <- as.numeric(Dall %*% w)
    cf_asc <- ascm_counterfactual(Y0_pre, Dall, w, Y1_pre, lam_a)

    gap_scm <- y - cf_scm
    gap_asc <- y - cf_asc
    rp <- sqrt(mean(gap_asc[pre]^2))

    list(w = w, qp_gap = fit$qp_gap, degenerate = fit$degenerate,
         lam_a = lam_a, can_cv = can_cv,
         gap_scm = gap_scm, gap_asc = gap_asc,
         rmspe_pre_scm  = sqrt(mean(gap_scm[pre]^2)),
         rmspe_pre_ascm = rp,
         rmspe_post_scm = sqrt(mean(gap_scm[post]^2)),
         rmspe_post_ascm = sqrt(mean(gap_asc[post]^2)),
         gap_post_scm  = mean(gap_scm[post]),
         gap_post_ascm = mean(gap_asc[post]),
         # Abadie's statistic. The ratio is what makes placebos comparable
         # across units of wildly different development. IT IS WEAKER ON THIS
         # AXIS than on the lights one: with 2 to 5 pre-treatment epochs the
         # denominator is close to an interpolation residual for the PA and for
         # every placebo alike, so the statistic is noisier even though the rank
         # test built on it stays valid. p_neg is the column to read.
         ratio = if (rp > 1e-10) sqrt(mean(gap_asc[post]^2)) / rp else NA_real_)
  }

  # Fit both estimators for a single PA and return its gap paths plus the
  # diagnostics that say whether they can be read.
  #
  # `di` is that PA's rows: one PA unit (arm 1) and its donors (arm 0), every
  # observed epoch, already ordered by (unit_id, year).
  fit_one_pa <- function(di) {
    des  <- di$pa_year_designated[1L]
    yrs  <- sort(unique(di$year))
    us   <- unique(di$unit_id)
    ny   <- length(yrs); nu <- length(us)
    # EXACT alignment, not a row count. `di` is sorted by (unit_id, year), so
    # every unit must contribute the same epoch vector for the matrix fill below
    # to line units up with columns. A row-count check would pass on
    # compensating gaps -- and gaps do occur, because load_papanel_sample()
    # drops unit-years observing no built-up at all.
    if (nu < 2L || !identical(di$year, rep(yrs, times = nu))) return(NULL)

    M   <- matrix(di$y, nrow = ny, ncol = nu)          # epochs x units
    arm <- di$arm[match(us, di$unit_id)]
    tr  <- which(arm == 1L)
    if (length(tr) != 1L) return(NULL)

    # k is pair-level and identical on every unit of the PA, so it can be read
    # off the treated column. On the epoch axis k >= 0 is the first epoch at or
    # after designation, which is the same convention the calendar axis uses.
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

    ### THE WEIGHT-RIDGE SENSITIVITY ###
    #
    # Two extra fits per PA at the ends of the grid. NOTHING SELECTS ON THEM --
    # they are reported, not chosen between. They exist because with 2 to 5
    # pre-treatment epochs against 100 donors the penalty picks the point on a
    # >= 95-dimensional optimal face, so "how much of this gap is the
    # regulariser" is the first question the short pre-period raises and the
    # pre-fit RMSPE cannot answer it.
    g_lo <- fit_unit(M[, tr], Dall, pre, post, LAMBDA_W_LO)$gap_post_ascm
    g_hi <- fit_unit(M[, tr], Dall, pre, post, LAMBDA_W_HI)$gap_post_ascm

    ### IN-SPACE PLACEBOS ###
    #
    # Every donor treated as if designated at this PA's date, against the
    # REMAINING donors -- the real PA is excluded from each placebo's pool
    # because it is treated and cannot serve as a control.
    n_plc <- 0L; p_ratio <- NA_real_; p_neg <- NA_real_; plc_med <- NA_real_
    if (PLACEBO_N > 0L && ncol(Dall) >= 3L && is.finite(f$ratio)) {
      jj <- seq_len(ncol(Dall))
      if (length(jj) > PLACEBO_N) jj <- jj[seq_len(PLACEBO_N)]
      pr <- vapply(jj, function(j) {
        pf <- fit_unit(Dall[, j], Dall[, -j, drop = FALSE], pre, post)
        c(pf$ratio, pf$gap_post_ascm)
      }, numeric(2))
      keep    <- is.finite(pr[1, ])
      n_plc   <- sum(keep)
      if (n_plc >= PLACEBO_MIN) {
        # p = (1 + #{placebo at least as extreme}) / (1 + n). The +1 is the
        # treated unit's own rank: a p-value of exactly 0 is not attainable.
        p_ratio <- (1 + sum(pr[1, keep] >= f$ratio)) / (1 + n_plc)
        # ONE-SIDED, IN THE DIRECTION THE HYPOTHESIS NAMES: a protected area is
        # effective if it carries LESS built-up than its counterfactual, so what
        # counts is how few placebos fall below it.
        p_neg   <- (1 + sum(pr[2, keep] <= f$gap_post_ascm)) / (1 + n_plc)
        plc_med <- stats::median(pr[1, keep])
      }
    }

    # THE TWO INPUTS TO papanel_pre_fit_screen(), computed here because
    # rmspe_pre_ascm is a property of the fit and cannot be recovered downstream.
    # sd_pre = 0 means a flat pre-path: no weighting beats any other and
    # rmspe_pre is ~0 by construction rather than by merit, so nrmse is NA there
    # rather than Inf -- undefined, not merely large.
    #
    # THE SCREEN IS WEAKEST ON THIS AXIS AND THE MEASURED NUMBERS SAY SO. The
    # pre-period is 2-5 EPOCHS, so sd_pre carries 1-4 degrees of freedom and the
    # ratio's denominator is noisy: the nrmse > 1 rate falls monotonically from
    # 31.6% at n_pre = 2 to 18.5% at n_pre = 5. Part of what this flags here is
    # a low-variance pre-path rather than a bad fit. Reported, never corrected --
    # a short pre-period is a real limit on what any pre-fit screen can say.
    sd_pre <- stats::sd(Y1_pre)
    nrmse  <- if (is.finite(sd_pre) && sd_pre > 0) f$rmspe_pre_ascm / sd_pre
              else NA_real_

    pre_lvl <- mean(Y1_pre)
    dn_pre  <- colMeans(Y0_pre)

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
        # The built-up analogue of the lights branch's `dark`, deliberately NOT
        # called that: a PA with no built-up in any pre-treatment epoch has a
        # trivially perfect pre-fit and unidentified weights, so its "synthetic
        # control" is an undeveloped-donor mean.
        zero_pre      = as.integer(pre_lvl == 0),
        donor_level   = mean(dn_pre),
        lambda_a_cv   = lam_a,
        cv_ok         = as.integer(can_cv),
        qp_gap        = f$qp_gap,
        donors_zero   = as.integer(f$degenerate),
        rmspe_pre_scm  = f$rmspe_pre_scm,
        rmspe_pre_ascm = f$rmspe_pre_ascm,
        rmspe_post_scm = f$rmspe_post_scm,
        gap_post_scm   = f$gap_post_scm,
        gap_post_ascm  = f$gap_post_ascm,
        # THE WEIGHT-RIDGE SENSITIVITY, reported per PA and selected on nowhere.
        gap_post_ascm_lw_lo = g_lo,
        gap_post_ascm_lw_hi = g_hi,
        # PER-PA INFERENCE.
        ratio             = f$ratio,
        n_placebo         = n_plc,
        placebo_ratio_med = plc_med,
        p_ratio           = p_ratio,
        p_neg             = p_neg,
        eff_donors     = 1 / sum(w^2),
        w_max          = max(w),
        # Where the PA sits in its donors' pre-period level distribution.
        # -1 below the minimum, +1 above the maximum, 0 inside the hull.
        hull      = as.integer(pre_lvl > max(dn_pre)) -
                    as.integer(pre_lvl < min(dn_pre)),
        n_donor_below = sum(dn_pre <= pre_lvl),
        stringsAsFactors = FALSE
      )
    )
  }
}

#################################
### the sample ##################
#################################
{
  cat("=== PA-level synthetic control: built-up area ===\n")
  t1 <- proc.time()

  # load_papanel_sample() is THE definition of a papanel sample. Nothing here
  # re-implements any filter it owns.
  d <- load_papanel_sample(
    "built",
    year_min     = YEAR_MIN,
    year_end     = YEAR_END,
    min_pa_cells = MIN_PA_CELLS,
    min_donors   = MIN_DONORS,
    access_q     = ACCESS_Q,
    access_nq    = ACCESS_NQ,
    ref          = REF
  )
  RS <- attr(d, "restrictions")   # `[` drops attributes, so read it here

  d <- d[order(d$pa_uid, d$unit_id, d$year), ]
  pa_ids <- unique(d$pa_uid)
  cat(sprintf("  sample: %s\n", RS$label))
  cat(sprintf("  %s PAs, %s units, %s rows, %s countries (%s)\n",
              fmt_n(RS$n_pa), fmt_n(RS$n_units), fmt_n(RS$n_rows),
              fmt_n(length(unique(d$gid_0[d$arm == 1L]))), elapsed_min(t1)))
  cat(sprintf("  k runs %d..%d %s -- SEVEN EPOCHS, not 27 years\n",
              RS$k_min, RS$k_max, RS$axis_unit))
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

  # mclapply returns try-error objects rather than throwing, so a worker that
  # died would otherwise vanish into the NULL filter below with the PAs that
  # were legitimately unfittable.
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

  cat(sprintf("  %s PAs fitted, %s not fittable (< %d pre-treatment epochs, no ",
              fmt_n(nrow(dg)), fmt_n(n_unfit), MIN_T0))
  cat("post period, or a ragged unit x epoch block)\n")
  cat(sprintf("  %s (%.1f%%) carry no built-up in any pre-treatment epoch\n",
              fmt_n(sum(dg$zero_pre == 1L)), 100 * mean(dg$zero_pre == 1L)))
  cat(sprintf("  fitted in %s on %d cores\n", elapsed_min(t2), CORES))

  # THE PRE-PERIOD LENGTH IS THE HEADLINE CONSTRAINT ON THIS OUTCOME, so it is
  # reported before anything derived from it. It is fixed by cohort, not by the
  # PA, so it is also a composition statement about event time.
  cat("\n  pre-treatment epochs per PA (fixed by designation cohort):\n")
  tt <- table(dg$n_pre)
  for (i in seq_along(tt)) {
    cat(sprintf("    %s epochs: %s PAs (%.1f%%), cohorts %d-%d\n",
                names(tt)[i], fmt_n(tt[[i]]), 100 * tt[[i]] / nrow(dg),
                min(dg$cohort[dg$n_pre == as.integer(names(tt)[i])]),
                max(dg$cohort[dg$n_pre == as.integer(names(tt)[i])])))
  }

  ### the optimality gate ###
  #
  # A halt, not a warning, and on EVERY fit rather than a subsample. See
  # scm_weights() for why nothing downstream would catch a bad solve, and for
  # why the QP is scaled on this outcome and not on lights.
  kv   <- dg$qp_gap[dg$donors_zero == 0L]
  nbad <- sum(!is.finite(kv) | kv > QP_GAP_TOL)
  if (nbad > 0L) {
    stop(sprintf(paste0("solve.QP returned a non-optimal point on %s of %s ",
                        "fits (worst Frank-Wolfe duality gap %.3g against ",
                        "%.3g). Check LAMBDA_W and the donor block."),
                 fmt_n(nbad), fmt_n(length(kv)), max(kv[is.finite(kv)]),
                 QP_GAP_TOL))
  }
  cat(sprintf("\n  [ok] every fit solved exactly (worst duality gap %.2g)\n",
              max(kv)))

  n_dd <- sum(dg$donors_zero == 1L)
  if (n_dd > 0L) {
    cat(sprintf(paste0("  %s PAs have EVERY donor undeveloped in every ",
                       "pre-treatment epoch: no weighting beats any other and ",
                       "they take uniform weights\n"), fmt_n(n_dd)))
  }

  n_nocv <- sum(dg$cv_ok == 0L)
  if (n_nocv > 0L) {
    cat(sprintf(paste0("  %s PAs (%.1f%%) have too short a pre-period to ",
                       "cross-validate lambda_a and take the grid median\n"),
                fmt_n(n_nocv), 100 * n_nocv / nrow(dg)))
  }

  worse <- sum(dg$rmspe_pre_ascm > dg$rmspe_pre_scm + 1e-9)
  cat(sprintf("  augmentation improves the pre-fit on %s of %s PAs (%.1f%%)\n",
              fmt_n(nrow(dg) - worse), fmt_n(nrow(dg)),
              100 * (nrow(dg) - worse) / nrow(dg)))

  ### what the short pre-period costs ###
  #
  # THE PRE-FIT IS NOT EVIDENCE HERE and this is where that is measured. With 2
  # to 5 pre-treatment epochs against 100 donors the augmented counterfactual is
  # very nearly an interpolation of the pre-period, so a small rmspe_pre is
  # mechanical. Reported as a RATIO to the PA's own level, because 5 m2 on a PA
  # averaging 20 m2 and on one averaging 20,000 m2 are different objects.
  lit <- dg[dg$pre_level > 0, ]
  cat(sprintf(paste0("\n  pre-fit RMSPE as a share of the PA's own ",
                     "pre-treatment level, on the %s PAs with any built-up: ",
                     "median %.3f (ascm), %.3f (scm)\n"),
              fmt_n(nrow(lit)),
              stats::median(lit$rmspe_pre_ascm / lit$pre_level),
              stats::median(lit$rmspe_pre_scm / lit$pre_level)))
  cat(paste0("    A near-perfect pre-fit is what an underdetermined problem ",
             "produces, not what a credible one does.\n"))

  ### the donor development gap ###
  #
  # Donors are matched on stratum and area only, so they are not exchangeable
  # with the PAs they serve. On built-up the gap is much starker than on lights
  # and it is what the augmentation is correcting.
  cat(sprintf(paste0("\n  donor pre-treatment level exceeds the PA's on %.1f%% ",
                     "of PAs (median PA %s m2 against %s m2)\n"),
              100 * mean(dg$donor_level > dg$pre_level),
              fmt_n(round(stats::median(dg$pre_level))),
              fmt_n(round(stats::median(dg$donor_level)))))
  cat(sprintf(paste0("  %.1f%% of PAs sit BELOW every one of their donors' ",
                     "pre-treatment levels (hull = -1), where the weights ",
                     "cannot match the level and the augmentation does all the ",
                     "work\n"), 100 * mean(dg$hull == -1L)))

  ### the weight-ridge sensitivity ###
  #
  # The first question a 2-to-5-epoch pre-period raises. Nothing selects on
  # these; they say how much of the reported gap is the penalty.
  cat(sprintf(paste0("\n  weight ridge %g (reported) against %g and %g: ",
                     "median post gap %.1f / %.1f / %.1f m2\n"),
              LAMBDA_W, LAMBDA_W_LO, LAMBDA_W_HI,
              stats::median(dg$gap_post_ascm_lw_lo),
              stats::median(dg$gap_post_ascm),
              stats::median(dg$gap_post_ascm_lw_hi)))
  cat(sprintf("    mean %.1f / %.1f / %.1f, per-PA correlation with the ",
              mean(dg$gap_post_ascm_lw_lo), mean(dg$gap_post_ascm),
              mean(dg$gap_post_ascm_lw_hi)))
  cat(sprintf("reported fit %.3f / %.3f\n",
              cor(dg$gap_post_ascm, dg$gap_post_ascm_lw_lo),
              cor(dg$gap_post_ascm, dg$gap_post_ascm_lw_hi)))

  ### per-PA inference ###
  #
  # ALWAYS AGAINST THE NULL EXPECTATION. At alpha over N tests, alpha*N come
  # back significant when nothing is happening at all.
  if (PLACEBO_N > 0L) {
    ok_p <- !is.na(dg$p_neg)
    cat(sprintf("\n  in-space placebos: %s of %s PAs carry a p-value ",
                fmt_n(sum(ok_p)), fmt_n(nrow(dg))))
    cat(sprintf("(>= %d placebos; median %s per PA)\n", PLACEBO_MIN,
                fmt_n(stats::median(dg$n_placebo[ok_p]))))
    for (a in c(0.10, 0.05)) {
      n_eff <- sum(dg$p_neg[ok_p] <= a)
      n_brt <- sum(dg$p_ratio[ok_p] <= a)
      cat(sprintf(paste0("    p_neg <= %.2f : %s PAs less built up than their ",
                         "own donors (%.1f%%), against %s expected by chance\n"),
                  a, fmt_n(n_eff), 100 * n_eff / sum(ok_p),
                  fmt_n(round(a * sum(ok_p)))))
      cat(sprintf(paste0("    p_ratio <= %.2f: %s PAs moved more than their ",
                         "own donors in EITHER direction (%.1f%%), against %s ",
                         "expected\n"),
                  a, fmt_n(n_brt), 100 * n_brt / sum(ok_p),
                  fmt_n(round(a * sum(ok_p)))))
    }
    # UNIFORM UNDER THE GLOBAL NULL. If no protected area does anything, the
    # p-values are uniform and this is 0.5.
    cat(sprintf("    mean p_neg = %.3f (0.500 under the global null of no ",
                mean(dg$p_neg[ok_p])))
    cat("effect anywhere)\n")
  }
}

#################################
### write the gap database ######
#################################
{
  cat("\n=== Writing the gap database ===\n")
  t3 <- proc.time()

  # THE PA-LEVEL KEYS RIDE ON EVERY ROW. There is no separate registry to join.
  # gid_0 comes off the PA row and never a donor's -- donors are matched on
  # stratum and area only and need not carry a single country at all.
  #
  key  <- dg[, c("pa_uid", "run_id", "gid_0", "cohort", "n_cells", "zero_pre", "n_pre")]
  gaps <- merge(gaps, key, by = "pa_uid", sort = FALSE)

  # So does the provenance. The downstream script reports a sample it never
  # selected, so it has to be able to name it without being told.
  gaps$sample <- RS$label
  gaps$spec   <- sprintf(paste0("ridge-augmented SCM (Ben-Michael/Feller/",
                                "Rothstein 2021) on GHSL built-up area, epoch ",
                                "axis, lambda_w=%g fixed, lambda_a ",
                                "cross-validated per PA where the pre-period ",
                                "allows, exact scaled QP (solve.QP)"),
                         LAMBDA_W)

  gaps <- gaps[order(gaps$pa_uid, gaps$year),
               c("pa_uid", "run_id", "gid_0", "cohort", "n_cells", "zero_pre", "n_pre",
                 "year", "k", "gap_ascm", "gap_scm", "sample", "spec")]

  # THE FULL REALISED k RANGE, unwindowed.
  atomic_write_fst(gaps, paths$pscmb_gaps)
  cat(sprintf("  Wrote %s (%s rows, %s PAs, k %d..%d epochs) (%s)\n",
              paths$pscmb_gaps, fmt_n(nrow(gaps)),
              fmt_n(length(unique(gaps$pa_uid))), min(gaps$k), max(gaps$k),
              elapsed_min(t3)))

  diag_header <- paste0(
    "# paurban.analysis.papanel.scm.built.R | PER-PA CREDIBILITY DIAGNOSTICS -- ",
    "READ BEFORE ANY COEFFICIENT. One row per fitted protected area. The ",
    "ESTIMATES are not here: this script only fits, and the curves are drawn ",
    "from results/paurban.analysis.papanel.scm.built.gaps.fst by ",
    "paurban.analysis.papanel.scm.complementary.fig.R. | ",
    "OUTCOME: GHSL built-up surface in m2, summed over the PA. THE AXIS IS ",
    "EPOCHS, NOT YEARS -- built-up is observed at 7 GHSL epochs, so k counts ",
    "5-year steps and n_pre runs 2 to 5, fixed by designation cohort (2001-2005 ",
    "get 2, 2006-2010 get 3, 2011-2015 get 4, 2016-2020 get 5). Nothing here is ",
    "comparable row-for-row with the lights sibling, which has a median 17 ",
    "annual pre-treatment periods and a different frame. | ",
    "THE SHORT PRE-PERIOD IS THE HEADLINE CAVEAT AND rmspe_pre DOES NOT MEASURE ",
    "IT. With 2 to 5 pre-treatment epochs against ~100 donors the pre-optimal ",
    "weights form a face of the simplex of dimension >= 95, so the augmented ",
    "counterfactual very nearly INTERPOLATES the pre-period and a small ",
    "rmspe_pre_ascm is mechanical rather than evidence. Read hull, eff_donors, ",
    "cv_ok and the lambda_w sensitivity columns instead. | ",
    "gap_post_ascm_lw_lo and gap_post_ascm_lw_hi are the same PA's mean post ",
    "gap refitted at weight ridges of 0.001 and 0.03 against the reported ",
    "0.003. NOTHING SELECTS ON THEM -- they are the answer to 'how much of this ",
    "gap is the regulariser', which is the question the short pre-period ",
    "raises and which the pre-fit cannot answer. A PA whose three values ",
    "disagree in sign is not identified by these data. | ",
    "pre_level is the PA's mean built-up over its pre-treatment epochs and ",
    "donor_level its donors'; DONORS ARE MARKEDLY MORE DEVELOPED, which is ",
    "expected from matching them on stratum and area only and is what the ",
    "augmentation is correcting. hull is -1 if the PA's pre-treatment level is ",
    "below every donor's and +1 if above: outside the hull the weights cannot ",
    "match the level and the augmentation is doing all the work. zero_pre=1 ",
    "means the PA carries NO built-up in any pre-treatment epoch: rmspe_pre is ",
    "then trivially 0, eff_donors is large because the weights spread over ",
    "every undeveloped donor, and NO PART OF THAT IS EVIDENCE THE ",
    "COUNTERFACTUAL IS RIGHT. donors_zero=1 marks PAs whose donors are ALL ",
    "undeveloped throughout the pre-period, where the weights are uniform by ",
    "construction rather than by fit. eff_donors is 1/sum(w^2). ",
    "lambda_a_cv is the ridge on the outcome-model AUGMENTATION, chosen per PA ",
    "by holding out the LAST pre-treatment epoch; cv_ok=0 marks the PAs with ",
    "only 2 pre-treatment epochs, which cannot hold one out and take the grid ",
    "median. The ridge on the WEIGHTS is fixed and is not a column. qp_gap is ",
    "the Frank-Wolfe duality gap of the exact scaled QP solve. Built-up in m2 ",
    "puts Dmat entries at ",
    "~1e10 where solve.QP's absolute-tolerance check fails a well-conditioned ",
    "problem; the scaling is exact and leaves the weights unchanged. The run ",
    "halts rather than writing a fit that fails the gate. gap_post_scm and ",
    "gap_post_ascm are mean post-designation gaps over the PA's WHOLE ",
    "post-period, so they will not reproduce any windowed curve. | ",
    "PER-PA INFERENCE, IN-SPACE PLACEBOS (Abadie, Diamond & Hainmueller 2010): ",
    "each of the PA's own pseudo-PAs is refitted as if designated at the same ",
    "date against the remaining donors, through the identical procedure, and ",
    "the PA is ranked against them. p_neg is ONE-SIDED IN THE DIRECTION THE ",
    "HYPOTHESIS NAMES -- the share of placebos at least as LITTLE built up ",
    "relative to their counterfactual -- and is the column to read for 'is this ",
    "PA effective'. p_ratio is the two-sided magnitude test and counts a PA ",
    "that gained built-up as extreme. ratio is Abadie's post/pre RMSPE and IS ",
    "WEAKER ON THIS AXIS than on the lights one, because the denominator is ",
    "close to an interpolation residual for the PA and every placebo alike. | ",
    "THREE CAUTIONS. (1) COUNT AGAINST THE NULL: at alpha over N protected ",
    "areas, alpha*N come back significant when nothing is happening, so a raw ",
    "count of p<0.05 is not a finding -- compare it with 0.05*N, and read ",
    "mean(p_neg), which is 0.5 under the global null. (2) The smallest ",
    "attainable p-value is 1/(n_placebo+1), so these cannot resolve below ~0.01 ",
    "and no multiplicity correction over the full sample will leave anything ",
    "standing. (3) DONORS ARE NOT EXCHANGEABLE WITH PROTECTED AREAS, so this is ",
    "an approximate randomisation test, not an exact permutation test.")
  atomic_write_csv(dg, paths$pscmb_diag, header = diag_header)
  cat(sprintf("  Wrote %s (%s rows)\n", paths$pscmb_diag, fmt_n(nrow(dg))))
}

cat(sprintf("\n=== PA-level SCM fits on built-up complete (%s) ===\n",
            elapsed_min(t_start)))
cat("Gaps: ", paths$pscmb_gaps, "\n", sep = "")
cat("Diag: ", paths$pscmb_diag, "\n", sep = "")
cat("\nNext: Rscript code/paurban.analysis.papanel.scm.built.fig.R\n")
