##############################################################
### paurban.analysis.papanel.scm.lights.R ####################
### PA-LEVEL SYNTHETIC CONTROL: lights, one fit per PA #######
##############################################################
#
# Purpose: FITS the PA-level synthetic controls and writes the gap database.
#          Nothing is aggregated, summarised or drawn here -- that is
#          paurban.analysis.papanel.scm.lights.fig.R, which reads this
#          script's output and never the panel, so a window, weighting or
#          palette change costs seconds rather than a refit.
#
#          The geometry of the PA-LEVEL panel is built for this estimator:
#          each protected area arrives with its own ~100 area-matched
#          pseudo-PAs, so this fits ONE synthetic control PER PROTECTED AREA.
#
#          ESTIMATOR: ridge-augmented synthetic control (Ben-Michael, Feller &
#          Rothstein 2021, JASA) -- Abadie SCM weights plus a ridge outcome-model
#          correction for the pre-treatment imbalance the weights leave. Plain
#          SCM falls out of the same fit and is carried beside it.
#
#          OUTCOME: nighttime lights only.
#
# Input:   data/store/paurban.data.papanel.parquet   (via load_papanel_sample())
#
# Output:  results/paurban.analysis.papanel.scm.lights.gaps.fst   GAP DATABASE
#          results/paurban.analysis.papanel.scm.lights.diag.csv   PA diagnostics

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
  # database is written over the FULL realised k range and pinned to no period,
  # because windowing and normalising are aggregation choices and aggregation
  # happens downstream. REF is passed to load_papanel_sample(), whose assertion
  # is that every eligible PA actually reaches this k inside the frame, so that
  # raising year_min halts rather than silently changing the population.
  REF   <- -1L

  # THE SAMPLE. min_pa_cells has no default in load_papanel_sample() and no
  # defensible one: a rule of 10 cells costs roughly two thirds of the PA
  # registry while keeping 99% of the cell mass, because a protected area is
  # one observation rather than a weight.
  # 10 is the chosen cut -- the outcome is a PA total and the median PA in the
  # registry is 5 cells, so very small units are both noisy and substantively
  # unlike the protected-area total estimand.
  MIN_PA_CELLS <- 10L

  # A PA whose donor pool is thin carries no convex hull to search. Costs 0.5%
  # of the PAs surviving the size cut; 57 PAs in the registry have no donors.
  MIN_DONORS <- 20L

  # NO ACCESSIBILITY CUT on this branch. It was a precision device on the pixel
  # panel and the unit of observation has changed. Set to 1L (with ACCESS_NQ) to
  # turn it on.
  ACCESS_Q  <- NA_integer_
  ACCESS_NQ <- 3L

  # The frame. NULL takes load_papanel_sample()'s defaults, which are the widest
  # window lights support (1992-2018). Deliberately NOT the pixel siblings'
  # YEAR_MIN = 2000: more pre-periods is strictly better for a synthetic control,
  # and at 2000 the 2001 cohort would have a single pre-treatment year.
  YEAR_MIN <- NULL
  YEAR_END <- NULL

  # THE WEIGHT PENALTY IS NOT TUNING -- IT IS WHAT MAKES THE ESTIMAND EXIST.
  #
  # Each PA has ~100 donors and a median of 17 pre-treatment years, so
  # rank(Y0_pre) <= 17 and the set of weights minimising pre-treatment error is a
  # FACE OF THE SIMPLEX OF MEDIAN DIMENSION 83. Measured on this sample: every
  # single PA is degenerate, and two equally pre-optimal weight vectors were
  # found to give post-period counterfactuals differing by up to 144x the
  # outcome's own RMS. Unpenalised SCM does not have a unique answer here and the
  # post-period extrapolation is arbitrary -- this is not a numerical issue and
  # cannot be fixed by iterating longer.
  #
  # A ridge on w restores strict convexity and therefore uniqueness. It is also
  # what makes the problem a positive-definite QP that solve.QP answers exactly.
  #
  # The Abadie & L'Hour (2021) penalty was tested and is NOT used: it improves
  # the fit but its penalty term is LINEAR in w, so the objective stays merely
  # convex, the optimal face survives and the weights remain non-unique.
  #
  # AS A MULTIPLE of mean(diag(Y0'Y0)), so it means the same thing at a dark PA
  # and a bright one. FIXED, NOT CROSS-VALIDATED, because the answer does not
  # depend on it: on exact solves the hold-out median is 0.526 / 0.519 / 0.534 DN
  # at 0.001 / 0.003 / 0.01, and per-PA cross-validation over that grid returns
  # 0.525 -- no better than the middle value it would have picked anyway.
  #
  # AN EARLIER VERSION CROSS-VALIDATED IT AND THE GAIN WAS AN ARTIFACT. The
  # weights were then found by FISTA at a fixed iteration count, which on a
  # degenerate problem does not converge, so the cross-validation was selecting
  # on EARLY STOPPING -- itself a regulariser -- rather than on lambda. The exact
  # solver removed both the gain and the reason for it. Recorded because the
  # artifact is invisible: the tuned version looked better on every diagnostic.
  LAMBDA_W  <- 0.003

  # Ridge grid for the OUTCOME-MODEL augmentation. Separate parameter, separate
  # job: LAMBDA_W identifies the weights, LAMBDA_A corrects the imbalance they
  # leave. This one IS cross-validated per PA -- on exact weights it gives 0.436
  # against 0.497 unaugmented, and picking a single value instead would mean
  # reading it off the same hold-out that scores it.
  LAMBDA_A  <- c(0.001, 0.01, 0.05, 0.1, 0.5, 1, 5)
  LAM_HOLD  <- 2L      # training pre-periods held out to pick lambda_a
  LAM_FLOOR <- 1e-8    # a wholly dark donor pool makes the centred design
                       # EXACTLY singular, not merely ill-conditioned

  # Frank-Wolfe duality gap above which a solve is not trusted. For a convex QP
  # on the simplex this upper-bounds objective suboptimality and avoids the
  # vanishing denominator of the former relative-KKT diagnostic.
  QP_GAP_TOL <- 1e-4

  # Minimum pre-treatment years for a PA to be fitted at all. Below this the
  # lambda cross-validation has nothing to hold out.
  MIN_T0 <- 6L

  # PER-PA INFERENCE: IN-SPACE PLACEBOS (Abadie, Diamond & Hainmueller 2010).
  #
  # A gap path is a point estimate with no standard error. The country block
  # bootstrap downstream gives uncertainty for the AGGREGATE curve and says
  # nothing about any individual protected area, so without this there is no
  # basis for calling a named PA effective -- only for observing the sign of a
  # noisy number.
  #
  # Each of the PA's own pseudo-PAs is refitted AS IF designated, against the
  # remaining donors, and the real PA's test statistic is ranked against that
  # null. THE WHOLE PROCEDURE IS MIRRORED, lambda_a cross-validation included,
  # because a placebo fitted by a cheaper rule is not a draw from the null the
  # real fit came from.
  #
  # 0 disables. Cost is ~100 extra fits per PA and dominates the run: about
  # 10 minutes on CORES against 6 seconds without.
  PLACEBO_N <- 100L

  # Minimum placebos for a p-value to be reported at all. Below this the rank is
  # too coarse to mean anything -- with n placebos the smallest attainable
  # p-value is 1/(n+1), so 20 buys 0.048 and anything less cannot reach 0.05.
  PLACEBO_MIN <- 20L

  CORES <- 10L

  # The estimator comparison that chose ASCM over plain SCM, gsynth, the
  # intercept variant and a donor mean. OFF by default: it is a methods
  # appendix, not part of the estimate. Set to TRUE to reproduce the numbers in
  # the run log. gsynth is NOT included -- it was tested at 57% worse hold-out
  # RMSPE for 60x the cost and is not a dependency of this script.
  # PSCM_HOLDOUT=1 turns it on. It appends a section to the log and changes
  # no written output.
  DO_HOLDOUT <- strict_env_flag("PSCM_HOLDOUT")
  HOLDOUT_N  <- 400L
  HOLDOUT_H  <- 3L

  paths$pscm_gaps <- file.path(paths$results_dir,
                               "paurban.analysis.papanel.scm.lights.gaps.fst")
  paths$pscm_diag <- file.path(paths$results_dir,
                               "paurban.analysis.papanel.scm.lights.diag.csv")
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
  # V = I on the pre-treatment path: every pre-treatment year weighted equally,
  # which is matching on the full outcome path. NOT the nested V optimisation and
  # not covariates -- donors were drawn on stratum and area only, so a
  # covariate-weighted V would impose a second matching metric on top of the
  # pool's own. See LAMBDA_W above for why the ridge is not optional.
  #
  # SOLVED EXACTLY. The ridge makes the quadratic form positive definite, so this
  # is a small dense PD quadratic programme and solve.QP's active-set method
  # returns the optimum in a finite number of pivots -- 1.9 ms against 20,000
  # first-order iterations that still did not certify.
  #
  # DO NOT REPLACE THIS WITH A FIRST-ORDER METHOD. The earlier FISTA version ran
  # 80 minutes, failed to converge on a third of the PAs, and -- before the
  # certificate was added -- returned weights that summed to one, sat on the
  # simplex and produced a perfectly plausible gap path that was wrong.
  scm_weights <- function(Y1, Y0, lam) {
    J  <- ncol(Y0)
    G0 <- crossprod(Y0)
    md <- mean(diag(G0))
    # Every donor dark in every pre-treatment year: the objective is identically
    # zero and NO weighting is better than any other. Uniform weights are the
    # honest answer and the flag says so, rather than a solver picking a corner.
    if (!is.finite(md) || md <= 0) {
      return(list(w = rep(1 / J, J), qp_gap = 0, degenerate = TRUE))
    }
    # THE QP IS SCALED BY md, AS ON BUILT-UP AND SETTLEMENT. This is exact
    # rather than a tolerance workaround: the objective is homogeneous of degree
    # 2 in the outcome and the constraint set carries no outcome at all, so
    # dividing Dmat and dvec by any positive constant leaves argmin w unchanged.
    #
    # IT IS REQUIRED NOW AND WAS NOT BEFORE. This sibling ran unscaled for as
    # long as the outcome was MEAN DN, which is bounded on [0, 63] and never
    # approaches the magnitude where solve.QP's absolute-tolerance active-set
    # check gives out. The outcome is now the unit TOTAL -- DN summed over up to
    # 41,028 cells -- which puts an unscaled Dmat near 1e13, well inside the
    # regime that made the other siblings acquire this line. Do not remove it
    # while the outcome is a total.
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
  # PA regardless of how bright it is.
  #
  # Returns the counterfactual over ALL periods, so the pre-period entries are
  # the augmented pre-fit and can be compared with the unaugmented one.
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
  # the null the real fit came from, and the p-value would be measuring the
  # difference between two procedures rather than between a PA and its donors.
  #
  # y    : outcome for the treated unit, all periods
  # Dall : donors x all periods
  # pre / post : row indices into both
  fit_unit <- function(y, Dall, pre, post) {
    Y1_pre <- y[pre]
    Y0_pre <- Dall[pre, , drop = FALSE]

    # LAMBDA_A BY CROSS-VALIDATION INSIDE THE PRE-PERIOD. Fit on the pre-period
    # minus its last LAM_HOLD years and score on those. THE POST-PERIOD NEVER
    # ENTERS -- it is the estimand, and touching it here would tune the
    # counterfactual on the very thing being measured.
    #
    # LAMBDA_W is not cross-validated; see its definition for why.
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
         gap_scm = gap_scm, gap_asc = gap_asc,
         rmspe_pre_scm  = sqrt(mean(gap_scm[pre]^2)),
         rmspe_pre_ascm = rp,
         rmspe_post_scm = sqrt(mean(gap_scm[post]^2)),
         rmspe_post_ascm = sqrt(mean(gap_asc[post]^2)),
         gap_post_scm  = mean(gap_scm[post]),
         gap_post_ascm = mean(gap_asc[post]),
         # Abadie's statistic. The ratio is what makes placebos comparable
         # across units of wildly different brightness: a large post-period
         # movement means little if the pre-period was fitted badly too.
         ratio = if (rp > 1e-10) sqrt(mean(gap_asc[post]^2)) / rp else NA_real_)
  }
  # Fit both estimators for a single PA and return its gap paths plus the
  # diagnostics that say whether they can be read.
  #
  # `di` is that PA's rows: one PA unit (arm 1) and its donors (arm 0), every
  # observed year, already ordered by (unit_id, year).
  fit_one_pa <- function(di) {
    des  <- di$pa_year_designated[1L]
    yrs  <- sort(unique(di$year))
    us   <- unique(di$unit_id)
    ny   <- length(yrs); nu <- length(us)
    # EXACT alignment, not a row count. `di` is sorted by (unit_id, year), so
    # every unit must contribute the same year vector for the matrix fill below
    # to line units up with columns. A row-count check would pass on
    # compensating gaps -- and gaps do occur, because load_papanel_sample()
    # drops unit-years observing no light at all.
    if (nu < 2L || !identical(di$year, rep(yrs, times = nu))) return(NULL)

    M   <- matrix(di$y, nrow = ny, ncol = nu)          # years x units
    arm <- di$arm[match(us, di$unit_id)]
    tr  <- which(arm == 1L)
    if (length(tr) != 1L) return(NULL)

    # k is pair-level and identical on every unit of the PA, so it can be read
    # off the treated column. post is k >= 0, inclusive of the designation year.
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

    ### IN-SPACE PLACEBOS ###
    #
    # Every donor treated as if designated at this PA's date, against the
    # REMAINING donors -- the real PA is excluded from each placebo's pool
    # because it is treated and cannot serve as a control. Same event time, same
    # procedure, same lambdas rule.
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
        # treated unit's own rank: a p-value of exactly 0 is not attainable and
        # should not be, since the null distribution has finite support.
        p_ratio <- (1 + sum(pr[1, keep] >= f$ratio)) / (1 + n_plc)
        # ONE-SIDED, IN THE DIRECTION THE HYPOTHESIS NAMES: a protected area is
        # effective if it is DARKER than its counterfactual, so what counts is
        # how few placebos fall below it. A two-sided ratio test would credit a
        # PA that brightened.
        p_neg   <- (1 + sum(pr[2, keep] <= f$gap_post_ascm)) / (1 + n_plc)
        plc_med <- stats::median(pr[1, keep])
      }
    }

    # THE TWO INPUTS TO papanel_pre_fit_screen(), computed here because
    # rmspe_pre_ascm is a property of the fit and cannot be recovered downstream.
    # sd_pre = 0 means a flat pre-path: no weighting beats any other and
    # rmspe_pre is ~0 by construction rather than by merit, so nrmse is NA there
    # rather than Inf -- undefined, not merely large, which is what keeps the
    # screen's two cases distinguishable instead of collapsing into one.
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
        dark          = as.integer(pre_lvl == 0),
        lambda_a_cv   = lam_a,
        cv_ok         = as.integer(can_cv),
        qp_gap        = f$qp_gap,
        donors_dark   = as.integer(f$degenerate),
        rmspe_pre_scm  = f$rmspe_pre_scm,
        rmspe_pre_ascm = f$rmspe_pre_ascm,
        rmspe_post_scm = f$rmspe_post_scm,
        gap_post_scm   = f$gap_post_scm,
        gap_post_ascm  = f$gap_post_ascm,
        # PER-PA INFERENCE. ratio is Abadie's post/pre RMSPE statistic;
        # placebo_ratio_med is the same statistic's median over this PA's own
        # placebos, so a ratio can be read against its local null without
        # opening another file.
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
  cat("=== PA-level synthetic control: nighttime lights ===\n")
  t1 <- proc.time()

  # load_papanel_sample() is THE definition of a papanel sample -- the
  # restrictions, the frame and the cohort exclusion. Nothing here re-implements
  # any filter it owns.
  d <- load_papanel_sample(
    "light",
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
}

#################################
### fits ########################
#################################
{
  cat("\n=== Fitting one synthetic control per protected area ===\n")
  t2 <- proc.time()
  set.seed(SEED)

  # Split once. `split` on the sorted frame is O(n) and gives each worker a
  # contiguous slice; splitting inside the loop would re-scan the frame per PA.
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

  cat(sprintf("  %s PAs fitted, %s not fittable (< %d pre-treatment years, no ",
              fmt_n(nrow(dg)), fmt_n(n_unfit), MIN_T0))
  cat("post period, or a ragged unit x year block)\n")
  cat(sprintf("  %s (%.1f%%) dark in every pre-treatment year\n",
              fmt_n(sum(dg$dark == 1L)), 100 * mean(dg$dark == 1L)))
  cat(sprintf("  fitted in %s on %d cores\n", elapsed_min(t2), CORES))

  ### the optimality gate ###
  #
  # A halt, not a warning, and on EVERY fit rather than a subsample -- the
  # residual is already computed inside the solver. See scm_weights() for why
  # nothing downstream would catch a bad solve.
  kv   <- dg$qp_gap[dg$donors_dark == 0L]
  nbad <- sum(!is.finite(kv) | kv > QP_GAP_TOL)
  if (nbad > 0L) {
    stop(sprintf(paste0("solve.QP returned a non-optimal point on %s of %s ",
                        "fits (worst Frank-Wolfe duality gap %.3g against ",
                        "%.3g). Check LAMBDA_W and the donor block."),
                 fmt_n(nbad), fmt_n(length(kv)), max(kv[is.finite(kv)]),
                 QP_GAP_TOL))
  }
  cat(sprintf("  [ok] every fit solved exactly (worst duality gap %.2g)\n",
              max(kv)))

  n_dd <- sum(dg$donors_dark == 1L)
  if (n_dd > 0L) {
    cat(sprintf(paste0("  %s PAs have EVERY donor dark in every pre-treatment ",
                       "year: no weighting beats any other and they take ",
                       "uniform weights\n"), fmt_n(n_dd)))
  }

  n_nocv <- sum(dg$cv_ok == 0L)
  if (n_nocv > 0L) {
    cat(sprintf(paste0("  %s PAs have too short a pre-period to cross-validate ",
                       "either lambda and take the grid medians\n"),
                fmt_n(n_nocv)))
  }

  # The augmentation minimises pre-treatment imbalance by construction, so it
  # cannot fit the pre-period worse than the weights alone do except through a
  # sign or lambda error. Reported rather than asserted only because the CV can
  # legitimately pick a lambda that is not the pre-fit optimum.
  worse <- sum(dg$rmspe_pre_ascm > dg$rmspe_pre_scm + 1e-9)
  cat(sprintf("  augmentation improves the pre-fit on %s of %s PAs (%.1f%%)\n",
              fmt_n(nrow(dg) - worse), fmt_n(nrow(dg)),
              100 * (nrow(dg) - worse) / nrow(dg)))

  ### per-PA inference ###
  #
  # ALWAYS AGAINST THE NULL EXPECTATION. A count of significant PAs means
  # nothing on its own -- at alpha over N tests, alpha*N come back significant
  # when nothing is happening at all, and that number is what a reader needs
  # beside the count to know whether it is a finding.
  if (PLACEBO_N > 0L) {
    ok_p <- !is.na(dg$p_neg)
    cat(sprintf("\n  in-space placebos: %s of %s PAs carry a p-value ",
                fmt_n(sum(ok_p)), fmt_n(nrow(dg))))
    cat(sprintf("(>= %d placebos; median %s per PA)\n", PLACEBO_MIN,
                fmt_n(stats::median(dg$n_placebo[ok_p]))))
    for (a in c(0.10, 0.05)) {
      n_eff <- sum(dg$p_neg[ok_p] <= a)
      n_brt <- sum(dg$p_ratio[ok_p] <= a)
      cat(sprintf(paste0("    p_neg <= %.2f : %s PAs darker than their own ",
                         "donors (%.1f%%), against %s expected by chance\n"),
                  a, fmt_n(n_eff), 100 * n_eff / sum(ok_p),
                  fmt_n(round(a * sum(ok_p)))))
      cat(sprintf(paste0("    p_ratio <= %.2f: %s PAs moved more than their ",
                         "own donors in EITHER direction (%.1f%%), against %s ",
                         "expected\n"),
                  a, fmt_n(n_brt), 100 * n_brt / sum(ok_p),
                  fmt_n(round(a * sum(ok_p)))))
    }
    # UNIFORM UNDER THE GLOBAL NULL. If no protected area does anything, the
    # p-values are uniform and this is 0.5; a value below it is evidence of
    # effects SOMEWHERE, which is a stronger and more honest statement than any
    # count of individually significant units.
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

  # THE PA-LEVEL KEYS RIDE ON EVERY ROW. There is no separate registry to join:
  # the consumer gets one table and cannot pair it with the wrong vintage of a
  # second one. gid_0 comes off the PA row and never a donor's -- donors are
  # matched on stratum and area only and need not carry a single country at all.
  #
  key  <- dg[, c("pa_uid", "run_id", "gid_0", "cohort", "n_cells", "dark")]
  gaps <- merge(gaps, key, by = "pa_uid", sort = FALSE)

  # So does the provenance, for the same reason. The downstream script reports a
  # sample it never selected, so it has to be able to name it without being told.
  gaps$sample <- RS$label
  gaps$spec   <- sprintf(paste0("ridge-augmented SCM (Ben-Michael/Feller/",
                                "Rothstein 2021) on total DN summed over each PA, ",
                                "lambda_w=%g fixed, lambda_a ",
                                "cross-validated per PA, exact QP (solve.QP)"),
                         LAMBDA_W)

  gaps <- gaps[order(gaps$pa_uid, gaps$year),
               c("pa_uid", "run_id", "gid_0", "cohort", "n_cells", "dark",
                 "year", "k", "gap_ascm", "gap_scm", "sample", "spec")]

  # THE FULL REALISED k RANGE, unwindowed. Windowing here would silently cap
  # what any downstream exhibit can ever show, and the cost of carrying it is a
  # few MB.
  atomic_write_fst(gaps, paths$pscm_gaps)
  cat(sprintf("  Wrote %s (%s rows, %s PAs, k %d..%d) (%s)\n",
              paths$pscm_gaps, fmt_n(nrow(gaps)),
              fmt_n(length(unique(gaps$pa_uid))), min(gaps$k), max(gaps$k),
              elapsed_min(t3)))

  diag_header <- paste0(
    "# paurban.analysis.papanel.scm.lights.R | PER-PA CREDIBILITY DIAGNOSTICS ",
    "-- READ BEFORE ANY COEFFICIENT. One row per fitted protected area. The ",
    "ESTIMATES are not here: this script only fits, and the curves are drawn ",
    "from results/paurban.analysis.papanel.scm.lights.gaps.fst by ",
    "paurban.analysis.papanel.scm.complementary.fig.R. ",
    "rmspe_pre_scm / rmspe_pre_ascm are how closely each counterfactual tracks ",
    "the PA before designation, in total DN; compare against pre_level on that ",
    "same total scale. dark=1 means the PA is dark in every pre-treatment year: ",
    "rmspe_pre is then trivially ~0, eff_donors is large because the weights ",
    "spread over every dark donor, and NO PART OF THAT IS EVIDENCE THE ",
    "COUNTERFACTUAL IS RIGHT. eff_donors is 1/sum(w^2), the effective number of ",
    "donors carrying the fit. hull is -1 if the PA's pre-treatment level is ",
    "below every donor's and +1 if above: outside the hull the weights cannot ",
    "match the level and the augmentation is doing all the work. lambda_a_cv is ",
    "the ridge on the outcome-model AUGMENTATION, chosen per PA by holding out ",
    "the last pre-treatment years; cv_ok=0 marks the PAs whose pre-period was ",
    "too short to choose it. The ridge on the WEIGHTS -- what makes them unique ",
    "at all -- is fixed and is not a column. qp_gap is the Frank-Wolfe ",
    "duality gap of the exact QP solve and the run halts rather than writing a ",
    "fit that fails it. donors_dark=1 marks PAs whose donors are ALL ",
    "dark in every pre-treatment year, where no weighting beats any other and ",
    "the weights are uniform by construction rather than by fit. ",
    "gap_post_scm and gap_post_ascm are the mean post-designation gaps over the ",
    "PA's WHOLE post-period, so they will not reproduce any windowed curve. | ",
    "PER-PA INFERENCE, IN-SPACE PLACEBOS (Abadie, Diamond & Hainmueller 2010): ",
    "each of the PA's own pseudo-PAs is refitted as if designated at the same ",
    "date against the remaining donors, through the identical procedure, and ",
    "the PA is ranked against them. n_placebo is how many were usable and ",
    "p-values are NA below the minimum. ratio is the PA's post/pre RMSPE and ",
    "placebo_ratio_med the median of the same statistic over its own placebos. ",
    "p_neg is ONE-SIDED IN THE DIRECTION THE HYPOTHESIS NAMES -- the share of ",
    "placebos at least as DARK relative to their counterfactual -- and is the ",
    "column to read for 'is this PA effective'. p_ratio is the two-sided ",
    "magnitude test and counts a PA that BRIGHTENED as extreme, so it answers ",
    "'did anything happen', not 'did protection work'. | THREE CAUTIONS. (1) ",
    "COUNT AGAINST THE NULL: at alpha over N protected areas, alpha*N come back ",
    "significant when nothing is happening, so a raw count of p<0.05 is not a ",
    "finding -- compare it with 0.05*N, and read mean(p_neg), which is 0.5 ",
    "under the global null. (2) The smallest attainable p-value is ",
    "1/(n_placebo+1), so these cannot resolve below ~0.01 and no multiplicity ",
    "correction over 9,579 tests will leave anything standing. (3) DONORS ARE ",
    "NOT EXCHANGEABLE WITH PROTECTED AREAS -- they are matched on stratum and ",
    "area only and are markedly more developed -- so this is an approximate ",
    "randomisation test, not an exact permutation test.")
  atomic_write_csv(dg, paths$pscm_diag, header = diag_header)
  cat(sprintf("  Wrote %s (%s rows)\n", paths$pscm_diag, fmt_n(nrow(dg))))
}

#################################

#################################
### estimator comparison ########
#################################
# OFF by default. This is the hold-out harness that chose ridge-augmented SCM
# over the alternatives: refit on the pre-period minus its last HOLDOUT_H years
# and score each estimator on predicting them. It is here so the choice is
# reproducible rather than an assertion in a header, and so pointing it at a
# further estimator is a flag rather than a rewrite.
if (DO_HOLDOUT) {
  cat("\n=== Hold-out estimator comparison (DO_HOLDOUT) ===\n")
  t4 <- proc.time()
  set.seed(SEED)
  hids <- sample(pa_ids, min(HOLDOUT_N, length(pa_ids)))

  score_one <- function(id) {
    di  <- d[by_pa[[match(id, pa_ids)]], , drop = FALSE]
    yrs <- sort(unique(di$year)); us <- unique(di$unit_id)
    ny  <- length(yrs); nu <- length(us)
    if (nu < 2L || !identical(di$year, rep(yrs, times = nu))) return(NULL)
    M   <- matrix(di$y, nrow = ny, ncol = nu)
    arm <- di$arm[match(us, di$unit_id)]
    tr  <- which(arm == 1L); if (length(tr) != 1L) return(NULL)
    kk  <- di$k[di$unit_id == us[tr]][order(di$year[di$unit_id == us[tr]])]
    pre <- which(kk < 0L)
    if (length(pre) < MIN_T0 + HOLDOUT_H) return(NULL)
    hold <- tail(pre, HOLDOUT_H); trn <- setdiff(pre, hold)
    Dall <- M[, -tr, drop = FALSE]; if (anyNA(Dall)) return(NULL)
    Y1 <- M[trn, tr]; Y0 <- Dall[trn, , drop = FALSE]

    inh <- tail(trn, LAM_HOLD); int <- setdiff(trn, inh)
    la  <- if (length(int) >= 3L) {
      Y1i <- M[int, tr]; Y0i <- Dall[int, , drop = FALSE]
      wi  <- scm_weights(Y1i, Y0i, LAMBDA_W)$w
      LAMBDA_A[which.min(vapply(LAMBDA_A, function(L) {
        s <- ascm_counterfactual(Y0i, Dall, wi, Y1i, L)
        sqrt(mean((M[inh, tr] - s[inh])^2))
      }, numeric(1)))]
    } else stats::median(LAMBDA_A)

    # The pair this script estimates.
    w      <- scm_weights(Y1, Y0, LAMBDA_W)$w
    s_scm  <- as.numeric(Dall %*% w)
    s_asc  <- ascm_counterfactual(Y0, Dall, w, Y1, la)
    # UNPENALISED SCM, for the record only. NOT identified here -- see LAMBDA_W
    # -- so this column measures what the degenerate estimator happens to do out
    # of sample at whatever optimum the solver lands on, not a rival
    # specification. solve.QP needs a positive-definite form, so the "no ridge"
    # column carries the smallest ridge that keeps it solvable.
    s_unp  <- as.numeric(Dall %*% scm_weights(Y1, Y0, 1e-8)$w)
    # The intercept relaxation (the synthdid ingredient), and the naive average.
    m1 <- mean(Y1); m0 <- colMeans(Y0)
    wd <- scm_weights(Y1 - m1, sweep(Y0, 2, m0), LAMBDA_W)$w
    s_di <- m1 + as.numeric(sweep(Dall, 2, m0) %*% wd)
    s_mean <- rowMeans(Dall)
    rm_ <- function(s) sqrt(mean((M[hold, tr] - s[hold])^2))
    data.frame(pa_uid = id, pre_level = mean(M[pre, tr]),
               ascm = rm_(s_asc), scm = rm_(s_scm), scm_unpenalised = rm_(s_unp),
               didsc = rm_(s_di), donor_mean = rm_(s_mean))
  }

  hs <- do.call(rbind, Filter(Negate(is.null),
                              mclapply(hids, score_one, mc.cores = CORES)))
  hl <- hs[hs$pre_level > 0, ]
  cat(sprintf("  %s PAs scored, %s lit. Median hold-out RMSPE over the last %d ",
              fmt_n(nrow(hs)), fmt_n(nrow(hl)), HOLDOUT_H))
  cat("pre-treatment years:\n")
  for (nm in c("ascm", "scm", "scm_unpenalised", "didsc", "donor_mean")) {
    cat(sprintf("    %-11s %.4f  (p90 %.4f)\n", nm, median(hl[[nm]]),
                quantile(hl[[nm]], 0.9)))
  }
  cat(sprintf("  (%s)\n", elapsed_min(t4)))
}

cat(sprintf("\n=== PA-level SCM fits complete (%s) ===\n", elapsed_min(t_start)))
cat("Gaps: ", paths$pscm_gaps, "\n", sep = "")
cat("Diag: ", paths$pscm_diag, "\n", sep = "")
cat("\nNext: Rscript code/paurban.analysis.papanel.scm.lights.fig.R\n")
