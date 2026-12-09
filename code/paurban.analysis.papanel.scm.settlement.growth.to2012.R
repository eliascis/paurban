##############################################################
### paurban.analysis.papanel.scm.settlement.growth.to2012.R ##
### SENSITIVITY: the WSF record closed at 2012 ###############
##############################################################
#
# Purpose: Report the summed-gap estimand without the WSF terminal years
#          2013-2015, and establish that closing the record at 2012 before
#          fitting gives the same answer. The synthetic-control weights and the
#          ridge augmentation use pre-designation years only, so for every PA
#          designated by 2012 a refit on 1986-2012 must return the stored gaps
#          on those years; the cohorts of 2013-2015 have no post-designation
#          year left either way. The script refits, asserts that identity, and
#          reports the estimate with its sample and follow-up counts. The
#          estimator is duplicated from the fitting script and must first
#          reproduce its stored gaps on the full record.
#
# Input:   data/store/paurban.data.papanel.parquet   (via load_papanel_sample())
#          data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.papanel.scm.settlement.growth.to2012.csv
#          pub/tables/tab.papanel.scm.settlement.growth.to2012.tex

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(quadprog)
  library(parallel)
  library(dplyr)
  library(fst)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  SEED  <- 20260728L
  BOOT  <- 1000L
  CORES <- 10L
  YEAR_END_SENSITIVITY <- 2012L
  MAX_NRMSE <- 1

  # Copied from paurban.analysis.papanel.scm.settlement.growth.R; the
  # reproduction gate below is what catches these going stale.
  REF       <- -1L
  MIN_T0    <- 6L
  LAMBDA_W  <- 0.003
  LAMBDA_A  <- c(0.001, 0.01, 0.05, 0.1, 0.5, 1, 5)
  LAM_HOLD  <- 2L
  LAM_FLOOR <- 1e-8
  QP_GAP_TOL <- 1e-4
  REPRO_TOL  <- 1e-6

  IN_PAIR  <- "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst"
  OUT_CSV  <- "results/paurban.analysis.papanel.scm.settlement.growth.to2012.csv"
  OUT_TEX  <- "pub/tables/tab.papanel.scm.settlement.growth.to2012.tex"
}

#################################
### estimator ###################
#################################
{
  scm_weights <- function(Y1, Y0, lam) {
    J  <- ncol(Y0)
    G0 <- crossprod(Y0)
    md <- mean(diag(G0))
    if (!is.finite(md) || md <= 0) return(list(w = rep(1 / J, J), qp_gap = 0))
    G <- (G0 + lam * md * diag(J)) / md
    b <- as.numeric(crossprod(Y0, Y1)) / md
    s <- solve.QP(Dmat = G, dvec = b, Amat = cbind(rep(1, J), diag(J)),
                  bvec = c(1, rep(0, J)), meq = 1L)
    w <- pmax(s$solution, 0)
    w <- w / sum(w)
    g <- as.numeric(G %*% w - b)
    list(w = w, qp_gap = sum(g * w) - min(g))
  }

  ascm_counterfactual <- function(Y0_pre, Dall, w, Y1_pre, lam_mult) {
    X   <- t(Y0_pre)
    Xc  <- sweep(X, 2, colMeans(X))
    p   <- ncol(Xc)
    lam <- max(lam_mult * sum(diag(crossprod(Xc))) / p, LAM_FLOOR)
    A   <- solve(crossprod(Xc) + lam * diag(p), t(Xc))
    imb <- Y1_pre - as.numeric(Y0_pre %*% w)
    as.numeric(Dall %*% w) + as.numeric(crossprod(A %*% t(Dall), imb))
  }

  fit_unit <- function(y, Dall, pre) {
    Y1_pre <- y[pre]
    Y0_pre <- Dall[pre, , drop = FALSE]
    inner_h <- tail(pre, LAM_HOLD)
    inner_t <- setdiff(pre, inner_h)
    if (length(inner_t) >= 3L) {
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
    cf_asc <- ascm_counterfactual(Y0_pre, Dall, fit$w, Y1_pre, lam_a)
    list(gap_asc = y - cf_asc, gap_scm = y - as.numeric(Dall %*% fit$w),
         qp_gap = fit$qp_gap)
  }

  fit_one_pa <- function(di) {
    yrs <- sort(unique(di$year))
    us  <- unique(di$unit_id)
    ny  <- length(yrs); nu <- length(us)
    if (nu < 2L || !identical(di$year, rep(yrs, times = nu))) return(NULL)
    M   <- matrix(di$y, nrow = ny, ncol = nu)
    arm <- di$arm[match(us, di$unit_id)]
    tr  <- which(arm == 1L)
    if (length(tr) != 1L) return(NULL)
    kk   <- di$k[di$unit_id == us[tr]][order(di$year[di$unit_id == us[tr]])]
    pre  <- which(kk < 0L)
    post <- which(kk >= 0L)
    if (length(pre) < MIN_T0 || length(post) < 1L) return(NULL)
    Dall <- M[, -tr, drop = FALSE]
    if (anyNA(Dall) || anyNA(M[, tr])) return(NULL)

    f      <- fit_unit(M[, tr], Dall, pre)
    sd_pre <- stats::sd(M[pre, tr])
    rmspe  <- sqrt(mean(f$gap_asc[pre]^2))
    data.frame(
      pa_uid = di$pa_uid[1L], year = yrs, k = kk, y_pa = M[, tr],
      gap_ascm = f$gap_asc, gap_scm = f$gap_scm,
      n_pre = length(pre), n_post = length(post), sd_pre = sd_pre,
      nrmse_ascm = if (is.finite(sd_pre) && sd_pre > 0) rmspe / sd_pre else NA_real_,
      qp_gap = f$qp_gap
    )
  }

  fit_frame <- function(year_end, label) {
    t0 <- proc.time()
    baseline   <- papanel_settlement_growth_baseline_sample(quiet = TRUE)
    fit_pa_ids <- baseline$pa_uid[baseline$baseline_settled]
    d <- load_papanel_sample(
      "settlement", year_min = NULL, year_end = year_end,
      min_pa_cells = NA_integer_, min_donors = NA_integer_,
      access_q = NA_integer_, access_nq = 3L,
      pa_ids = fit_pa_ids, pa_ids_label = PA_SETTLEMENT_BASELINE_LABEL,
      ref = REF, verbose = FALSE
    )
    d <- d[order(d$pa_uid, d$unit_id, d$year), c("pa_uid", "unit_id", "arm", "year", "k", "y")]
    yrs <- sort(unique(d$year)); ny <- length(yrs)
    if (nrow(d) %% ny != 0L || !identical(d$year, rep(yrs, times = nrow(d) %/% ny))) {
      stop("The settlement sample is not rectangular in (unit, year).")
    }
    nu  <- nrow(d) %/% ny
    d$y <- as.vector(rbind(NA_real_, diff(matrix(d$y, nrow = ny, ncol = nu))))
    d   <- d[!is.na(d$y), ]
    pa_ids <- unique(d$pa_uid)
    by_pa  <- split(seq_len(nrow(d)), d$pa_uid)[as.character(pa_ids)]
    res <- mclapply(seq_along(pa_ids), function(i) fit_one_pa(d[by_pa[[i]], , drop = FALSE]),
                    mc.cores = CORES, mc.preschedule = TRUE)
    errs <- vapply(res, function(x) inherits(x, "try-error"), logical(1))
    if (any(errs)) stop("Fits errored in the workers. First: ", as.character(res[[which(errs)[1L]]]))
    out <- bind_rows(res[!vapply(res, is.null, logical(1))])
    if (any(out$qp_gap > QP_GAP_TOL)) {
      stop(sprintf("The duality-gap gate failed (max %.2e).", max(out$qp_gap)))
    }
    cat(sprintf("  %s: flow %d-%d, %s of %s PAs fitted (%s)\n", label, min(out$year),
                max(out$year), fmt_n(n_distinct(out$pa_uid)), fmt_n(length(pa_ids)),
                elapsed_min(t0)))
    out
  }
}

#################################
### reproduction gate ###########
#################################
{
  cat("=== Settlement-growth sensitivity: record closed at 2012 ===\n")
  pair <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "year", "k", "y", "gap_ascm",
                                        "gid_0", "cohort", "sd_pre", "nrmse_ascm")) %>%
    filter(arm == 1L) %>% rename(pa_uid = pair_id)

  full <- fit_frame(NULL, "full record")
  chk  <- inner_join(full[, c("pa_uid", "year", "gap_ascm")],
                     pair[, c("pa_uid", "year", "gap_ascm")],
                     by = c("pa_uid", "year"), suffix = c("_new", "_stored"))
  repro <- max(abs(chk$gap_ascm_new - chk$gap_ascm_stored))
  if (nrow(chk) != nrow(pair) || nrow(chk) != nrow(full) || repro > REPRO_TOL) {
    stop(sprintf(paste0("The duplicated estimator does not reproduce the stored fit ",
                        "(%s matched of %s stored rows; max abs difference %.3g)."),
                 fmt_n(nrow(chk)), fmt_n(nrow(pair)), repro))
  }
  cat(sprintf("  reproduction gate: %s PA-years, max abs difference %.2e\n",
              fmt_n(nrow(chk)), repro))
  rm(full, chk); invisible(gc())
}

#################################
### refit and estimands #########
#################################
{
  refit <- fit_frame(YEAR_END_SENSITIVITY, "record to 2012")

  # THE IDENTITY. Every PA designated by 2012, every year to 2012: the refit
  # must return the stored gap. A difference would mean post-designation
  # outcomes reach the weights.
  stored <- pair[pair$cohort <= YEAR_END_SENSITIVITY & pair$year <= YEAR_END_SENSITIVITY, ]
  idn <- inner_join(refit[, c("pa_uid", "year", "gap_ascm")],
                    stored[, c("pa_uid", "year", "gap_ascm")],
                    by = c("pa_uid", "year"), suffix = c("_refit", "_stored"))
  refit_diff <- max(abs(idn$gap_ascm_refit - idn$gap_ascm_stored))
  if (nrow(idn) != nrow(stored) || nrow(idn) != nrow(refit) || refit_diff > REPRO_TOL) {
    stop(sprintf(paste0("The refit on the record to %d does not return the stored gaps ",
                        "(%s matched of %s stored and %s refitted rows; max abs difference %.3g)."),
                 YEAR_END_SENSITIVITY, fmt_n(nrow(idn)), fmt_n(nrow(stored)),
                 fmt_n(nrow(refit)), refit_diff))
  }
  cat(sprintf("  refit identity: %s PAs designated by %d, %s PA-years, max abs difference %.2e\n",
              fmt_n(n_distinct(idn$pa_uid)), YEAR_END_SENSITIVITY, fmt_n(nrow(idn)), refit_diff))

  main <- pair[is.finite(pair$sd_pre) & pair$sd_pre > 0 &
                 is.finite(pair$nrmse_ascm) & pair$nrmse_ascm <= MAX_NRMSE, ]

  one <- function(label, x, post) {
    set.seed(SEED)
    sg <- pascm_summed_gap(x$gap_ascm, x$y - x$gap_ascm, post, x$gid_0, boot = BOOT)
    has_post <- tapply(post, x$pa_uid, any)
    data.frame(
      row = label,
      total_km2 = sg$total_m2 / 1e6, total_se_km2 = sg$total_se_m2 / 1e6,
      total_ci_low_km2 = sg$total_ci_low_m2 / 1e6, total_ci_high_km2 = sg$total_ci_high_m2 / 1e6,
      counterfactual_km2 = sg$cf_total_m2 / 1e6,
      share_pct = sg$share_pct, share_se_pct = sg$share_se_pct,
      share_ci_low_pct = sg$share_ci_low_pct, share_ci_high_pct = sg$share_ci_high_pct,
      p_value = sg$p_value, pre_share_pct = sg$pre_share_pct,
      n_pa_sample = n_distinct(x$pa_uid), n_pa_with_post = sum(has_post),
      n_countries = n_distinct(x$gid_0[post]),
      cohort_min = min(x$cohort[post]), cohort_max = max(x$cohort[post]),
      post_pa_years = sum(post), max_follow_up_years = max(x$k[post]) + 1L,
      year_last = max(x$year[post]), stringsAsFactors = FALSE)
  }
  res <- bind_rows(
    one("All years", main, main$k >= 0L),
    one("Without 2013-2015", main, main$k >= 0L & main$year <= YEAR_END_SENSITIVITY)
  )
  res$refit_to_2012_max_abs_gap_difference_m2 <- refit_diff
  res$bootstrap <- sprintf("country block bootstrap, %d replicates, seed %d", BOOT, SEED)
  write.csv(res, OUT_CSV, row.names = FALSE)

  show <- res[, c("row", "total_km2", "total_se_km2", "share_pct", "share_se_pct",
                  "p_value", "n_pa_with_post", "n_countries", "cohort_max",
                  "post_pa_years", "max_follow_up_years")]
  num <- vapply(show, is.numeric, logical(1))
  show[num] <- lapply(show[num], function(z) signif(z, 4))
  cat("\n")
  write.table(show, sep = "\t", row.names = FALSE, quote = FALSE)
}

#################################
### table fragment ##############
#################################
{
  int <- function(x) formatC(x, format = "d", big.mark = ",")
  short <- res[res$year_last == YEAR_END_SENSITIVITY, ]
  stopifnot(nrow(res) == 2L, nrow(short) == 1L, res$year_last[1L] > short$year_last)
  stars <- if (short$p_value < 0.01) {
    "^{***}"
  } else if (short$p_value < 0.05) {
    "^{**}"
  } else if (short$p_value < 0.10) {
    "^{*}"
  } else {
    ""
  }
  effect <- sprintf("Record through %d & %s & %s & $%.1f$ (%.1f) & $%.1f%s$ (%.1f) & ---",
                    short$year_last, int(short$n_pa_with_post), int(short$n_countries),
                    short$total_km2, short$total_se_km2, short$share_pct, stars, short$share_se_pct)
  coverage <- sprintf("Record through %d & \\multicolumn{2}{c}{%d--%d} & %s & \\multicolumn{2}{c}{%d}",
                      res$year_last, res$cohort_min, res$cohort_max,
                      int(res$post_pa_years), res$max_follow_up_years)
  lines <- c(effect, "\\addlinespace[3pt] & \\multicolumn{2}{c}{Designation cohorts} & \\shortstack{Post-designation\\\\PA-years} & \\multicolumn{2}{c}{Longest follow-up (years)}", coverage)
  writeLines(paste(lines, collapse = " \\\\\n"), OUT_TEX)
  cat(sprintf("\n  Wrote %s\n  Wrote %s\n", OUT_CSV, OUT_TEX))
  cat(sprintf("\n=== Record-to-2012 sensitivity complete (%s) ===\n", elapsed_min(t_start)))
}
