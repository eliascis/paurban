##############################################################
### paurban.analysis.papanel.sdid.settlement.growth.R ########
### PA-LEVEL SYNTHETIC DIFFERENCE-IN-DIFFERENCES: flow #######
##############################################################
#
# Purpose: Fit one synthetic difference-in-differences estimate per protected
#          area (Arkhangelsky et al. 2021) against the PA's own pseudo-PA donor
#          pool, on the same sample and outcome as the ridge-augmented synthetic
#          control, and compare the two estimators on the pooled effect, the
#          pre-designation fit and the event-time path.
#
# Input:   data/store/paurban.data.papanel.parquet   (via load_papanel_sample())
#          results/paurban.analysis.papanel.scm.settlement.growth.gaps.fst
#          data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.papanel.sdid.settlement.growth.gaps.fst
#          results/paurban.analysis.papanel.sdid.settlement.growth.csv
#          results/paurban.analysis.papanel.sdid.settlement.growth.event.csv
#          pub/figures/fig.papanel.sdid.settlement.growth.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(quadprog)
  library(parallel)
  library(dplyr)
  library(fst)
  library(ggplot2)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  SEED   <- 20260728L
  REF    <- -1L
  MIN_T0 <- 6L
  CORES  <- 10L

  # Time-weight ridge as a multiple of the noise level, as in the reference
  # implementation; it only makes the time-weight problem strictly convex.
  ZETA_LAMBDA_MULT <- 1e-6
  QP_GAP_TOL <- 1e-4

  BOOT <- 1000L
  CI_MULTIPLIER <- 1.96
  K_WIN <- c(-15L, 14L)
  ANCHOR_FIRST <- 2013L

  OUT_GAPS  <- "results/paurban.analysis.papanel.sdid.settlement.growth.gaps.fst"
  OUT_CSV   <- "results/paurban.analysis.papanel.sdid.settlement.growth.csv"
  OUT_EVENT <- "results/paurban.analysis.papanel.sdid.settlement.growth.event.csv"
  OUT_FIG   <- "pub/figures/fig.papanel.sdid.settlement.growth.pdf"
  IN_ASCM   <- "results/paurban.analysis.papanel.scm.settlement.growth.gaps.fst"
  IN_PAIR   <- "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst"
}

#################################
### solver ######################
#################################
{
  # argmin ||A x - b||^2 + ridge * ||x||^2  subject to sum(x) = 1, x >= 0.
  # Solved exactly and scaled by mean(diag(A'A)), which leaves argmin unchanged.
  simplex_ridge <- function(A, b, ridge) {
    J  <- ncol(A)
    G0 <- crossprod(A)
    md <- mean(diag(G0))
    if (!is.finite(md) || md <= 0) {
      return(list(x = rep(1 / J, J), qp_gap = 0, degenerate = TRUE))
    }
    G <- (G0 + max(ridge, 1e-8 * md) * diag(J)) / md
    d <- as.numeric(crossprod(A, b)) / md
    s <- solve.QP(Dmat = G, dvec = d,
                  Amat = cbind(rep(1, J), diag(J)),
                  bvec = c(1, rep(0, J)), meq = 1L)
    x <- pmax(s$solution, 0)
    x <- x / sum(x)
    g <- as.numeric(G %*% x - d)
    list(x = x, qp_gap = sum(g * x) - min(g), degenerate = FALSE)
  }

  # One treated unit against one donor matrix (years x donors).
  sdid_unit <- function(y, Dall, pre, post) {
    Y0_pre <- Dall[pre, , drop = FALSE]
    T0 <- length(pre); T1 <- length(post); J <- ncol(Dall)

    # Noise level: sd of the donors' first differences over the pre-period.
    sigma <- stats::sd(as.vector(diff(Y0_pre)))
    if (!is.finite(sigma)) sigma <- 0
    zeta  <- (T1^(1 / 4)) * sigma

    # Unit weights with a free intercept: centre every series over the
    # pre-period, then match the centred paths.
    Y0c <- sweep(Y0_pre, 2, colMeans(Y0_pre))
    y1c <- y[pre] - mean(y[pre])
    fw  <- simplex_ridge(Y0c, y1c, zeta^2 * T0)

    # Time weights with a free intercept: centre across donors, then match the
    # donors' post-period means with their pre-period years.
    A  <- t(Y0_pre)
    Ac <- sweep(A, 2, colMeans(A))
    bp <- colMeans(Dall[post, , drop = FALSE])
    fl <- simplex_ridge(Ac, bp - mean(bp), (ZETA_LAMBDA_MULT * sigma)^2 * J)

    gap    <- y - as.numeric(Dall %*% fw$x)
    base   <- sum(fl$x * gap[pre])
    effect <- gap - base

    list(effect = effect, gap = gap, base = base, tau = mean(effect[post]),
         zeta = zeta, sigma = sigma,
         eff_donors = 1 / sum(fw$x^2), w_max = max(fw$x),
         eff_pre_years = 1 / sum(fl$x^2), lambda_max = max(fl$x),
         qp_gap_w = fw$qp_gap, qp_gap_l = fl$qp_gap,
         donors_static = fw$degenerate, time_degenerate = fl$degenerate,
         rmspe_pre = sqrt(mean(effect[pre]^2)))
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

    f <- sdid_unit(M[, tr], Dall, pre, post)
    data.frame(
      pa_uid = di$pa_uid[1L], year = yrs, k = kk, y_pa = M[, tr],
      effect_sdid = f$effect, gap_w_sdid = f$gap, base_sdid = f$base,
      tau_sdid = f$tau, zeta = f$zeta, sigma = f$sigma,
      n_donors_sdid = ncol(Dall), n_pre_sdid = length(pre), n_post_sdid = length(post),
      eff_donors_sdid = f$eff_donors, w_max_sdid = f$w_max,
      eff_pre_years = f$eff_pre_years, lambda_max = f$lambda_max,
      qp_gap_w = f$qp_gap_w, qp_gap_l = f$qp_gap_l,
      donors_static_sdid = f$donors_static, time_degenerate = f$time_degenerate,
      rmspe_pre_sdid = f$rmspe_pre
    )
  }
}

#################################
### the sample ##################
#################################
{
  cat("=== PA-level synthetic difference-in-differences: settlement growth ===\n")
  t1 <- proc.time()

  baseline   <- papanel_settlement_growth_baseline_sample()
  fit_pa_ids <- baseline$pa_uid[baseline$baseline_settled]
  d <- load_papanel_sample(
    "settlement",
    year_min     = NULL,
    year_end     = NULL,
    min_pa_cells = NA_integer_,
    min_donors   = NA_integer_,
    access_q     = NA_integer_,
    access_nq    = 3L,
    pa_ids       = fit_pa_ids,
    pa_ids_label = PA_SETTLEMENT_BASELINE_LABEL,
    ref          = REF
  )
  d <- d[order(d$pa_uid, d$unit_id, d$year), ]

  ### the flow ###
  yrs <- sort(unique(d$year))
  ny  <- length(yrs)
  if (nrow(d) %% ny != 0L ||
      !identical(d$year, rep(yrs, times = nrow(d) %/% ny))) {
    stop("The settlement sample is not rectangular in (unit, year).")
  }
  nu <- nrow(d) %/% ny
  d$y <- as.vector(rbind(NA_real_, diff(matrix(d$y, nrow = ny, ncol = nu))))
  drop <- is.na(d$y)
  if (!all(d$year[drop] == yrs[1L]) || sum(drop) != nu) {
    stop("The flow is undefined somewhere other than the opening year.")
  }
  d <- d[!drop, c("pa_uid", "unit_id", "arm", "year", "k", "y")]
  invisible(gc())

  pa_ids <- unique(d$pa_uid)
  cat(sprintf("  flow %d-%d: %s PAs, %s units, %s rows (%s)\n",
              min(d$year), max(d$year), fmt_n(length(pa_ids)), fmt_n(nu),
              fmt_n(nrow(d)), elapsed_min(t1)))
}

#################################
### fits ########################
#################################
{
  cat("\n=== Fitting one synthetic DiD per protected area ===\n")
  t2 <- proc.time()

  by_pa <- split(seq_len(nrow(d)), d$pa_uid)
  by_pa <- by_pa[as.character(pa_ids)]
  fit_idx <- function(i) fit_one_pa(d[by_pa[[i]], , drop = FALSE])
  res_list <- mclapply(seq_along(pa_ids), fit_idx, mc.cores = CORES,
                       mc.preschedule = TRUE)

  errs <- vapply(res_list, function(x) inherits(x, "try-error"), logical(1))
  if (any(errs)) {
    stop(sprintf("%s of %s fits errored in the workers. First: %s",
                 fmt_n(sum(errs)), fmt_n(length(errs)),
                 as.character(res_list[[which(errs)[1L]]])))
  }
  ok   <- !vapply(res_list, is.null, logical(1))
  sdid <- bind_rows(res_list[ok])
  rm(res_list, d, by_pa); invisible(gc())

  if (any(sdid$qp_gap_w > QP_GAP_TOL) || any(sdid$qp_gap_l > QP_GAP_TOL)) {
    stop(sprintf("The duality-gap gate failed: max unit-weight gap %.2e, max time-weight gap %.2e.",
                 max(sdid$qp_gap_w), max(sdid$qp_gap_l)))
  }
  cat(sprintf("  fitted %s of %s PAs; max duality gap %.1e (unit) / %.1e (time) (%s)\n",
              fmt_n(n_distinct(sdid$pa_uid)), fmt_n(length(pa_ids)),
              max(sdid$qp_gap_w), max(sdid$qp_gap_l), elapsed_min(t2)))
}

#################################
### align with the ASCM fit #####
#################################
{
  ascm <- read_fst(IN_ASCM, columns = c("pa_uid", "year", "k", "gid_0", "cohort",
                                        "n_cells", "gap_ascm", "gap_scm", "sd_pre",
                                        "nrmse_ascm", "no_growth"))
  g <- inner_join(sdid, ascm, by = c("pa_uid", "year", "k"))
  if (nrow(g) != nrow(ascm) || nrow(g) != nrow(sdid)) {
    stop(sprintf("The synthetic-DiD fits (%s rows) and the ASCM gap database (%s rows) do not cover the same PA-years (%s matched).",
                 fmt_n(nrow(sdid)), fmt_n(nrow(ascm)), fmt_n(nrow(g))))
  }

  # Same outcome as the pair panel's treated arm, or the comparison is void.
  pair <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "year", "y", "stratum_id")) %>%
    filter(arm == 1L) %>%
    select(pa_uid = pair_id, year, y_pair = y, stratum_id)
  chk <- inner_join(g[, c("pa_uid", "year", "y_pa")], pair, by = c("pa_uid", "year"))
  if (nrow(chk) != nrow(g) || max(abs(chk$y_pa - chk$y_pair)) > 1e-6) {
    stop("The treated outcome here does not reproduce the pair panel's treated arm.")
  }
  g <- left_join(g, distinct(pair, pa_uid, stratum_id), by = "pa_uid")
  rm(sdid, ascm, pair, chk); invisible(gc())

  g$post <- as.integer(g$k >= 0L)
  g$main <- g$sd_pre > 0 & g$nrmse_ascm <= 1
  atomic_write_fst(g, OUT_GAPS)
  cat(sprintf("  aligned with the ASCM fit: %s PA-years, %s PAs (%s in the main sample)\n",
              fmt_n(nrow(g)), fmt_n(n_distinct(g$pa_uid)),
              fmt_n(n_distinct(g$pa_uid[g$main]))))
}

#################################
### pooled comparison ###########
#################################
{
  set.seed(SEED)
  est_cols <- c(scm = "gap_scm", ascm = "gap_ascm", sdid = "effect_sdid")

  summarise_one <- function(x, sample_label, window_label) {
    out <- lapply(names(est_cols), function(e) {
      v    <- x[[est_cols[[e]]]]
      post <- x$post == 1L
      ctot <- tapply(v[post], x$gid_0[post], sum)
      boot <- vapply(seq_len(BOOT), function(b) {
        sum(ctot[sample.int(length(ctot), replace = TRUE)])
      }, numeric(1))
      se <- stats::sd(boot)
      data.frame(
        sample = sample_label, window = window_label, estimator = e,
        n_pa = n_distinct(x$pa_uid), n_countries = n_distinct(x$gid_0),
        pa_years_pre = sum(!post), pa_years_post = sum(post),
        mean_pre_m2 = mean(v[!post]), mean_post_m2 = mean(v[post]),
        post_minus_pre_m2 = mean(v[post]) - mean(v[!post]),
        rms_pre_m2 = sqrt(mean(v[!post]^2)),
        total_post_km2 = sum(v[post]) / 1e6,
        total_se_km2 = se / 1e6,
        total_ci_low_km2 = (sum(v[post]) - CI_MULTIPLIER * se) / 1e6,
        total_ci_high_km2 = (sum(v[post]) + CI_MULTIPLIER * se) / 1e6,
        share_pa_negative = mean(tapply(v[post], x$pa_uid[post], sum) < 0)
      )
    })
    bind_rows(out)
  }

  res <- bind_rows(
    summarise_one(g[g$main, ], "main (good pre-fit)", "all years"),
    summarise_one(g[g$main & g$year < ANCHOR_FIRST, ], "main (good pre-fit)", "through 2012"),
    summarise_one(g, "fit universe", "all years")
  )
  write.csv(res, OUT_CSV, row.names = FALSE)

  cat("\n=== Pooled comparison (m2 per PA-year; totals in km2) ===\n")
  show <- res
  num  <- vapply(show, is.numeric, logical(1))
  show[num] <- lapply(show[num], function(z) signif(z, 5))
  write.table(show, sep = "\t", row.names = FALSE, quote = FALSE)

  pa <- g[g$main & !duplicated(g$pa_uid), ]
  cat(sprintf("\n  SDID weights, main sample: median effective donors %.1f, median effective pre-years %.1f of %.0f, donors static in %s PAs\n",
              stats::median(pa$eff_donors_sdid), stats::median(pa$eff_pre_years),
              stats::median(pa$n_pre_sdid), fmt_n(sum(pa$donors_static_sdid))))
  cat(sprintf("  per-PA correlation of mean post effect, SDID vs ASCM: %.3f\n",
              stats::cor(tapply(g$effect_sdid[g$main & g$post == 1L], g$pa_uid[g$main & g$post == 1L], mean),
                         tapply(g$gap_ascm[g$main & g$post == 1L], g$pa_uid[g$main & g$post == 1L], mean))))
}

#################################
### event-time path #############
#################################
{
  ev <- g[g$main & g$k >= K_WIN[1L] & g$k <= K_WIN[2L], ]
  event <- bind_rows(lapply(names(est_cols), function(e) {
    ev %>%
      group_by(k) %>%
      summarise(estimator = e, n_pa = n(), mean_m2 = mean(.data[[est_cols[[e]]]]),
                .groups = "drop")
  }))
  write.csv(event, OUT_EVENT, row.names = FALSE)

  labs_est <- c(scm = "Synthetic control", ascm = "Ridge-augmented synthetic control",
                sdid = "Synthetic difference-in-differences")
  event$estimator <- factor(labs_est[event$estimator], levels = labs_est)
  p <- ggplot(event, aes(x = k, y = mean_m2, colour = estimator, shape = estimator)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_vline(xintercept = -0.5, colour = "grey60") +
    geom_line(linewidth = 0.5) +
    geom_point(size = 1.6) +
    scale_colour_manual(values = c("grey55", "black", "#D55E00")) +
    scale_y_continuous(labels = function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)) +
    labs(x = "Years relative to designation",
         y = expression(paste("Mean treated-minus-synthetic difference (m"^2, "/PA/year)")),
         colour = NULL, shape = NULL) +
    theme_bw(base_size = 9) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
  ggsave(OUT_FIG, p, width = 6.5, height = 4, device = cairo_pdf)

  cat(sprintf("\n  Wrote %s, %s, %s\n  Wrote %s\n", OUT_GAPS, OUT_CSV, OUT_EVENT, OUT_FIG))
  cat(sprintf("\n=== Synthetic DiD on settlement growth complete (%s) ===\n",
              elapsed_min(t_start)))
}
