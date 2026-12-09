##############################################################
### paurban.analysis.papanel.pooled.settlement.growth.R ######
### POOLED ESTIMATORS ON A COMMON CONTROL POOL: flow #########
##############################################################
#
# Purpose: Test estimators that pool protected areas by designation cohort
#          against one common pool of untreated land, on the same PAs, donors
#          and outcome as the PA-specific synthetic control: an imputation
#          difference-in-differences with country-by-year and biome-by-year
#          effects, cohort-wise synthetic difference-in-differences (with and
#          without those effects), sequential synthetic difference-in-differences
#          (Arkhangelsky and Samkov 2024), and partially pooled synthetic
#          control (Ben-Michael, Feller and Rothstein 2022).
#
# Input:   data/store/paurban.data.papanel.parquet   (via load_papanel_sample())
#          results/paurban.analysis.papanel.scm.settlement.growth.gaps.fst
#          data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.papanel.pooled.settlement.growth.csv
#          results/paurban.analysis.papanel.pooled.settlement.growth.event.csv
#          pub/figures/fig.papanel.pooled.settlement.growth.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(quadprog)
  library(parallel)
  library(dplyr)
  library(fst)
  library(fixest)
  library(ggplot2)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  SEED  <- 20260728L
  CORES <- 10L
  BOOT  <- as.integer(Sys.getenv("POOLED_BOOT", "200"))
  CI_MULTIPLIER <- 1.96

  ZETA_LAMBDA_MULT <- 1e-6
  PPSCM_NU     <- c(0, 0.5, 1)
  # Same relative ridge on the weights as the PA-specific fits (LAMBDA_W there):
  # with more control strata than pre-designation years the weights are not
  # identified without it.
  PPSCM_RIDGE  <- 0.003
  PPSCM_SWEEPS <- 300L
  PPSCM_TOL    <- 1e-7
  SEQ_PLACEBO_P <- 5L
  K_WIN <- c(-15L, 14L)
  ANCHOR_FIRST <- 2013L

  OUT_CSV   <- "results/paurban.analysis.papanel.pooled.settlement.growth.csv"
  OUT_EVENT <- "results/paurban.analysis.papanel.pooled.settlement.growth.event.csv"
  OUT_FIG   <- "pub/figures/fig.papanel.pooled.settlement.growth.pdf"
  IN_ASCM   <- "results/paurban.analysis.papanel.scm.settlement.growth.gaps.fst"
  IN_PAIR   <- "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst"
}

#################################
### solvers #####################
#################################
{
  # argmin ||A x - b||^2 + ridge ||x||^2  s.t. sum(x) = 1, x >= 0; exact.
  simplex_ridge <- function(A, b, ridge) {
    J  <- ncol(A)
    G0 <- crossprod(A)
    md <- mean(diag(G0))
    if (!is.finite(md) || md <= 0) return(rep(1 / J, J))
    G <- (G0 + max(ridge, 1e-8 * md) * diag(J)) / md
    d <- as.numeric(crossprod(A, b)) / md
    s <- solve.QP(Dmat = G, dvec = d, Amat = cbind(rep(1, J), diag(J)),
                  bvec = c(1, rep(0, J)), meq = 1L)
    x <- pmax(s$solution, 0)
    x / sum(x)
  }

  # argmin ||Z beta - y||^2 + sum(pen * beta^2)  s.t. sum(beta[constrained]) = 1.
  # No sign constraint; the last column of Z is the free intercept.
  eq_ridge <- function(Z, y, pen) {
    p  <- ncol(Z)
    cc <- c(rep(1, p - 1L), 0)
    K  <- rbind(cbind(2 * (crossprod(Z) + diag(pen, p)), cc), c(cc, 0))
    sol <- qr.solve(K, c(2 * crossprod(Z, y), 1), tol = 1e-14)
    sol[seq_len(p - 1L)]
  }

  # Synthetic DiD for one treated series x against control rows C (units x T).
  sdid_block <- function(x, C, pre, post, n_tr) {
    Cp    <- C[, pre, drop = FALSE]
    sigma <- stats::sd(as.vector(t(apply(Cp, 1, diff))))
    zeta  <- ((n_tr * length(post))^(1 / 4)) * sigma
    A  <- t(Cp)
    w  <- simplex_ridge(sweep(A, 2, colMeans(A)), x[pre] - mean(x[pre]),
                        zeta^2 * length(pre))
    bp <- rowMeans(C[, post, drop = FALSE])
    l  <- simplex_ridge(sweep(Cp, 2, colMeans(Cp)), bp - mean(bp),
                        (ZETA_LAMBDA_MULT * sigma)^2 * nrow(C))
    gap <- x - as.numeric(crossprod(C, w))
    list(effect = gap - sum(l * gap[pre]), w = w, l = l)
  }

  # Sequential synthetic DiD on cohort aggregates (Algorithm 1 of the paper):
  # horizon first, then cohort; each estimated effect is removed from its cell.
  seq_sdid <- function(Y, a, share, years, eta2, k_max = NULL) {
    G   <- sum(is.finite(a))
    tau <- matrix(NA_real_, G, length(years))
    if (is.null(k_max)) k_max <- max(years) - min(a[is.finite(a)])
    for (k in 0:k_max) {
      for (g in seq_len(G)) {
        tcol <- match(a[g] + k, years)
        if (is.na(tcol)) next
        pre  <- which(years < a[g] + k)
        ctrl <- which(a > a[g])
        if (is.infinite(eta2)) {
          w <- share[ctrl] / sum(share[ctrl])
          l <- rep(1 / length(pre), length(pre))
        } else {
          w <- eq_ridge(cbind(t(Y[ctrl, pre, drop = FALSE]), 1), Y[g, pre],
                        c(eta2 / share[ctrl], 0))
          l <- eq_ridge(cbind(Y[ctrl, pre, drop = FALSE], 1), Y[ctrl, tcol],
                        c(rep(eta2, length(pre)), 0))
        }
        gap_t   <- Y[g, tcol] - sum(w * Y[ctrl, tcol])
        gap_pre <- Y[g, pre] - as.numeric(crossprod(Y[ctrl, pre, drop = FALSE], w))
        tau[g, tcol] <- gap_t - sum(l * gap_pre)
        Y[g, tcol]   <- Y[g, tcol] - tau[g, tcol]
      }
    }
    tau
  }

  # Partially pooled synthetic control with unit intercepts, cohort level.
  # Block coordinate descent; every block is an exact simplex problem.
  ppscm <- function(X, C, a, cells, years, nu) {
    G <- nrow(X); S <- nrow(C)
    pre  <- lapply(a, function(g) rev(which(years < g)))      # lag 1 first
    L    <- lengths(pre); Lmax <- max(L)
    xs   <- lapply(seq_len(G), function(j) X[j, pre[[j]]] - mean(X[j, pre[[j]]]))
    As   <- lapply(seq_len(G), function(j) {
      Cj <- C[, pre[[j]], drop = FALSE]
      t(Cj - rowMeans(Cj))
    })
    md  <- vapply(As, function(A) mean(diag(crossprod(A))), numeric(1))
    Gam <- lapply(seq_len(G), function(j) simplex_ridge(As[[j]], xs[[j]], PPSCM_RIDGE * md[j]))
    U   <- matrix(0, G, Lmax)
    for (l in seq_len(Lmax)) {
      has <- L >= l
      U[has, l] <- cells[has] / sum(cells[has])
    }
    resid <- function(j, gam) {
      r <- rep(0, Lmax); r[seq_len(L[j])] <- xs[[j]] - as.numeric(As[[j]] %*% gam); r
    }
    R <- t(vapply(seq_len(G), function(j) resid(j, Gam[[j]]), numeric(Lmax)))
    q_sep  <- function(R) mean(rowSums(R^2) / L)
    q_pool <- function(R) mean(colSums(U * R)^2)
    qs0 <- q_sep(R); qp0 <- q_pool(R)
    if (nu > 0) {
      cs <- (1 - nu) / qs0; cp <- nu / qp0
      obj <- function(R) cs * q_sep(R) + cp * q_pool(R)
      last <- obj(R)
      for (it in seq_len(PPSCM_SWEEPS)) {
        for (j in seq_len(G)) {
          lj <- seq_len(L[j])
          p_minus <- colSums(U * R)[lj] - U[j, lj] * R[j, lj]
          s1 <- sqrt(cs / (G * L[j])); s2 <- sqrt(cp / Lmax)
          A  <- rbind(s1 * As[[j]], s2 * U[j, lj] * As[[j]])
          b  <- c(s1 * xs[[j]], s2 * (p_minus + U[j, lj] * xs[[j]]))
          Gam[[j]] <- simplex_ridge(A, b, PPSCM_RIDGE * md[j] / (G * L[j] * qs0))
          R[j, ]   <- resid(j, Gam[[j]])
        }
        now <- obj(R)
        if (last - now < PPSCM_TOL * max(1, last)) break
        last <- now
      }
    }
    eff <- t(vapply(seq_len(G), function(j) {
      xc <- X[j, ] - mean(X[j, pre[[j]]])
      Cc <- C - rowMeans(C[, pre[[j]], drop = FALSE])
      xc - as.numeric(crossprod(Cc, Gam[[j]]))
    }, numeric(ncol(X))))
    list(effect = eff, q_sep = q_sep(R), q_pool = q_pool(R), q_sep0 = qs0, q_pool0 = qp0)
  }
}

#################################
### the sample ##################
#################################
{
  cat("=== Pooled estimators on a common control pool: settlement growth ===\n")
  t1 <- proc.time()

  baseline   <- papanel_settlement_growth_baseline_sample()
  fit_pa_ids <- baseline$pa_uid[baseline$baseline_settled]
  d <- load_papanel_sample(
    "settlement", year_min = NULL, year_end = NULL,
    min_pa_cells = NA_integer_, min_donors = NA_integer_,
    access_q = NA_integer_, access_nq = 3L,
    pa_ids = fit_pa_ids, pa_ids_label = PA_SETTLEMENT_BASELINE_LABEL, ref = -1L
  )
  d <- d[order(d$pa_uid, d$unit_id, d$year), c("pa_uid", "unit_id", "arm", "year", "y", "n_obs")]
  yrs_stock <- sort(unique(d$year)); ny <- length(yrs_stock)
  if (nrow(d) %% ny != 0L || !identical(d$year, rep(yrs_stock, times = nrow(d) %/% ny))) {
    stop("The settlement sample is not rectangular in (unit, year).")
  }
  first <- seq(1L, nrow(d), by = ny)
  unit  <- data.frame(pa_uid = d$pa_uid[first], unit_id = d$unit_id[first],
                      arm = d$arm[first], cells = d$n_obs[first])
  S <- matrix(d$y, nrow = ny)
  rm(d); invisible(gc())
  unit$base85 <- S[1L, ] / unit$cells
  FL <- t(diff(S))                       # units x 30 flow years, unit totals
  rm(S); invisible(gc())
  years <- yrs_stock[-1L]

  # PA attributes ride on the PA and on its donors.
  pa <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "gid_0", "biome_raster",
                                      "stratum_id", "cohort", "n_cells",
                                      "sd_pre", "nrmse_ascm")) %>%
    filter(arm == 1L) %>% distinct(pair_id, .keep_all = TRUE)
  m <- match(unit$pa_uid, pa$pair_id)
  keep <- !is.na(m)
  unit <- cbind(unit[keep, ], pa[m[keep], c("gid_0", "biome_raster", "stratum_id",
                                           "cohort", "n_cells", "sd_pre", "nrmse_ascm")])
  FL <- FL[keep, , drop = FALSE]
  if (any(unit$cells[unit$arm == 1L] != unit$n_cells[unit$arm == 1L])) {
    stop("PA cell counts disagree between the PA panel and the pair panel.")
  }
  unit$main <- unit$sd_pre > 0 & unit$nrmse_ascm <= 1

  # Never-treated groups for the sequential estimator: unsettled in 1985, then
  # quartiles of the 1985 stock per cell among the settled donors.
  don <- unit$arm == 0L
  qb  <- stats::quantile(unit$base85[don & unit$base85 > 0], c(0.25, 0.5, 0.75))
  unit$ntgrp <- ifelse(unit$base85 <= 0, 1L, 2L + findInterval(unit$base85, qb))

  # Noise level for the sequential estimator's penalty: residual variance of a
  # unit-and-year fixed-effects fit on the per-cell flow, weighted by cells.
  Yc  <- FL / unit$cells
  Yc  <- Yc - rowMeans(Yc)
  cm  <- colSums(Yc * unit$cells) / sum(unit$cells)
  sig2 <- sum(sweep(Yc, 2, cm)^2 * unit$cells) / sum(unit$cells) / ncol(Yc)
  rm(Yc); invisible(gc())
  ETA2 <- sig2 / nrow(unit)^0.9

  cat(sprintf("  %s PAs (%s in the main sample), %s donors, flow %d-%d, %s strata (%s)\n",
              fmt_n(sum(unit$arm == 1L)), fmt_n(sum(unit$arm == 1L & unit$main)),
              fmt_n(sum(don)), min(years), max(years),
              fmt_n(n_distinct(unit$stratum_id)), elapsed_min(t1)))
  cat(sprintf("  sequential penalty: sigma^2 = %.4g, n = %s, eta^2 = %.4g\n",
              sig2, fmt_n(nrow(unit)), ETA2))
}

#################################
### aggregation #################
#################################
{
  # Everything below works on sums that nest within country, so a country-level
  # bootstrap weight reweights rows of these tables and nothing is re-read.
  build_tables <- function(sel) {
    u  <- unit[sel, ]; F <- FL[sel, , drop = FALSE]
    tr <- u$arm == 1L
    kt <- paste(u$cohort[tr], u$stratum_id[tr], sep = "|")
    kc <- paste(u$stratum_id[!tr], u$ntgrp[!tr], sep = "|")
    Tsum <- rowsum(F[tr, , drop = FALSE], kt); Tn <- rowsum(u$cells[tr], kt)[, 1]
    Csum <- rowsum(F[!tr, , drop = FALSE], kc); Cn <- rowsum(u$cells[!tr], kc)[, 1]
    tk <- do.call(rbind, strsplit(rownames(Tsum), "|", fixed = TRUE))
    ck <- do.call(rbind, strsplit(rownames(Csum), "|", fixed = TRUE))
    smap <- u[!duplicated(u$stratum_id), c("stratum_id", "gid_0", "biome_raster")]
    list(Tsum = Tsum, Tn = Tn, t_cohort = as.integer(tk[, 1]), t_stratum = tk[, 2],
         Csum = Csum, Cn = Cn, c_stratum = ck[, 1], c_grp = as.integer(ck[, 2]),
         smap = smap, n_pa = tapply(u$pa_uid[tr], u$cohort[tr], length))
  }

  aggregate_tables <- function(tb, xi = NULL) {
    cty_t <- tb$smap$gid_0[match(tb$t_stratum, tb$smap$stratum_id)]
    cty_c <- tb$smap$gid_0[match(tb$c_stratum, tb$smap$stratum_id)]
    wt <- if (is.null(xi)) rep(1, length(cty_t)) else xi[cty_t]
    wc <- if (is.null(xi)) rep(1, length(cty_c)) else xi[cty_c]
    cohorts <- sort(unique(tb$t_cohort)); strata <- sort(unique(tb$c_stratum))
    # treated cohorts
    Ts <- rowsum(tb$Tsum * wt, tb$t_cohort); Tc <- rowsum(tb$Tn * wt, tb$t_cohort)[, 1]
    X  <- Ts[as.character(cohorts), , drop = FALSE] / Tc[as.character(cohorts)]
    # cohort-by-stratum cell shares
    W <- matrix(0, length(cohorts), length(strata), dimnames = list(cohorts, strata))
    W[cbind(match(tb$t_cohort, cohorts), match(tb$t_stratum, strata))] <- tb$Tn * wt
    W <- W / rowSums(W)
    # control strata
    Cs <- rowsum(tb$Csum * wc, tb$c_stratum); Cc <- rowsum(tb$Cn * wc, tb$c_stratum)[, 1]
    C  <- Cs[strata, , drop = FALSE] / Cc[strata]
    # never-treated groups
    Ns <- rowsum(tb$Csum * wc, tb$c_grp); Nc <- rowsum(tb$Cn * wc, tb$c_grp)[, 1]
    list(cohorts = cohorts, strata = strata, X = X, x_cells = Tc[as.character(cohorts)],
         W = W, C = C, c_cells = Cc[strata], N = Ns / Nc, n_cells = Nc,
         smap = tb$smap[match(strata, tb$smap$stratum_id), ])
  }
}

#################################
### all estimators ##############
#################################
{
  # Returns one cohort-by-year matrix of effects per estimator, in m2 per cell.
  estimate_all <- function(ag, n_pa, with_ppscm = PPSCM_NU, diagnostics = FALSE) {
    G <- length(ag$cohorts); Tn <- length(years)
    out <- list(); diag <- list()
    pre_of  <- lapply(ag$cohorts, function(g) which(years < g))
    post_of <- lapply(ag$cohorts, function(g) which(years >= g))
    demean_pre <- function(M) t(vapply(seq_len(G), function(j) M[j, ] - mean(M[j, pre_of[[j]]]), numeric(Tn)))

    ### fixed effects estimated on untreated land only ###
    cd <- data.frame(stratum = rep(ag$strata, times = Tn),
                     gid_0 = rep(ag$smap$gid_0, times = Tn),
                     biome = rep(ag$smap$biome_raster, times = Tn),
                     year = rep(years, each = length(ag$strata)),
                     y = as.vector(ag$C), w = rep(ag$c_cells, times = Tn))
    # fixef.rm = "none": a country with one stratum is a singleton in its
    # country-year cells and must stay, with its own path as its fixed effect.
    fe  <- feols(y ~ 1 | stratum + gid_0^year + biome^year, data = cd, weights = ~w,
                 fixef.rm = "none", notes = FALSE, warn = FALSE)
    FE  <- matrix(fitted(fe), nrow = length(ag$strata))
    if (length(fitted(fe)) != nrow(cd)) stop("The fixed-effects fit dropped control rows.")
    FE  <- FE - rowMeans(FE)                # year-varying part; levels stay with the unit
    Cres <- ag$C - FE

    out$did_fe      <- demean_pre(ag$X - ag$W %*% FE)
    out$did_stratum <- demean_pre(ag$X - ag$W %*% ag$C)

    ### cohort-wise synthetic DiD ###
    Xres <- ag$X - ag$W %*% FE
    sd_raw <- lapply(seq_len(G), function(j) sdid_block(ag$X[j, ], ag$C, pre_of[[j]], post_of[[j]], n_pa[j]))
    sd_fe  <- lapply(seq_len(G), function(j) sdid_block(Xres[j, ], Cres, pre_of[[j]], post_of[[j]], n_pa[j]))
    out$sdid_raw <- t(vapply(sd_raw, function(z) z$effect, numeric(Tn)))
    out$sdid_fe  <- t(vapply(sd_fe,  function(z) z$effect, numeric(Tn)))

    ### sequential synthetic DiD ###
    Yagg  <- rbind(ag$X, ag$N)
    a     <- c(ag$cohorts, rep(Inf, nrow(ag$N)))
    share <- c(ag$x_cells, ag$n_cells); share <- share / sum(share)
    for (nm in c("seq_sdid", "seq_did")) {
      e2  <- if (nm == "seq_sdid") ETA2 else Inf
      tau <- seq_sdid(Yagg, a, share, years, e2)
      plc <- seq_sdid(Yagg, c(ag$cohorts - SEQ_PLACEBO_P, rep(Inf, nrow(ag$N))),
                      share, years, e2, k_max = SEQ_PLACEBO_P - 1L)
      tau[is.na(tau)] <- plc[is.na(tau)]
      out[[nm]] <- tau
    }

    ### partially pooled synthetic control ###
    for (nu in with_ppscm) {
      pp <- ppscm(ag$X, ag$C, ag$cohorts, ag$x_cells, years, nu)
      out[[sprintf("ppscm_nu%s", nu)]] <- pp$effect
      diag[[sprintf("ppscm_nu%s", nu)]] <- pp[c("q_sep", "q_pool", "q_sep0", "q_pool0")]
    }
    if (diagnostics) {
      diag$sdid_raw_eff_units <- vapply(sd_raw, function(z) 1 / sum(z$w^2), numeric(1))
      diag$sdid_fe_eff_units  <- vapply(sd_fe,  function(z) 1 / sum(z$w^2), numeric(1))
      diag$sdid_raw_eff_years <- vapply(sd_raw, function(z) 1 / sum(z$l^2), numeric(1))
      attr(out, "diag") <- diag
    }
    out
  }

  # Totals in km2 and the event-time path in km2 per event year.
  summarise_effects <- function(eff, ag) {
    G <- length(ag$cohorts)
    K <- outer(seq_len(G), seq_along(years), function(j, t) years[t] - ag$cohorts[j])
    tot <- eff * ag$x_cells / 1e6
    post <- K >= 0
    ev_k <- K_WIN[1L]:K_WIN[2L]
    c(total = sum(tot[post], na.rm = TRUE),
      total_to_2012 = sum(tot[post & matrix(years < ANCHOR_FIRST, G, length(years), byrow = TRUE)], na.rm = TRUE),
      stats::setNames(vapply(ev_k, function(k) {
        v <- tot[K == k]; if (all(is.na(v))) NA_real_ else sum(v, na.rm = TRUE)
      }, numeric(1)), paste0("k", ev_k)))
  }
}

#################################
### run #########################
#################################
{
  RNGkind("L'Ecuyer-CMRG")
  set.seed(SEED)
  ascm <- read_fst(IN_ASCM, columns = c("pa_uid", "k", "year", "gap_ascm"))
  results <- list(); events <- list()

  for (smp in c("main", "universe")) {
    t2  <- proc.time()
    sel <- if (smp == "main") unit$main else rep(TRUE, nrow(unit))
    tb  <- build_tables(sel)
    ag  <- aggregate_tables(tb)
    n_pa <- as.integer(tb$n_pa[as.character(ag$cohorts)])
    est <- estimate_all(ag, n_pa, diagnostics = TRUE)
    dg  <- attr(est, "diag")
    pt  <- vapply(est, summarise_effects, numeric(2L + diff(K_WIN) + 1L), ag = ag)

    cat(sprintf("\n=== Sample: %s | %s PAs, %s strata, %s cohorts (%s) ===\n", smp,
                fmt_n(sum(n_pa)), fmt_n(length(ag$strata)), length(ag$cohorts), elapsed_min(t2)))
    cat(sprintf("  cohort SDID: median effective control strata %.1f (raw) / %.1f (after fixed effects) of %d; median effective pre-years %.1f\n",
                stats::median(dg$sdid_raw_eff_units), stats::median(dg$sdid_fe_eff_units),
                length(ag$strata), stats::median(dg$sdid_raw_eff_years)))
    for (nu in PPSCM_NU) {
      q <- dg[[sprintf("ppscm_nu%s", nu)]]
      cat(sprintf("  partially pooled, nu = %s: separate imbalance %.3g (%.3g at nu = 0), pooled imbalance %.3g (%.3g at nu = 0)\n",
                  nu, q$q_sep, q$q_sep0, q$q_pool, q$q_pool0))
    }

    ### country-level Bayesian bootstrap, main sample only ###
    se <- stats::setNames(rep(NA_real_, ncol(pt)), colnames(pt)); se12 <- se
    if (smp == "main" && BOOT > 1L) {
      t3 <- proc.time()
      ctys <- sort(unique(tb$smap$gid_0))
      one <- function(b) {
        xi  <- stats::setNames(stats::rexp(length(ctys)), ctys)
        agb <- aggregate_tables(tb, xi)
        eb  <- estimate_all(agb, n_pa, with_ppscm = 0.5)
        vapply(eb, function(e) summarise_effects(e, agb)[c("total", "total_to_2012")], numeric(2))
      }
      bt <- mclapply(seq_len(BOOT), one, mc.cores = CORES, mc.set.seed = TRUE)
      bad <- vapply(bt, function(x) inherits(x, "try-error") || is.null(x), logical(1))
      if (any(bad)) stop(sprintf("%d bootstrap replicates failed. First: %s", sum(bad), as.character(bt[[which(bad)[1L]]])))
      arr <- simplify2array(bt)
      se[dimnames(arr)[[2]]]   <- apply(arr["total", , ], 1, stats::sd)
      se12[dimnames(arr)[[2]]] <- apply(arr["total_to_2012", , ], 1, stats::sd)
      cat(sprintf("  bootstrap: %d country-weight replicates (%s)\n", BOOT, elapsed_min(t3)))
    }

    ### the PA-specific estimator on the same PAs, same units ###
    ids <- unit$pa_uid[sel & unit$arm == 1L]
    a   <- ascm[ascm$pa_uid %in% ids, ]
    ascm_row <- c(total = sum(a$gap_ascm[a$k >= 0]) / 1e6,
                  total_to_2012 = sum(a$gap_ascm[a$k >= 0 & a$year < ANCHOR_FIRST]) / 1e6)
    ascm_ev  <- tapply(a$gap_ascm, a$k, sum)[as.character(K_WIN[1L]:K_WIN[2L])] / 1e6

    post_py <- sum(a$k >= 0)
    res <- data.frame(
      sample = smp, estimator = c("ascm_per_pa", colnames(pt)),
      n_pa = sum(n_pa), n_strata = length(ag$strata),
      total_km2 = c(ascm_row["total"], pt["total", ]),
      total_se_km2 = c(NA_real_, se),
      total_to_2012_km2 = c(ascm_row["total_to_2012"], pt["total_to_2012", ]),
      total_to_2012_se_km2 = c(NA_real_, se12),
      row.names = NULL
    )
    res$total_ci_low_km2  <- res$total_km2 - CI_MULTIPLIER * res$total_se_km2
    res$total_ci_high_km2 <- res$total_km2 + CI_MULTIPLIER * res$total_se_km2
    res$mean_post_m2_per_pa_year <- res$total_km2 * 1e6 / post_py
    ev <- rbind(ascm_per_pa = ascm_ev, t(pt[-(1:2), , drop = FALSE]))
    pre_cols <- which((K_WIN[1L]:K_WIN[2L]) < 0 & (K_WIN[1L]:K_WIN[2L]) >= -10)
    res$pre_mean_km2 <- rowMeans(ev[, pre_cols, drop = FALSE], na.rm = TRUE)
    res$pre_rms_km2  <- sqrt(rowMeans(ev[, pre_cols, drop = FALSE]^2, na.rm = TRUE))
    results[[smp]] <- res
    events[[smp]]  <- data.frame(sample = smp, estimator = rep(rownames(ev), times = ncol(ev)),
                                 k = rep(K_WIN[1L]:K_WIN[2L], each = nrow(ev)),
                                 km2 = as.vector(ev))
    show <- res; num <- vapply(show, is.numeric, logical(1))
    show[num] <- lapply(show[num], function(z) signif(z, 4))
    write.table(show, sep = "\t", row.names = FALSE, quote = FALSE)
  }

  res_all <- bind_rows(results); ev_all <- bind_rows(events)
  write.csv(res_all, OUT_CSV, row.names = FALSE)
  write.csv(ev_all, OUT_EVENT, row.names = FALSE)
}

#################################
### reference check and figure ##
#################################
{
  # One cohort of the raw cohort-wise synthetic DiD against the reference package.
  if (requireNamespace("synthdid", quietly = TRUE)) {
    tb <- build_tables(unit$main); ag <- aggregate_tables(tb)
    j  <- which(ag$cohorts == 2008L)
    pre <- which(years < 2008L); post <- which(years >= 2008L)
    mine <- mean(sdid_block(ag$X[j, ], ag$C, pre, post, 1)$effect[post])
    ref  <- as.numeric(synthdid::synthdid_estimate(rbind(ag$C, ag$X[j, ])[, c(pre, post)],
                                                   N0 = nrow(ag$C), T0 = length(pre)))
    Yref <- rbind(ag$C, ag$X[j, ])[, c(pre, post)]
    nl   <- stats::sd(apply(Yref[seq_len(nrow(ag$C)), seq_along(pre)], 1, diff))
    ref_exact <- as.numeric(synthdid::synthdid_estimate(Yref, N0 = nrow(ag$C), T0 = length(pre),
                                                        sparsify = NULL, min.decrease = 1e-12 * nl,
                                                        max.iter = 2e5))
    cat(sprintf("\n  reference check, cohort 2008, one treated aggregate (m2 per cell-year): this script %.4f | synthdid, run to convergence without sparsification %.4f | synthdid defaults %.4f\n",
                mine, ref_exact, ref))
  }

  labs_est <- c(ascm_per_pa = "PA-specific augmented SC (current)",
                did_fe = "DiD, country x year + biome x year",
                sdid_raw = "Cohort synthetic DiD",
                sdid_fe = "Cohort synthetic DiD + fixed effects",
                seq_sdid = "Sequential synthetic DiD",
                ppscm_nu0.5 = "Partially pooled SC (nu = 0.5)")
  pd <- ev_all[ev_all$sample == "main" & ev_all$estimator %in% names(labs_est), ]
  pd$estimator <- factor(labs_est[pd$estimator], levels = labs_est)
  p <- ggplot(pd[!is.na(pd$km2), ], aes(x = k, y = km2, colour = estimator, shape = estimator)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_vline(xintercept = -0.5, colour = "grey60") +
    geom_line(linewidth = 0.45) + geom_point(size = 1.4) +
    scale_colour_manual(values = c("black", "#999999", "#D55E00", "#E69F00", "#0072B2", "#009E73")) +
    labs(x = "Years relative to designation",
         y = expression(paste("Summed treated-minus-counterfactual difference (km"^2, " per event year)")),
         colour = NULL, shape = NULL) +
    guides(colour = guide_legend(ncol = 2), shape = guide_legend(ncol = 2)) +
    theme_bw(base_size = 9) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
  ggsave(OUT_FIG, p, width = 6.8, height = 4.6, device = cairo_pdf)

  cat(sprintf("\n  Wrote %s, %s\n  Wrote %s\n", OUT_CSV, OUT_EVENT, OUT_FIG))
  cat(sprintf("\n=== Pooled estimators complete (%s) ===\n", elapsed_min(t_start)))
}
