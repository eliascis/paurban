####################################################################
### paurban.analysis.papanel.scm.settlement.growth.donors.fig.R ####
### ONE PA's pseudo-PA donor pool, mapped and shaded by SCM weight #
####################################################################
#
# Purpose: The methods exhibit for the PA-level synthetic control's geometry.
#          Takes ONE protected area, refits it on the settlement FLOW to recover
#          the per-donor weight vector -- which the fitting script computes and
#          then discards -- and maps the PA together with every pseudo-PA drawn
#          for it, shaded by the weight each received. Country and biome
#          boundaries are drawn because the tier-1 draw is confined to their
#          intersection, so they ARE the sampling frame rather than decoration.
#
#          THE WEIGHTS ARE NOT STORED ANYWHERE, so this script refits. That is
#          safe because a gap is a per-PA object -- every fit is against that
#          PA's own donors with lambda_a cross-validated inside it -- and it is
#          PROVEN safe here rather than argued: the refit must reproduce the gap
#          pseudopanel's own gap_ascm / gap_scm for this PA, and its embedded
#          eff_donors_fit / w_max, or the script halts. Nothing else can establish
#          that the drawn weights are the ones behind the published curve.
#
# Input:   data/store/paurban.data.papanel.parquet   (via load_papanel_sample)
#          data/store/paurban.data.padonors.rds      (the cell geometry)
#          data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#          <pathreat>/data/external/Biomes/biome_moll.shp
#          <pathreat>/data/store/pathreat.data.countries.gpkg
#
# Output:  pub/figures/fig.papanel.scm.settlement.growth.donors.pdf
#          pub/figures/fig.papanel.scm.settlement.growth.donors.clip.pdf
#          results/paurban.analysis.papanel.scm.settlement.growth.donors.csv

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(sf)
  library(quadprog)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  # THE PA. Fixed rather than screened at run time so the exhibit is
  # reproducible. Chosen on four criteria that pull against each other:
  #
  #  - a pre-fit good enough that the weights mean something (nrmse_ascm 0.009,
  #    and a weight vector concentrated enough to show a gradient rather than a
  #    uniform wash: eff_donors 6.7 of 100);
  #  - DONOR OVERLAP low enough to read. Centres need only be DONOR_SEP_CELLS
  #    apart, and 100 donors of n_cells each demand 100*n_cells of eligible land
  #    inside the pool's own span, so overlap is the NORM: the median candidate
  #    shares 37.6% of its donor cells and the worst 91%. This PA shares 15.9%;
  #  - footprints still legible at full extent. These two are mechanically
  #    linked -- a footprint is sqrt(n_cells) across, so its share of the span
  #    fixes the areal packing at that share squared. Wanting bigger footprints
  #    IS wanting more overlap. Here 1,229 cells over a 1,246 km span is 2.8%;
  #  - a country small enough that its border and a biome boundary actually fall
  #    inside the window. The draw is over the whole country x biome stratum, so
  #    a pool in the interior of a large country shows no line at all, and the
  #    two layers that make this exhibit a methods figure would be invisible.
  #
  # Also single-stratum and single-country (n_strata == n_countries == 1), and
  # NOT one of BIG_COUNTRY_RAST -- there the stratum is subdivided by admin1, so
  # the country x biome region drawn below would badly overstate the true frame.
  PICK_PA_UID <- 12685L

  # --- copied from paurban.analysis.papanel.scm.settlement.growth.R ---
  # RETYPED, NOT SOURCED. That script is a fitting run, not a library: sourcing
  # it would refit the baseline-settled PA population to draw one map. Every constant below must track
  # it, and the reproduction gate at the end is what catches it if one drifts.
  SEED         <- 20260728L
  REF          <- -1L
  MIN_PA_CELLS <- NA_integer_
  MIN_DONORS   <- NA_integer_
  ACCESS_Q     <- NA_integer_
  ACCESS_NQ    <- 3L
  YEAR_MIN     <- NULL
  YEAR_END     <- NULL
  LAMBDA_W     <- 0.003
  LAMBDA_A     <- c(0.001, 0.01, 0.05, 0.1, 0.5, 1, 5)
  LAM_HOLD     <- 2L
  LAM_FLOOR    <- 1e-8
  MIN_T0       <- 6L

  # Main reporting-sample gate. Unlike the estimator constants above, these
  # govern only whether the illustrated fitted PA belongs to the reported set.
  REQUIRE_PRE_VAR <- TRUE
  MAX_NRMSE       <- 1

  # The reproduction gate. Both estimators are deterministic given the sample,
  # so this is float noise over a ~30-year path, not a tolerance to be widened.
  GAP_TOL <- 1e-9

  # --- figure ---
  # 15 cm, not more: LaTeX reports "Float too large for page" at 19.
  FIG_HEIGHT_CM <- 15
  # Wrap widths in characters, set against the 17 cm text block at the sizes
  # used below. Both blocks are wrapped programmatically rather than by hand --
  # a hand-placed newline silently overflows the page the next time the text or
  # a formatted number changes length, which is how the first draft ran off it.
  SUB_WRAP <- 112L
  CAP_WRAP <- 106L
  # Okabe-Ito. The PA takes vermillion because it is the one unit that is not a
  # donor; the weight ramp runs to blue, the remaining unused slot.
  PA_FILL     <- "#D55E00"
  PA_LINE     <- "#7A3200"
  W_LOW       <- "#F2F2F2"
  W_HIGH      <- "#0072B2"
  DONOR_LINE  <- "grey45"
  REGION_FILL <- "#FAF6EC"
  COUNTRY_COL <- "grey20"
  BIOME_COL   <- "#7B6D8D"
  MARGIN_KM   <- 25          # padding around the drawn units

  paths$pascmg_panel <- file.path(
    paths$store_dir, "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  paths$pscmg_donor_fig <- file.path(
    paths$figures_dir, "fig.papanel.scm.settlement.growth.donors.pdf")
  paths$pscmg_donor_clip_fig <- file.path(
    paths$figures_dir, "fig.papanel.scm.settlement.growth.donors.clip.pdf")
  paths$pscmg_donor_csv <- file.path(
    "results", "paurban.analysis.papanel.scm.settlement.growth.donors.csv")

  # The two boundary vectors live in the sister project and are already on the
  # project's own Mollweide, so nothing here is ever reprojected. Reached
  # through pathreat_root, which the config already names.
  paths$biome_vec   <- file.path(pathreat_root,
                                 "data/external/Biomes/biome_moll.shp")
  paths$country_vec <- file.path(pathreat_root,
                                 "data/store/pathreat.data.countries.gpkg")

  dir.create(paths$figures_dir, recursive = TRUE, showWarnings = FALSE)

  cat("=== PA-level SCM donor pool: map of one PA ===\n")
  cat(sprintf("  PA: pa_uid %d | gate: |dgap| <= %.0e\n", PICK_PA_UID, GAP_TOL))
}

#################################
### the estimator ###############
#################################
# VERBATIM from paurban.analysis.papanel.scm.settlement.growth.R:203-291. Copied
# rather than factored out of it: that script is verified and has live outputs,
# and a shared helper would put this exhibit in the path of the estimates.
{
  # THE QP IS SCALED BY md. Exact rather than a tolerance workaround: the
  # objective is homogeneous of degree 2 in the outcome and the constraint set
  # carries no outcome, so dividing Dmat and dvec by a positive constant leaves
  # argmin w unchanged. Without it solve.QP fails on ~15% of PAs.
  scm_weights <- function(Y1, Y0, lam) {
    J  <- ncol(Y0)
    G0 <- crossprod(Y0)
    md <- mean(diag(G0))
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
    g <- as.numeric(G %*% w - b)
    list(w = w, qp_gap = sum(g * w) - min(g), degenerate = FALSE)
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

  fit_unit <- function(y, Dall, pre, post) {
    Y1_pre <- y[pre]
    Y0_pre <- Dall[pre, , drop = FALSE]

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

    list(w = w, qp_gap = fit$qp_gap, lam_a = lam_a,
         gap_scm = y - cf_scm, gap_asc = y - cf_asc)
  }
}

#################################
### sample and the flow #########
#################################
# The baseline helper defines the producer's PA universe. Once the illustrated
# PA is asserted to belong to it, the reader can prune directly to that PA.
{
  cat("\n=== Sample ===\n")
  set.seed(SEED)

  baseline <- papanel_settlement_growth_baseline_sample()
  if (!PICK_PA_UID %in% baseline$pa_uid[baseline$baseline_settled]) {
    stop("The donor-map PA fails the positive-settlement rule in 2000.")
  }
  d <- load_papanel_sample(
    "settlement",
    year_min     = YEAR_MIN,
    year_end     = YEAR_END,
    min_pa_cells = MIN_PA_CELLS,
    min_donors   = MIN_DONORS,
    access_q     = ACCESS_Q,
    access_nq    = ACCESS_NQ,
    pa_ids       = PICK_PA_UID,
    pa_ids_label = PA_SETTLEMENT_BASELINE_LABEL,
    ref          = REF
  )
  RS <- attr(d, "restrictions")

  d <- d[order(d$pa_uid, d$unit_id, d$year), ]

  ### the flow ###
  # Rectangularity first: the differencing below is a matrix operation that
  # assumes every unit contributes the same year vector in the same order.
  yrs <- sort(unique(d$year))
  ny  <- length(yrs)
  if (nrow(d) %% ny != 0L ||
      !identical(d$year, rep(yrs, times = nrow(d) %/% ny))) {
    stop("The settlement sample is not rectangular in (unit, year); the flow ",
         "cannot be differenced as a matrix.")
  }
  nu <- nrow(d) %/% ny

  # n_obs must be time-invariant within a unit: that is what makes differencing
  # y directly EXACT rather than approximate.
  if (!identical(d$n_obs, rep(d$n_obs[seq(1L, nrow(d), by = ny)], each = ny))) {
    stop("n_obs is time-varying within a unit, so differencing y is no longer ",
         "exact. Difference s and divide by n_obs instead.")
  }

  y_flow <- rbind(NA_real_, diff(matrix(d$y, nrow = ny, ncol = nu)))
  s_flow <- rbind(NA_real_, diff(matrix(d$s, nrow = ny, ncol = nu)))
  d$y <- as.vector(y_flow)
  d$s <- as.vector(s_flow)

  drop <- is.na(d$y)
  if (!all(d$year[drop] == yrs[1L]) || sum(drop) != nu) {
    stop("The flow is undefined somewhere other than the opening year.")
  }
  d <- d[!drop, ]

  cat(sprintf("  flow derived: %d-%d, %s rows over %s units\n",
              min(d$year), max(d$year), fmt_n(nrow(d)), fmt_n(nu)))

  if (!PICK_PA_UID %in% d$pa_uid) {
    stop(sprintf(paste0("pa_uid %d is not in this sample. It is either outside ",
                        "the cohort window or below MIN_PA_CELLS / MIN_DONORS."),
                 PICK_PA_UID))
  }
  di <- d[d$pa_uid == PICK_PA_UID, ]
  rm(d, y_flow, s_flow); invisible(gc())
}

#################################
### the fit #####################
#################################
# The donor-matrix block, verbatim from the fitting script's fit_one_pa().
{
  cat("\n=== Refit ===\n")

  yrs  <- sort(unique(di$year))
  us   <- unique(di$unit_id)
  ny   <- length(yrs); nu <- length(us)
  if (nu < 2L || !identical(di$year, rep(yrs, times = nu))) {
    stop("The PA's slice is not rectangular in (unit, year).")
  }

  M   <- matrix(di$y, nrow = ny, ncol = nu)
  arm <- di$arm[match(us, di$unit_id)]
  tr  <- which(arm == 1L)
  if (length(tr) != 1L) stop("Expected exactly one treated arm.")

  kk   <- di$k[di$unit_id == us[tr]][order(di$year[di$unit_id == us[tr]])]
  pre  <- which(kk < 0L)
  post <- which(kk >= 0L)
  if (length(pre) < MIN_T0 || length(post) < 1L) {
    stop("The PA has too few pre- or post-treatment periods to fit.")
  }

  Dall <- M[, -tr, drop = FALSE]
  if (anyNA(Dall) || anyNA(M[, tr])) stop("NA in the outcome matrix.")

  f <- fit_unit(M[, tr], Dall, pre, post)
  w <- f$w

  # Donor identity. After dropping the treated column, column j of Dall is
  # us[-tr][j]; unit_id inverts to donor_idx because papanel.R builds it as
  # pa_uid * 101 + donor_idx and asserts that.
  donor_unit <- us[-tr]
  donor_idx  <- donor_unit - PICK_PA_UID * 101L
  if (any(donor_idx < 1L) || anyDuplicated(donor_idx)) {
    stop("unit_id does not invert to a clean donor_idx on this PA.")
  }

  des <- di$pa_year_designated[1L]
  cat(sprintf("  designated %d | %d pre + %d post years | %d donors\n",
              des, length(pre), length(post), length(w)))
  cat(sprintf("  lambda_a = %g | qp_gap = %.2e | eff_donors = %.2f | w_max = %.3f\n",
              f$lam_a, f$qp_gap, 1 / sum(w^2), max(w)))
}

#################################
### the reproduction gate #######
#################################
# THE ONE CHECK THAT MAKES THE REFIT EVIDENCE RATHER THAN A SECOND OPINION.
# Both gap paths and both weight-derived scalars must match what the fitting run
# wrote. A drifted constant, a different sample rule or a mis-sorted donor
# matrix all fail here, and every one of them would otherwise draw a plausible
# map of the wrong weights.
{
  cat("\n=== Gate: reproduce the stored fit ===\n")

  if (!file.exists(paths$pascmg_panel)) {
    stop("Settlement-growth pseudopanel not found: ", paths$pascmg_panel,
         "\n  Run code/paurban.data.pascm.pseudopanel.settlement.growth.R first.")
  }
  gp_all <- pascm_settlement_growth_pa_arm(read_fst(paths$pascmg_panel))
  dg_all <- gp_all[!duplicated(gp_all$pa_uid), , drop = FALSE]
  gp <- gp_all[gp_all$pa_uid == PICK_PA_UID,
               c("pa_uid", "year", "k", "gap_ascm", "gap_scm")]
  if (nrow(gp) == 0L) stop("pa_uid ", PICK_PA_UID, " is not in the pseudopanel.")
  gp <- gp[order(gp$year), ]

  if (!identical(gp$year, yrs)) {
    stop("The stored years for this PA differ from the refit's.")
  }
  d_asc <- max(abs(gp$gap_ascm - f$gap_asc))
  d_scm <- max(abs(gp$gap_scm  - f$gap_scm))
  if (!is.finite(d_asc) || !is.finite(d_scm) ||
      d_asc > GAP_TOL || d_scm > GAP_TOL) {
    stop(sprintf(paste0(
      "REFIT DOES NOT REPRODUCE THE GAP DATABASE (ascm %.3e, scm %.3e against ",
      "%.0e).\n  The weights below would not be the ones behind the published ",
      "curve. Check the constants retyped in the parameters block against\n  ",
      "code/paurban.analysis.papanel.scm.settlement.growth.R before anything ",
      "else."), d_asc, d_scm, GAP_TOL))
  }

  dg <- dg_all[dg_all$pa_uid == PICK_PA_UID, ]
  if (nrow(dg) != 1L) stop("Expected exactly one diagnostics row for this PA.")
  prefit <- papanel_pre_fit_screen(dg, max_nrmse = MAX_NRMSE,
                                   require_pre_var = REQUIRE_PRE_VAR)
  if (!prefit$keep) stop("The donor-map PA fails the main pre-fit rule.")
  if (abs(1 / sum(w^2) - dg$eff_donors_fit) >
        1e-6 * max(1, dg$eff_donors_fit) ||
      abs(max(w) - dg$w_max) > 1e-9) {
    stop(sprintf(paste0(
      "The weight vector disagrees with the diagnostics: eff_donors %.6f vs ",
      "%.6f, w_max %.9f vs %.9f."),
      1 / sum(w^2), dg$eff_donors_fit, max(w), dg$w_max))
  }
  if (length(w) != dg$n_donors_fit) {
    stop("Donor count disagrees with the diagnostics.")
  }
  if (abs(sum(w) - 1) > 1e-12 || any(w < 0)) {
    stop("The weights are not on the simplex.")
  }

  cat(sprintf("  PASS: gaps reproduce to %.2e (ascm) / %.2e (scm)\n",
              d_asc, d_scm))
  cat(sprintf("  PASS: eff_donors and w_max match the diagnostics; sum(w) = 1\n"))
  rm(gp); invisible(gc())
}

#################################
### geometry ####################
#################################
{
  cat("\n=== Geometry ===\n")
  t0 <- proc.time()
  obj <- readRDS(paths$padonors)
  cat(sprintf("  padonors.rds read in %s\n", elapsed_min(t0)))

  pa_row <- obj$pa[obj$pa$pa_uid == PICK_PA_UID, ]
  if (nrow(pa_row) != 1L) stop("pa_uid not found in the donor-pool registry.")

  # THE INDEXING GUARD. pa_cells / pool_cells are NAMED by wdpaid but INDEXED by
  # pa_uid, so [["59"]] and [[59]] are different PAs and both silently succeed.
  if (!identical(names(obj$pool_cells)[PICK_PA_UID],
                 as.character(pa_row$wdpaid)) ||
      !identical(names(obj$pa_cells)[PICK_PA_UID],
                 as.character(pa_row$wdpaid))) {
    stop("pool_cells / pa_cells position ", PICK_PA_UID,
         " is not wdpaid ", pa_row$wdpaid, " -- the lists are not pa_uid-ordered.")
  }

  pa_cells   <- obj$pa_cells[[PICK_PA_UID]]
  pool_cells <- obj$pool_cells[[PICK_PA_UID]]
  if (length(pool_cells) != length(w)) {
    stop(sprintf("The pool holds %d donors but the fit weighted %d.",
                 length(pool_cells), length(w)))
  }
  if (!all(lengths(pool_cells) == length(pa_cells))) {
    stop("A donor's cell count differs from the PA's -- the pool is not ",
         "area-matched, which it is by construction.")
  }

  # obj$donor arrives in CHUNK order, so it is subset by pa_uid and sorted by
  # donor_idx before being paired with pool_cells positions.
  dn <- obj$donor[obj$donor$pa_uid == PICK_PA_UID, ]
  dn <- dn[order(dn$donor_idx), ]
  if (!identical(dn$donor_idx, seq_len(nrow(dn)))) {
    stop("donor_idx is not 1..n for this PA.")
  }
  if (!identical(sort(donor_idx), dn$donor_idx)) {
    stop("The fitted donors and the pooled donors are not the same set.")
  }
  # Weights back onto pool position, via donor_idx and never by position.
  dn$w <- w[match(dn$donor_idx, donor_idx)]

  rm(obj); invisible(gc())

  # Cell id -> Mollweide CENTROID. The inverse of ghsl_cell_from_corner(), which
  # takes CORNERS, hence the half-cell shift back when the round trip is checked.
  cell_xy <- function(cell) {
    col <- (cell - 1L) %% grid_ncols
    row <- (cell - 1L) %/% grid_ncols
    data.frame(x = grid_xmin + (col + 0.5) * grid_res,
               y = grid_ymax - (row + 0.5) * grid_res)
  }
  chk <- sample(pa_cells, min(200L, length(pa_cells)))
  cxy <- cell_xy(chk)
  if (!identical(ghsl_cell_from_corner(cxy$x - grid_res_half,
                                       cxy$y + grid_res_half), chk)) {
    stop("cell -> xy does not round-trip through ghsl_cell_from_corner().")
  }
  cat("  PASS: cell -> xy round-trips on a 200-cell sample\n")

  if (length(intersect(pa_cells, unlist(pool_cells)))) {
    stop("A donor cell falls inside the PA footprint.")
  }

  # OVERLAP IS REAL AND IS REPORTED, NOT HIDDEN. Centres need only be
  # DONOR_SEP_CELLS apart, so donors may share cells. The raster below can hold
  # one donor per cell, so a contested cell is drawn for the HIGHER-weight
  # donor; this is the number that says how much that choice covers up.
  all_dc   <- unlist(pool_cells, use.names = FALSE)
  n_shared <- sum(duplicated(all_dc))
  ov_share <- 100 * n_shared / length(all_dc)

  ctr <- cell_xy(dn$centre_cell)
  dn$centre_x <- ctr$x; dn$centre_y <- ctr$y
  span_km <- max(diff(range(ctr$x)), diff(range(ctr$y))) / 1000

  cat(sprintf("  PA %d (wdpaid %s, %s): %s cells, %s donors\n",
              PICK_PA_UID, pa_row$wdpaid, pa_row$gid_0,
              fmt_n(length(pa_cells)), fmt_n(nrow(dn))))
  cat(sprintf("  donor-centre span %.0f km | tier 1: %d, tier 2: %d\n",
              span_km, sum(dn$donor_tier == 1L), sum(dn$donor_tier == 2L)))
  cat(sprintf("  fill (share of the disc that is eligible): median %.2f, min %.2f\n",
              median(dn$fill), min(dn$fill)))
  cat(sprintf("  donor cells shared by more than one donor: %s of %s (%.2f%%)\n",
              fmt_n(n_shared), fmt_n(length(all_dc)), ov_share))
}

#################################
### polygons ####################
#################################
# Footprints are polygonised from the cells rather than drawn as idealised
# circles of radius r_final, because they are NOT discs: a donor is the N
# nearest ELIGIBLE cells to its centre, so it is perforated wherever land is
# protected, buffered or covariate-incomplete (median fill 0.80 registry-wide).
{
  cat("\n=== Polygons ===\n")

  xy_all <- rbind(cell_xy(pa_cells), cell_xy(all_dc))
  ext_pad <- MARGIN_KM * 1000
  win <- terra::ext(min(xy_all$x) - ext_pad, max(xy_all$x) + ext_pad,
                    min(xy_all$y) - ext_pad, max(xy_all$y) + ext_pad)
  win <- terra::align(win, terra::rast(win, resolution = grid_res))
  # as.vector(), not win$xmin: terra's `$` on a SpatExtent returns a NAMED
  # scalar ("xmin.xmin"), so c(xmin = win$xmin, ...) carries the wrong names and
  # st_bbox() silently returns all-NA rather than erroring. This is the config's
  # own idiom (paurban.config.R:186).
  wv <- as.vector(win)
  gcrs <- terra::crs(ghsl_grid())

  # EACH UNIT IS POLYGONISED ON ITS OWN LOCAL RASTER, never together on a shared
  # one. Donors overlap, and a shared raster holds one value per cell, so a
  # donor lying under heavier neighbours would be partly or WHOLLY erased -- 54
  # of 100 vanished this way on the first PA tried. Independent rasters make
  # overlap a drawing-order question instead of a data-loss one. Local also
  # means small: a footprint is ~sqrt(n_cells) cells across, so these are tiny
  # rasters rather than 100 copies of the full window.
  polygonise <- function(cells) {
    xy <- cell_xy(cells)
    e  <- terra::ext(min(xy$x) - grid_res, max(xy$x) + grid_res,
                     min(xy$y) - grid_res, max(xy$y) + grid_res)
    e  <- terra::align(e, terra::rast(e, resolution = grid_res))
    rr <- terra::rast(e, resolution = grid_res, crs = gcrs)
    terra::values(rr) <- NA_integer_
    ci <- terra::cellFromXY(rr, as.matrix(xy))
    if (anyNA(ci)) stop("A cell falls outside its own local raster.")
    rr[ci] <- 1L
    sf::st_as_sf(terra::as.polygons(rr, dissolve = TRUE))[, "geometry"]
  }

  geoms <- do.call(c, lapply(pool_cells, function(z) sf::st_geometry(polygonise(z))))
  don_sf <- sf::st_sf(donor_idx = dn$donor_idx, w = dn$w,
                      donor_tier = dn$donor_tier, geometry = geoms)
  if (nrow(don_sf) != nrow(dn)) stop("Lost a donor in polygonisation.")
  # Heaviest LAST, so the influential few are drawn over the rest.
  don_sf <- don_sf[order(don_sf$w), ]

  pa_sf <- polygonise(pa_cells)

  cat(sprintf("  %d donor polygons + the PA, window %.0f x %.0f km\n",
              nrow(don_sf), (wv[["xmax"]] - wv[["xmin"]]) / 1000,
              (wv[["ymax"]] - wv[["ymin"]]) / 1000))
}

#################################
### boundaries ##################
#################################
# The tier-1 draw takes centres from the PA's own stratum, which is
# country x biome (x admin1 in the four subdivided countries). So these two
# layers are the sampling frame, not scenery.
{
  cat("\n=== Boundaries ===\n")

  bio <- sf::st_read(paths$biome_vec, quiet = TRUE)
  if (!"biome_1" %in% names(bio)) stop("biome_moll.shp has no biome_1 field.")
  bio_pa <- bio[bio$biome_1 == pa_row$biome_raster, ]
  if (nrow(bio_pa) == 0L) {
    stop("No biome polygon carries biome_1 == ", pa_row$biome_raster, ".")
  }

  # `geom` is named explicitly: a column subset that omits it returns a plain
  # data.frame, and every sf call downstream then fails on a missing method
  # rather than on a missing geometry. The query exists so the 550 MB layer is
  # not read whole for one country.
  cty <- sf::st_read(
    paths$country_vec,
    query = sprintf(paste0("SELECT gid_0, country, geom FROM ",
                           "\"pathreat.data.countries\" WHERE gid_0 = '%s'"),
                    pa_row$gid_0),
    quiet = TRUE)
  if (!inherits(cty, "sf")) stop("The country query returned no geometry column.")
  if (nrow(cty) == 0L) {
    stop("No country feature carries gid_0 == ", pa_row$gid_0, ".")
  }

  # THE COUNTRY LAYER SHIPS WITH NO CRS DECLARED. Its coordinates are already on
  # the project's Mollweide -- asserted below by containment, not assumed -- so
  # the CRS is stamped rather than transformed. st_transform() here would be
  # wrong twice over: there is nothing to transform, and proj.db is missing in
  # this environment, so EPSG lookups error outright.
  if (is.na(sf::st_crs(cty))) sf::st_crs(cty) <- sf::st_crs(bio)
  if (sf::st_crs(cty) != sf::st_crs(bio)) {
    stop("The country and biome layers are on different CRSs.")
  }

  pa_pt <- sf::st_as_sf(cell_xy(pa_cells), coords = c("x", "y"),
                        crs = sf::st_crs(bio))
  inside <- lengths(sf::st_intersects(pa_pt, sf::st_union(cty))) > 0L
  if (mean(inside) < 0.9) {
    stop(sprintf(paste0("Only %.1f%% of the PA's cells fall inside its own ",
                        "country polygon -- the boundary layer is not on the ",
                        "project grid's CRS."), 100 * mean(inside)))
  }
  cat(sprintf("  PASS: %.1f%% of the PA's cells fall inside %s\n",
              100 * mean(inside), pa_row$gid_0))

  # The tier-1 sampling frame. An UPPER BOUND on it: the true surface also
  # excludes protected land, its 5 km buffer and covariate-incomplete cells.
  sf::sf_use_s2(FALSE)
  region <- suppressWarnings(
    sf::st_intersection(sf::st_make_valid(sf::st_union(cty)),
                        sf::st_make_valid(sf::st_union(bio_pa))))

  wsf <- sf::st_as_sfc(sf::st_bbox(
    c(xmin = unname(wv[["xmin"]]), ymin = unname(wv[["ymin"]]),
      xmax = unname(wv[["xmax"]]), ymax = unname(wv[["ymax"]])),
    crs = sf::st_crs(bio)))
  if (anyNA(as.numeric(sf::st_bbox(wsf)))) {
    stop("The drawing window resolved to NA -- the extent names did not match.")
  }
  clip <- function(g) suppressWarnings(sf::st_intersection(sf::st_make_valid(g), wsf))
  region_c <- clip(region)
  cty_c    <- clip(sf::st_union(cty))
  bio_c    <- clip(sf::st_union(bio_pa))

  cat(sprintf("  biome %d (%s) x %s\n", pa_row$biome_raster,
              as.character(bio_pa$name[1]), pa_row$gid_0))
}

#################################
### figure ######################
#################################
{
  cat("\n=== Figure ===\n")

  # SQRT, not linear and not log. eff_donors is ~5 of 100, so a linear ramp
  # renders ~95 donors identically white and the reader cannot tell a drawn
  # donor from empty land; log is unavailable because weights are exactly 0.
  wmax <- max(don_sf$w)
  brks <- sort(unique(c(0, pretty(c(0, wmax), 4))))
  brks <- brks[brks <= wmax]

  sb_len <- signif(span_km / 4, 1) * 1000       # scale bar, a round number of km
  sb_x0  <- wv[["xmin"]] + 0.06 * (wv[["xmax"]] - wv[["xmin"]])
  sb_y0  <- wv[["ymin"]] + 0.07 * (wv[["ymax"]] - wv[["ymin"]])

  wrap <- function(txt, width) paste(strwrap(txt, width = width), collapse = "\n")

  n90 <- sum(cumsum(sort(dn$w, decreasing = TRUE)) <= 0.9) + 1L
  sub <- wrap(sprintf(paste0(
    "%s donors drawn from the %s x %s stratum, %s of identical extent to the ",
    "protected area (%s km² each). Weights are the ridge-penalised ",
    "synthetic-control solution on the settlement flow: %d of the %s donors ",
    "carry 90%% of the weight."),
    fmt_n(nrow(dn)), pa_row$gid_0, as.character(bio_pa$name[1]),
    if (sum(dn$donor_tier == 2L) > 0)
      sprintf("%d of them from the relaxed tier-2 draw",
              sum(dn$donor_tier == 2L)) else "every one",
    fmt_n(length(pa_cells)), n90, fmt_n(nrow(dn))), SUB_WRAP)

  p <- ggplot() +
    geom_sf(data = region_c, fill = REGION_FILL, colour = NA) +
    geom_sf(data = bio_c, fill = NA, colour = BIOME_COL,
            linewidth = 0.45, linetype = "22") +
    geom_sf(data = cty_c, fill = NA, colour = COUNTRY_COL, linewidth = 0.35) +
    geom_sf(data = don_sf, aes(fill = w), colour = DONOR_LINE,
            linewidth = 0.08) +
    geom_sf(data = pa_sf, fill = PA_FILL, colour = PA_LINE, linewidth = 0.45) +
    scale_fill_gradient(
      low = W_LOW, high = W_HIGH, limits = c(0, wmax), breaks = brks,
      trans = "sqrt", name = "Synthetic-control weight",
      guide = guide_colourbar(barwidth = 9, barheight = 0.4,
                              title.position = "top", title.hjust = 0.5,
                              ticks.colour = "grey30", frame.colour = "grey30")) +
    annotate("segment", x = sb_x0, xend = sb_x0 + sb_len, y = sb_y0, yend = sb_y0,
             linewidth = 0.5, colour = "grey15") +
    annotate("text", x = sb_x0 + sb_len / 2, y = sb_y0,
             label = sprintf("%.0f km", sb_len / 1000),
             vjust = -1.1, size = (FIG_BASE_SIZE - 3) / .pt, colour = "grey15") +
    coord_sf(crs = sf::st_crs(bio),
             xlim = c(wv[["xmin"]], wv[["xmax"]]),
             ylim = c(wv[["ymin"]], wv[["ymax"]]), expand = FALSE) +
    labs(
      title = sprintf(
        "Protected area %s (%s, designated %d) and its %s pseudo-protected areas",
        pa_row$wdpaid, pa_row$gid_0, des, fmt_n(nrow(dn))),
      subtitle = sub,
      caption = wrap(sprintf(paste0(
        "Orange: the protected area. Blue: each pseudo-protected area, drawn ",
        "as its actual 1 km cells and shaded by the weight it receives; a ",
        "donor drawn but given no weight stays visible as an outline. ",
        "Footprints are not discs -- a pseudo-area is the N nearest ELIGIBLE ",
        "cells to a seed cell, so it is perforated wherever land is already ",
        "protected, buffered or covariate-incomplete (here %.0f%% of each ",
        "disc was eligible, at the median). Shading marks the country x biome ",
        "stratum the centres are drawn from, an upper bound on the eligible ",
        "surface. Centres need only be %d cells apart, so donors overlap: ",
        "%.0f%% of donor cells are shared, and are drawn stacked with the ",
        "heaviest on top. Solid line: country. Dashed: biome. Equal-area ",
        "Mollweide."),
        100 * median(dn$fill), DONOR_SEP_CELLS, ov_share), CAP_WRAP),
      x = NULL, y = NULL) +
    theme_bw(base_size = FIG_BASE_SIZE) +
    theme(
      panel.grid.major = element_line(linewidth = 0.2, colour = "grey92"),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", colour = NA),
      axis.text = element_text(size = FIG_BASE_SIZE - 4, colour = "grey40"),
      axis.ticks = element_line(linewidth = 0.2, colour = "grey60"),
      legend.position = "bottom",
      legend.margin = margin(t = 0, b = 0),
      legend.title = element_text(size = FIG_BASE_SIZE - 2),
      legend.text = element_text(size = FIG_BASE_SIZE - 3),
      plot.caption.position = "plot",
      plot.title = element_text(size = FIG_BASE_SIZE, hjust = 0.5),
      plot.subtitle = element_text(size = FIG_BASE_SIZE - 3, hjust = 0.5,
                                   margin = margin(t = 2, b = 4)),
      plot.caption = element_text(size = FIG_BASE_SIZE - 4, hjust = 0.5,
                                  colour = "grey30", margin = margin(t = 5)))

  ggsave(paths$pscmg_donor_fig, plot = p, units = "cm",
         width = FIG_WIDTH_CM, height = FIG_HEIGHT_CM, device = FIG_DEVICE)
  cat(sprintf("  Wrote %s\n", paths$pscmg_donor_fig))

  # The manuscript shows the map and its legend alone, at half the text width;
  # its own caption carries the explanation.
  ggsave(paths$pscmg_donor_clip_fig,
         plot = p + labs(title = NULL, subtitle = NULL, caption = NULL),
         units = "cm", width = 9.5, height = 11.9, device = FIG_DEVICE)
  cat(sprintf("  Wrote %s\n", paths$pscmg_donor_clip_fig))
}

#################################
### write #######################
#################################
{
  out <- data.frame(
    pa_uid      = PICK_PA_UID,
    wdpaid      = pa_row$wdpaid,
    gid_0       = pa_row$gid_0,
    donor_idx   = dn$donor_idx,
    unit_id     = dn$unit_id,
    w           = dn$w,
    donor_tier  = dn$donor_tier,
    n_cells     = dn$n_cells,
    centre_cell = dn$centre_cell,
    centre_x    = dn$centre_x,
    centre_y    = dn$centre_y,
    r_final     = dn$r_final,
    mult        = dn$mult,
    fill        = dn$fill,
    stringsAsFactors = FALSE
  )
  out <- out[order(-out$w), ]

  hdr <- paste0(
    "# paurban.analysis.papanel.scm.settlement.growth.donors.fig.R | ONE PA's ",
    "donor pool and the synthetic-control weight each pseudo-PA received on the ",
    "SETTLEMENT FLOW. | THE WEIGHTS ARE NOT STORED BY THE FITTING SCRIPT -- it ",
    "collapses them to eff_donors and w_max and discards the vector -- so they ",
    "are REFITTED here and the refit is gated on reproducing the pseudopanel's ",
    "gap_ascm/gap_scm for this PA and its embedded eff_donors_fit/w_max. | ",
    "w sums to 1 over the donors and is the RIDGE-PENALISED solution: the ridge ",
    "is identification, not tuning, so these are not Abadie's original weights ",
    "and no unpenalised comparison exists. | centre_x/centre_y are Mollweide ",
    "(ESRI:54009) metres of the seed cell; r_final is in cells (= km); fill is ",
    "the share of the disc of radius r_final that was eligible, so a donor is ",
    "NOT a disc. | DONORS ARE MATCHED ON STRATUM AND AREA ONLY, stratum-matched ",
    "AT THE CENTRE, so a donor's interior may cross the biome and country its ",
    "centre sits in, and donors are markedly more developed than the PAs they ",
    "serve. | sample: ", RS$label)

  con <- file(paths$pscmg_donor_csv, open = "wt")
  writeLines(hdr, con)
  utils::write.csv(out, con, row.names = FALSE)
  close(con)
  cat(sprintf("  Wrote %s (%s rows)\n", paths$pscmg_donor_csv, fmt_n(nrow(out))))
}

cat(sprintf("\n=== Donor-pool map complete (%s) ===\n", elapsed_min(t_start)))
cat("Figure: ", paths$pscmg_donor_fig, "\n", sep = "")
cat("Donors: ", paths$pscmg_donor_csv, "\n", sep = "")
