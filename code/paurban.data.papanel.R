##############################################################
### paurban.data.papanel.R ###################################
### THE PA-LEVEL PANEL: the donor pool with outcomes on it ###
##############################################################
#
# Purpose: Put outcomes on paurban.data.padonors.rds. That artifact is pure
#          geometry -- cell indices and nothing else -- so nothing downstream can
#          estimate anything from it. This collapses every protected area and
#          every one of its 100 area-matched pseudo-PAs to ONE ROW PER
#          (UNIT, YEAR), carrying the cell count and the outcome SUM separately
#          so that any coarser re-aggregation stays exact.
#
#          THE YEAR AXIS IS PAPANEL_YEARS (1985-2025). It opens where WSF opens rather than where
#          light does, because this panel is read by a synthetic control fitted
#          per protected area and the pre-treatment path is what identifies it.
#          Light is therefore NA in 1985-1991 as well as after 2018, and
#          built-up is NA there as it already is in most years. See the
#          PAPANEL_YEARS block in paurban.config.R.
#
# Input:   data/store/paurban.data.padonors.rds             (the donor pool)
#          data/external/pathreat.data.merge.unmatched.fst  (centre attrs + covs)
#          data/external/built/built_*.tif                  (7 GHSL epochs)
#          data/external/light/Harmonized_DN_NTL_*.tif       (27 annual layers)
#          data/store/paurban.data.settlement.grid.*.tif     (31 annual mosaics)
#          data/store/paurban.data.countryvars.fst           (country cross-section)
#
# Output:  data/store/paurban.data.papanel.parquet          ONE artifact
#          data/tmp/papanel.coverage.csv                    diagnostic, not a result
#


source("code/paurban.config.R")

t_start <- proc.time()

rss_gb <- function() {
  as.numeric(system(sprintf("ps -o rss= -p %d", Sys.getpid()), intern = TRUE)) /
    1024^2
}

# The documented shape of the donor pool. These are NOT
# how the pool is checked for internal consistency -- that is done below against
# the pool's own contents -- they are a tripwire for a pool rebuilt with
# different parameters, which would silently produce a different panel under the
# same name. If a rebuild was deliberate, update these four numbers.
EXPECT_PAS    <- 28708L
EXPECT_DONORS <- 2855224L
EXPECT_SLOTS  <- 608651547
EXPECT_UNION  <- 66466919L

# Units per write chunk. A chunk is UNITS x 41 years and Table$create() copies
# the frame, so 250,000 units is ~10.3M rows -- the same memory budget merge.R
# runs at. Chunk boundaries fall ON PA BOUNDARIES so a PA and all its donors land
# together and a per-PA read touches one place in the file.
PAPANEL_CHUNK_UNITS <- 250000L

############################
### inputs #################
############################
{
  cat("=== Checking inputs ===\n")

  if (!file.exists(paths$padonors)) {
    stop("Donor pool not found. Run code/paurban.data.padonors.R first.")
  }
  if (!file.exists(paths$unmatched)) {
    stop("Unmatched universe not found. Run code/paurban.data.external.R first.")
  }
  if (!file.exists(paths$unmatched_manifest)) {
    stop("Unmatched manifest not found: ", paths$unmatched_manifest)
  }
  # Gated here rather than where it is read, so a missing cross-section costs
  # nothing instead of a 2.4 GB pool read first.
  if (!file.exists(paths$countryvars)) {
    stop("Country variables not found. Run code/paurban.data.countryvars.R first.")
  }
  required_manifests <- c(
    artifact_manifest_path(paths$padonors),
    artifact_manifest_path(paths$countryvars),
    paths$settlement_grids_manifest
  )
  missing_manifests <- required_manifests[!file.exists(required_manifests)]
  if (length(missing_manifests) > 0L) {
    stop("Required upstream artifact manifest(s) missing:\n  ",
         paste(missing_manifests, collapse = "\n  "),
         "\n  Re-run the owning producer(s); legacy un-attested artifacts are not reused.")
  }

  unmatched_manifest <- readRDS(paths$unmatched_manifest)
  unmatched_fingerprint <- validate_manifest_file(
    paths$unmatched, unmatched_manifest,
    fingerprint_field = "staged_fingerprint",
    size_field = "staged_size", mtime_field = "staged_mtime",
    md5_field = "source_md5", label = "staged unmatched universe"
  )
  padonors_manifest <- readRDS(artifact_manifest_path(paths$padonors))
  padonors_fingerprint <- validate_file_fingerprint(
    paths$padonors, padonors_manifest$output, "PA donor pool"
  )
  countryvars_manifest <- readRDS(artifact_manifest_path(paths$countryvars))
  countryvars_fingerprint <- validate_file_fingerprint(
    paths$countryvars, countryvars_manifest$output, "country variables"
  )

  t0 <- proc.time()
  obj <- readRDS(paths$padonors)
  cat(sprintf("  Donor pool: %.2f GB on disk, read in %s\n",
              file.size(paths$padonors) / 1024^3, elapsed_min(t0)))

  pa       <- obj$pa
  donor    <- obj$donor
  pool     <- obj$pool_cells
  pa_cells <- obj$pa_cells
  pa_strata <- obj$pa_strata
  spec     <- obj$spec
  obj <- NULL; invisible(gc())

  # THE VINTAGE GATE. The covariate pass below reads the same unmatched file the
  # pool was grown from and attaches its covariates to cells indexed by that
  # pool. A pool grown from one vintage with covariates read from another is the
  # one error nothing downstream could detect: every count would still balance.
  md5_now <- unmatched_manifest$source_md5
  if (!identical(as.character(spec$source_md5), as.character(md5_now))) {
    stop(sprintf(paste0(
      "The donor pool was grown from a DIFFERENT unmatched file than the one ",
      "staged now.\n  pool:   %s\n  staged: %s\n",
      "  Re-run code/paurban.data.padonors.R against the staged file."),
      spec$source_md5, md5_now))
  }
  cat(sprintf("  PASS: pool and staged universe share MD5 %s\n", md5_now))
  cat(sprintf("  PAs: %s | donors: %s | pool grown %s\n",
              fmt_n(nrow(pa)), fmt_n(nrow(donor)), spec$built))

  # THE COUNTRY CROSS-SECTION, merged onto the unit table below rather than
  # joined by each consumer at analysis time. Every column but the key rides, so
  # a later consumer needing a raw moderator does not send anyone back here.
  #
  country_vars <- read_fst(paths$countryvars)
  observed_cv_cols <- setdiff(names(country_vars), "gid_0")
  missing_cv <- setdiff(countryvar_interface_names, observed_cv_cols)
  unexpected_cv <- setdiff(observed_cv_cols, countryvar_interface_names)
  if (length(missing_cv) || length(unexpected_cv)) {
    stop("countryvars.fst does not match the canonical 17-field interface. ",
         "Missing: ", paste(missing_cv, collapse = ", "),
         "; unexpected: ", paste(unexpected_cv, collapse = ", "),
         ". Rebuild it with code/paurban.data.countryvars.R.")
  }
  cv_cols <- countryvar_interface_names
  cat(sprintf("  Country variables: %d countries x %d columns (%s)\n",
              nrow(country_vars), length(cv_cols),
              format(file.mtime(paths$countryvars), "%Y-%m-%d %H:%M")))

  # The baseline year must be strictly pre-treatment for EVERY protected area.
  # This is the assumption the whole fixed-baseline design rests on, and it is
  # checked on both panels because neither sees the other's population.
  if (min(pa$pa_year_designated) <= countryvar_baseline_year) {
    stop(sprintf(paste0(
      "Country variables are measured at %d, but the earliest PA designation ",
      "is %d. The baseline is not pre-treatment for every protected area."),
      countryvar_baseline_year, min(pa$pa_year_designated)))
  }
  cat(sprintf("  PASS: baseline %d precedes the earliest designation (%d).\n",
              countryvar_baseline_year, min(pa$pa_year_designated)))
}

############################
### pool invariants ########
############################
{
  cat("\n=== Checking the pool's invariants ===\n")

  if (!identical(names(pool), as.character(pa$wdpaid)) ||
      !identical(names(pa_cells), as.character(pa$wdpaid))) {
    stop("pool_cells / pa_cells names do not match pa$wdpaid in order.")
  }
  if (!identical(pa$pa_uid, seq_len(nrow(pa)))) {
    stop("pa_uid is not 1..nrow(pa) in order; the block indexing below ",
         "assumes it is.")
  }

  # EXACT AREA MATCHING IS THE ARTIFACT'S DEFINING PROPERTY. A donor whose cell
  # count drifted from its PA's would make every sum below a comparison between
  # regions of different size -- and nothing downstream could catch it, because
  # the sums are the outcome.
  if (!all(donor$n_cells == pa$n_pixels_eligible[donor$pa_uid])) {
    stop("Some donors do not have their PA's cell count -- area matching broken.")
  }
  if (!all(lengths(pa_cells) == pa$n_pixels_eligible)) {
    stop("pa_cells lengths disagree with pa$n_pixels_eligible.")
  }
  if (!all(vapply(seq_along(pool),
                  function(i) all(lengths(pool[[i]]) == pa$n_pixels_eligible[i]),
                  logical(1)))) {
    stop("Some stored donor cell vectors are not their PA's length.")
  }
  cat("  PASS: every donor is exactly area-matched to its PA.\n")

  n_slots <- sum(lengths(pa_cells)) +
    sum(vapply(pool, function(z) sum(lengths(z)), numeric(1)))

  # unit_id = pa_uid * 101 + donor_idx, so pa_uid * 101 is free for the PA.
  if (!identical(donor$unit_id, donor$pa_uid * 101L + donor$donor_idx)) {
    stop("donor$unit_id is not pa_uid * 101 + donor_idx; the PA slot ",
         "pa_uid * 101 may not be free.")
  }

  # THE DONOR TABLE ARRIVES IN CHUNK ORDER, NOT PA ORDER -- padonors.R binds its
  # 96 parallel work chunks in the order they return, so row 1 is pa_uid 399.
  # Sorted here rather than asserted, because the unit layout below is
  # PA-blocked and silently mispairing every donor's geometry with another
  # donor's outcomes is exactly the failure this file cannot afford.
  if (is.unsorted(donor$unit_id)) {
    donor <- donor[order(donor$pa_uid, donor$donor_idx), ]
    rownames(donor) <- NULL
    cat("  Donor table re-sorted from chunk order to (pa_uid, donor_idx).\n")
  }

  # Within a PA, donor_idx must now run 1..k, and k must be that PA's stored
  # pool length. This is what ties a donor's row to pool_cells[[pa]][[idx]]:
  # padonors.R writes the two in the same order per PA, so once the table is
  # PA-blocked, position j in the block IS donor_idx j.
  didx <- split(donor$donor_idx, donor$pa_uid)
  if (!all(vapply(didx, function(v) identical(v, seq_along(v)), logical(1)))) {
    stop("donor_idx does not run 1..k within every PA after sorting.")
  }
  n_don_tab <- as.integer(table(factor(donor$pa_uid, levels = pa$pa_uid)))
  if (!identical(n_don_tab, as.integer(lengths(pool)))) {
    stop("Donor rows per PA disagree with the stored pool lengths.")
  }
  rm(didx, n_don_tab)
  cat("  PASS: unit_id = pa_uid * 101 + donor_idx, PA slot free at pa_uid * 101.\n")

  # The tripwire. Separate from everything above, which tested the pool against
  # itself; this tests it against the build this script was written for.
  if (nrow(pa) != EXPECT_PAS || nrow(donor) != EXPECT_DONORS ||
      n_slots != EXPECT_SLOTS) {
    stop(sprintf(paste0(
      "The pool is not the documented build.\n",
      "    PAs %s (expected %s) | donors %s (expected %s) | slots %s (expected %s)\n",
      "  If padonors.R was deliberately re-run with different parameters, update ",
      "EXPECT_* at the top of this script."),
      fmt_n(nrow(pa)), fmt_n(EXPECT_PAS), fmt_n(nrow(donor)),
      fmt_n(EXPECT_DONORS), fmt_n(n_slots), fmt_n(EXPECT_SLOTS)))
  }
  cat(sprintf("  PASS: documented build -- %s PAs, %s donors, %s cell slots.\n",
              fmt_n(nrow(pa)), fmt_n(nrow(donor)), fmt_n(n_slots)))
  cat(sprintf("  PAs with zero donors: %s (kept as PA-only units)\n",
              fmt_n(sum(lengths(pool) == 0L))))
}

############################
### union surface ##########
############################
{
  cat("\n=== Building the union surface and the position index ===\n")

  ncell_grid <- as.numeric(grid_ncols) * as.numeric(grid_nrows)

  # A raw bitmap over the grid, not unique() over 608M integers: unique() hashes
  # the whole slot vector and would cost several GB more than the 649 MB this is.
  t0 <- proc.time()
  bm <- raw(ncell_grid)
  for (i in seq_along(pool)) {
    z <- pool[[i]]
    if (length(z)) bm[unlist(z, use.names = FALSE)] <- as.raw(1L)
  }
  bm[unlist(pa_cells, use.names = FALSE)] <- as.raw(1L)
  ucell <- which(bm == as.raw(1L))
  rm(bm); invisible(gc())
  cat(sprintf("  Union of PA and donor cells: %s in %.1f s\n",
              fmt_n(length(ucell)), (proc.time() - t0)[3]))

  if (length(ucell) != EXPECT_UNION) {
    stop(sprintf(paste0(
      "The union is %s cells, expected %s. Update EXPECT_UNION if the pool was ",
      "deliberately rebuilt."), fmt_n(length(ucell)), fmt_n(EXPECT_UNION)))
  }
  if (is.unsorted(ucell)) stop("which() did not return the union sorted.")

  # Cell id -> position in `ucell`, built once over the whole grid. NOT match():
  # match() rebuilds a hash over its table on EVERY call, which at this size is
  # the difference between seconds and days.
  t0 <- proc.time()
  lut <- integer(ncell_grid)
  lut[ucell] <- seq_along(ucell)

  # Rewrite the pool IN PLACE into positions. The cell ids are not needed again,
  # and keeping both would be 2.4 GB of duplicate index.
  for (i in seq_along(pool)) {
    z <- pool[[i]]
    if (length(z)) pool[[i]] <- lapply(z, function(v) lut[v])
    pa_cells[[i]] <- lut[pa_cells[[i]]]
  }
  centre_pos <- lut[donor$centre_cell]
  rm(lut); invisible(gc())
  if (any(centre_pos == 0L)) {
    stop("Some donor centre cells are not on the union surface.")
  }
  cat(sprintf("  Positions rewritten in %.1f s | RSS %.1f GB\n",
              (proc.time() - t0)[3], rss_gb()))

  # One (n_cells x n_donors) position matrix per PA. Every donor of a PA has the
  # same cell count -- that is exact area matching -- so a PA's whole pool
  # collapses in ONE colSums() per layer rather than a loop over 100 donors.
  t0 <- proc.time()
  posmat <- vector("list", nrow(pa))
  for (i in seq_along(pool)) {
    z <- pool[[i]]
    if (!length(z)) next
    posmat[[i]] <- matrix(unlist(z, use.names = FALSE), ncol = length(z))
  }
  rm(pool); invisible(gc())
  n_don_by_pa <- vapply(posmat, function(m) if (is.null(m)) 0L else ncol(m),
                        integer(1))
  if (sum(n_don_by_pa) != nrow(donor)) {
    stop(sprintf("Position matrices hold %s donors, the donor table has %s.",
                 fmt_n(sum(n_don_by_pa)), fmt_n(nrow(donor))))
  }
  cat(sprintf("  %s position matrices built in %.1f s | RSS %.1f GB\n",
              fmt_n(sum(n_don_by_pa > 0L)), (proc.time() - t0)[3], rss_gb()))
}

############################
### the unit layout ########
############################
{
  n_units <- nrow(pa) + nrow(donor)

  # A PA occupies 1 + n_donors consecutive unit slots: itself, then its donors in
  # donor_idx order. Everything below -- the collapse, the covariate means, the
  # unit table, the chunk plan -- uses this one layout.
  blk_len   <- 1L + n_don_by_pa
  blk_start <- cumsum(c(1L, blk_len[-length(blk_len)]))
  if (sum(blk_len) != n_units) stop("Unit blocks do not sum to the unit count.")

  is_pa <- logical(n_units); is_pa[blk_start] <- TRUE
  dpos  <- which(!is_pa)
  if (length(dpos) != nrow(donor)) stop("Donor slot count mismatch.")

  expand_pa <- rep(seq_len(nrow(pa)), times = blk_len)

  n_cells_unit <- pa$n_pixels_eligible[expand_pa]

  cat(sprintf("\n  Units: %s (%s PAs + %s donors)\n", fmt_n(n_units),
              fmt_n(nrow(pa)), fmt_n(nrow(donor))))
}

############################
### collapse primitives ####
############################

# Collapse one cell-level vector to per-unit sums IN UNIT ORDER. na.rm is TRUE,
# and the n_* counts are what make that readable: a sum over 40 observed cells of
# 60 is not the same quantity as a sum over 60, and nothing but the count says
# which one it is.
collapse_units <- function(v) {
  out <- numeric(n_units)
  for (i in seq_len(nrow(pa))) {
    b <- blk_start[i]
    out[b] <- sum(v[pa_cells[[i]]], na.rm = TRUE)
    m <- posmat[[i]]
    if (!is.null(m)) {
      out[b + seq_len(ncol(m))] <-
        colSums(matrix(v[m], nrow = nrow(m)), na.rm = TRUE)
    }
  }
  out
}

############################
### resolve the layers #####
############################
{
  cat("\n=== Resolving the outcome layers ===\n")

  built_paths <- setNames(
    vapply(sort(PAPANEL_EPOCHS), built_raster_path, character(1)),
    sprintf("built_%d", sort(PAPANEL_EPOCHS))
  )
  missing <- built_paths[!file.exists(built_paths)]
  if (length(missing) > 0L) {
    stop("Missing built-up rasters:\n  ",
         paste(basename(missing), collapse = "\n  "))
  }
  cat(sprintf("  Built: %d epochs (%s)\n", length(built_paths),
              paste(sort(PAPANEL_EPOCHS), collapse = ", ")))

  light_src <- vapply(sort(PAPANEL_LIGHT_YEARS), light_raster_path, character(1))
  names(light_src) <- sprintf("light_%d", sort(PAPANEL_LIGHT_YEARS))
  if (anyNA(light_src)) {
    stop("Missing staged light rasters for: ",
         paste(names(light_src)[is.na(light_src)], collapse = ", "))
  }

  # ensure_on_grid() rather than trusting data/tmp/: the warps are cached with
  # skip-if-exists, so this is free when they are there and regenerates them when
  # they are not, instead of failing on a missing file 20 minutes in. DN is a
  # rate, so extensive = FALSE,
  # and dst_nodata = "nan" so the 75N support edge arrives as NA rather than as a
  # fabricated zero that would read as "dark".
  light_paths <- vapply(
    names(light_src),
    function(nm) ensure_on_grid(light_src[[nm]], nm, extensive = FALSE,
                                clear_na_flag = FALSE, dst_nodata = "nan"),
    character(1)
  )
  cat(sprintf("  Light: %d annual layers (%d-%d)\n", length(light_paths),
              min(PAPANEL_LIGHT_YEARS), max(PAPANEL_LIGHT_YEARS)))

  # Settlement, on the project grid already -- no ensure_on_grid() here, because
  # settlement.R does its own warp from the 30 m source and writes these
  # directly. They cover EVERY LAND TILE, which is
  # the whole reason this outcome can be on this panel at all.
  settle_src <- vapply(sort(PAPANEL_WSF_YEARS), settlement_grid_raster,
                       character(1))
  names(settle_src) <- sprintf("settlement_%d", sort(PAPANEL_WSF_YEARS))
  missing <- settle_src[!file.exists(settle_src)]
  if (length(missing) > 0L) {
    stop("Missing settlement grid rasters:\n  ",
         paste(basename(missing), collapse = "\n  "),
         "\n  Run code/paurban.data.settlement.R.")
  }
  settle_paths <- settle_src
  settlement_manifest <- readRDS(paths$settlement_grids_manifest)
  if (!identical(as.integer(settlement_manifest$years),
                 as.integer(sort(PAPANEL_WSF_YEARS)))) {
    stop("Settlement-grid manifest does not attest exactly PAPANEL_WSF_YEARS.")
  }
  if (is.null(settlement_manifest$outputs) ||
      !identical(names(settlement_manifest$outputs), names(settle_paths))) {
    stop("Settlement-grid manifest output names do not match the requested layers.")
  }
  for (nm in names(settle_paths)) {
    validate_file_fingerprint(settle_paths[[nm]],
                              settlement_manifest$outputs[[nm]], nm)
    assert_project_grid(rast(settle_paths[[nm]]), nm)
  }
  cat(sprintf("  Settlement: %d annual layers (%d-%d)\n", length(settle_paths),
              min(PAPANEL_WSF_YEARS), max(PAPANEL_WSF_YEARS)))

  # THE 1985 BASELINE, CARRIED AS A UNIT ATTRIBUTE AS WELL AS A PANEL YEAR.
  #
  # 1985 is the left-censored baseline: no Landsat coverage, so it is the stock
  # of everything settled before the record opens, roughly half the 2015 total.
  # Pre-treatment for every PA here, so it is a covariate to condition on and
  # never an outcome.
  #
  # It is now ALSO the panel's opening year, so this column is redundant with
  # the year-1985 row -- deliberately, and the redundancy is checked below. The
  # column survives a caller passing year_min > 1985, which the row does not,
  # and a baseline to condition on has to outlive the frame it is a baseline
  # for. Reading the raster twice by two different code paths also means the
  # equality assertion tests something real.
  #
  # There is no 1991 anchor any more. It existed only to make the 1992 flow
  # recoverable when this panel opened in 1992; the panel now opens in 1985, so
  # differencing inside it reaches 1986, which is the first year that IS a year
  # of growth.
  settle_base_years <- WSF_BASE_YEAR
  settle_base_src <- vapply(settle_base_years, settlement_grid_raster, character(1))
  names(settle_base_src) <- sprintf("settlement_%d", settle_base_years)
  missing <- settle_base_src[!file.exists(settle_base_src)]
  if (length(missing) > 0L) {
    stop("Missing baseline settlement rasters:\n  ",
         paste(basename(missing), collapse = "\n  "))
  }
  cat(sprintf("  Settlement baseline: %s (unit attribute, not an outcome)\n",
              paste(settle_base_years, collapse = ", ")))
}

############################
### extract and collapse ###
############################
{
  cat("\n=== Extracting and collapsing ===\n")

  S_built  <- matrix(NA_real_, nrow = n_units, ncol = length(built_paths))
  S_light  <- matrix(NA_real_, nrow = n_units, ncol = length(light_paths))
  S_settle <- matrix(NA_real_, nrow = n_units, ncol = length(settle_paths))

  # THE NA MASK IS A COVERAGE PROPERTY, NOT A YEAR PROPERTY, and this is where
  # that is established rather than assumed. Each layer's cell-level NA pattern
  # is compared to the first layer of its outcome with identical(); if any layer
  # disagrees the run STOPS, because n_built / n_light are written as unit
  # attributes and a year-varying mask would make them a lie.
  na_ref <- list(built = NULL, light = NULL, settlement = NULL)
  n_obs  <- list(built = NULL, light = NULL, settlement = NULL)

  run_outcome <- function(layer_paths, tag, acc) {
    for (j in seq_along(layer_paths)) {
      nm <- names(layer_paths)[j]
      t0 <- proc.time()
      v  <- extract_at_cells(layer_paths[[j]], ucell, label = nm)

      na_j <- is.na(v)
      if (is.null(na_ref[[tag]])) {
        na_ref[[tag]] <<- na_j
        n_obs[[tag]]  <<- as.integer(collapse_units(as.numeric(!na_j)))
        cat(sprintf("    %s defines the %s coverage mask: %s of %s cells observed (%.3f%%)\n",
                    nm, tag, fmt_n(sum(!na_j)), fmt_n(length(v)),
                    100 * mean(!na_j)))
      } else if (!identical(na_j, na_ref[[tag]])) {
        stop(sprintf(paste0(
          "%s has a DIFFERENT missingness pattern from the first %s layer ",
          "(%s NA cells against %s).\n",
          "  n_%s is written as a unit attribute, which requires the mask to be ",
          "constant across years. Either make it year-varying, or find out why ",
          "the source coverage moved."),
          nm, tag, fmt_n(sum(na_j)), fmt_n(sum(na_ref[[tag]])), tag))
      }

      acc[, j] <- collapse_units(v)
      rm(v, na_j); invisible(gc())
      cat(sprintf("    [%2d/%2d] %s  %.1f s | RSS %.1f GB\n", j,
                  length(layer_paths), nm, (proc.time() - t0)[3], rss_gb()))
    }
    acc
  }

  t0 <- proc.time()
  S_built  <- run_outcome(built_paths,  "built",  S_built)
  S_light  <- run_outcome(light_paths,  "light",  S_light)
  S_settle <- run_outcome(settle_paths, "settlement", S_settle)

  # The two off-panel baselines, collapsed the same way and checked against the
  # settlement mask the annual layers just established. They are unit
  # attributes, so they must not introduce a coverage pattern of their own.
  settle_base <- vapply(names(settle_base_src), function(nm) {
    v <- extract_at_cells(settle_base_src[[nm]], ucell, label = nm)
    if (!identical(is.na(v), na_ref$settlement)) {
      stop(sprintf("%s has a different missingness pattern from the annual settlement layers.", nm))
    }
    collapse_units(v)
  }, numeric(n_units))

  cat(sprintf("  %d layers extracted and collapsed in %s\n",
              length(built_paths) + length(light_paths) +
                length(settle_paths) + length(settle_base_src), elapsed_min(t0)))

  # A unit at which a product observes NOTHING gets NA, never 0. In a DN layer a
  # zero reads as "dark"; in a built-up layer it reads as "no development". Both
  # are claims about a place nothing was measured at.
  for (tag in c("built", "light", "settlement")) {
    k <- sum(n_obs[[tag]] == 0L)
    if (k > 0L) {
      cat(sprintf("  %s units observe no %s at all -- their sums are set NA.\n",
                  fmt_n(k), tag))
    }
  }
  S_built[n_obs$built == 0L, ]   <- NA_real_
  S_light[n_obs$light == 0L, ]   <- NA_real_
  S_settle[n_obs$settlement == 0L, ] <- NA_real_
  settle_base[n_obs$settlement == 0L, ] <- NA_real_

  # Bounds. GHSL built-up is m2 within a 1-km cell and DMSP DN saturates at 63,
  # so a unit's sum cannot exceed its OBSERVED cell count times the ceiling.
  # These catch a wrong product, a wrong grid and a mis-scaled warp alike.
  if (any(S_built > n_obs$built * dst_cell_area * 1.001, na.rm = TRUE)) {
    stop("Some built-up sums exceed observed cells x cell area -- wrong product ",
         "or wrong grid.")
  }
  if (any(S_light > n_obs$light * LIGHT_DN_MAX * 1.001, na.rm = TRUE)) {
    stop("Some light sums exceed observed cells x the DN ceiling of 63.")
  }
  # THE SETTLEMENT RASTERS HOLD A SHARE ON [0, 1], NOT m2. settlement.R warps a
  # 0/1 mask with -r average, which yields the settled fraction of each cell,
  # and converts to m2 only AFTER extraction. This panel has to do the same or
  # s_settlement would be a sum of fractions sitting next to s_built in m2 --
  # off by a factor of 1e6 and dimensionally wrong rather than merely small.
  #
  # Assert the SHARE ceiling first and convert second, in that order and for
  # settlement.R's reason: after the multiply, testing against n * cell_area
  # would only re-test the constant just applied. A share above 1 is the
  # signature of -srcnodata None having been lost, which would make the warp
  # average the settled cells alone.
  if (any(S_settle > n_obs$settlement * WSF_SHARE_MAX * 1.001, na.rm = TRUE) ||
      any(settle_base > n_obs$settlement * WSF_SHARE_MAX * 1.001, na.rm = TRUE)) {
    stop("Some settlement sums exceed observed cells x a share of 1 -- the ",
         "warp averaged only settled cells, or the product is wrong.")
  }
  S_settle    <- S_settle    * dst_cell_area
  settle_base <- settle_base * dst_cell_area
  cat(sprintf("  Settlement converted from share to m2 (x %s), as settlement.R does.\n",
              fmt_n(dst_cell_area)))
  if (any(S_built < 0, na.rm = TRUE) || any(S_light < 0, na.rm = TRUE) ||
      any(S_settle < 0, na.rm = TRUE) || any(settle_base < 0, na.rm = TRUE)) {
    stop("Negative outcome sums.")
  }
  cat("  PASS: every unit-year sum is inside its product's bounds.\n")

  # SETTLEMENT IS A ONE-WAY RATCHET AND THIS IS THE STRONGEST CHECK IN THE
  # SCRIPT. The source encodes the year of FIRST detection, so a cumulative mask
  # can only grow; a decrease anywhere means the mapping was a single-year flow
  # rather than a stock, which is the one way to get this badly wrong and the
  # one that every other check here would pass. Unlike built-up, which merely
  # tends to increase, this tolerates nothing beyond float noise.
  settle_dec <- vapply(seq_len(ncol(S_settle) - 1L),
                       function(j) sum(S_settle[, j + 1L] <
                                       S_settle[, j] - 1e-6, na.rm = TRUE),
                       numeric(1))
  if (any(settle_dec > 0)) {
    stop(sprintf(paste0("Settlement decreases at %s unit-year steps. The stock ",
                        "is monotone by construction, so the layers are a FLOW ",
                        "or the years are mislabelled."),
                 fmt_n(sum(settle_dec))))
  }
  # THE BASELINE IS NOW THE FIRST PANEL YEAR, so this is an equality rather than
  # the inequality it was when the panel opened in 1992. Exact, and that is the
  # point: the two are the same raster read by two code paths, so anything but
  # bit-equality means one of them extracted at the wrong cells or the wrong
  # year. The written rows are checked again in validate_chunk().
  if (!identical(settle_base[, 1L], S_settle[, 1L])) {
    stop(sprintf(paste0("The %d baseline disagrees with panel year %d. They ",
                        "are the same raster by two paths; one of them is ",
                        "reading the wrong file or the wrong cells."),
                 WSF_BASE_YEAR, min(PAPANEL_WSF_YEARS)))
  }
  cat("  PASS: settlement is monotone non-decreasing at unit level.\n")

  # Built-up is effectively monotone -- GHSL records almost no demolition -- and
  # at unit level, where the sum is over many cells, a real decrease is rarer
  # still. A large share of decreases means the epochs are misaligned.
  dec <- vapply(seq_len(ncol(S_built) - 1L),
                function(j) mean(S_built[, j + 1L] < S_built[, j], na.rm = TRUE),
                numeric(1))
  cat(sprintf("  Units decreasing between consecutive epochs: %s\n",
              paste(sprintf("%.2f%%", 100 * dec), collapse = ", ")))
  if (any(dec > 0.05)) {
    stop("More than 5% of units lose built-up surface between consecutive ",
         "epochs. Epochs are probably misaligned or mislabelled.")
  }
  cat("  PASS: built-up is near-monotone across epochs at unit level.\n")
}

############################
### centre attrs + covs ####
############################
{
  cat("\n=== Reading centre attributes and covariates ===\n")

  # Numeric columns only, as in padonors.R: reading the character columns across
  # 127M rows is not slow, it is pathological. gid_0 is taken in a chunked pass
  # below that keeps only one row per country.
  read_cols <- c("x", "y", "treat", "buffer_5km", "country_rast", "wdpaid",
                 "biome_raster", "admin1_id", "pa_year_designated", mlist)
  t0 <- proc.time()
  d <- read_fst(paths$unmatched, columns = read_cols)
  n_universe <- nrow(d)
  cat(sprintf("  Read %s x %d in %s | RSS %.1f GB\n", fmt_n(n_universe), ncol(d),
              elapsed_min(t0), rss_gb()))

  # pathreat's eligibility mask and stratum key, FROM THE CONFIG. Not
  # transcribed: matching_keep_mask() and stratum_key() live in
  # paurban.config.R precisely because this would be their fourth copy, and the
  # `%in% TRUE` NA handling inside the mask is the load-bearing part of it.
  keep <- matching_keep_mask(d)
  d <- d[keep, ]
  rm(keep); invisible(gc())

  d$cell <- ghsl_cell_from_corner(d$x, d$y)
  d$skey <- stratum_key(d$country_rast, d$biome_raster, d$admin1_id)
  # New donor artifacts carry the exact set of treated strata per PA. For a
  # legacy pool, reconstruct it from the same staged universe while it is
  # already resident; this is an exact validation bridge, not a guessed home-
  # stratum substitute.
  if (is.null(pa_strata)) {
    tr_frag <- unique(d[d$treat == 1L, c("wdpaid", "skey")])
    pa_strata <- split(as.integer(tr_frag$skey), tr_frag$wdpaid)
    pa_strata <- lapply(pa_strata[as.character(pa$wdpaid)], sort)
    names(pa_strata) <- as.character(pa$wdpaid)
    rm(tr_frag)
  }
  if (!identical(names(pa_strata), as.character(pa$wdpaid)) ||
      length(pa_strata) != nrow(pa) || any(lengths(pa_strata) == 0L)) {
    stop("PA-specific stratum sets do not align with the donor registry.")
  }
  # Everything the mask and the key needed and nothing else needs again. Held
  # over 103M rows these are ~4 GB, and the covariate gather below is the peak.
  for (v in c("x", "y", "treat", "buffer_5km", "admin1_id", "wdpaid",
              "pa_year_designated")) d[[v]] <- NULL
  invisible(gc())
  cat(sprintf("  Eligible surface: %s rows | RSS %.1f GB\n", fmt_n(nrow(d)),
              rss_gb()))

  # Union cell -> row of the eligible surface. Every union cell must be there:
  # PA cells are treated-eligible and donor cells donor-eligible, both subsets of
  # this mask by construction, so a zero means the mask has drifted since the
  # pool was grown.
  rlut <- integer(ncell_grid)
  rlut[d$cell] <- seq_len(nrow(d))
  urow <- rlut[ucell]
  rm(rlut); invisible(gc())
  if (any(urow == 0L)) {
    stop(sprintf(paste0(
      "%s union cells are not on the eligible surface -- the eligibility mask ",
      "has drifted since the pool was grown."), fmt_n(sum(urow == 0L))))
  }
  cat("  PASS: every union cell is on the eligible surface.\n")

  # --- the country crosswalk ---
  # gid_0 is taken from country_rast, not from the PA registry, so that gid_0 and
  # country_rast can never disagree on a row. That matters here because 295 PAs
  # span two countries: the registry's gid_0 is its FIRST pixel's, which need not
  # be the country of its home stratum. Built by streaming gid_0 and reducing to
  # unique pairs per chunk, so nothing bigger than one chunk of pointers is held.
  t0 <- proc.time()
  cr_universe <- read_fst(paths$unmatched, columns = "country_rast")$country_rast
  CH  <- 20000000L
  cwl <- vector("list", ceiling(n_universe / CH))
  k <- 0L
  for (from in seq(1, n_universe, by = CH)) {
    to <- min(from + CH - 1L, n_universe)
    k <- k + 1L
    ch <- read_fst(paths$unmatched, columns = "gid_0", from = from, to = to)
    ok <- !is.na(cr_universe[from:to]) & !is.na(ch$gid_0)
    cwl[[k]] <- unique(data.frame(country_rast = cr_universe[from:to][ok],
                                  gid_0 = ch$gid_0[ok],
                                  stringsAsFactors = FALSE))
    rm(ch, ok); invisible(gc())
  }
  cw <- unique(bind_rows(cwl)); rm(cwl, cr_universe); invisible(gc())
  if (anyDuplicated(cw$country_rast)) {
    stop("country_rast does not map to a single gid_0; the crosswalk is not a ",
         "function and gid_0 cannot be derived from it.")
  }
  cat(sprintf("  Country crosswalk: %s codes -> %s ISO3 in %s\n",
              fmt_n(nrow(cw)), fmt_n(n_distinct(cw$gid_0)), elapsed_min(t0)))

  # --- centre attributes: the identity of a unit that may cross a border ---
  centre_row <- urow[centre_pos]
  d_cr <- as.integer(d$country_rast[centre_row])
  d_br <- as.integer(d$biome_raster[centre_row])
  d_sk <- d$skey[centre_row]

  # The stratum key must decompose back into the country and biome read beside
  # it. This is a free check on stratum_key() and on the centre gather at once.
  if (!all(d_sk %/% 1000000L == d_cr) ||
      !all((d_sk %/% 10000L) %% 100L == d_br)) {
    stop("Donor centre stratum keys do not decompose into their country and ",
         "biome -- the centre gather is misaligned.")
  }
  cat("  PASS: donor centre stratum keys decompose into country and biome.\n")

  # A tier-1 donor's centre is drawn from one of its PA's own strata, so its
  # stratum must be one the registry knows. Tier 2 relaxes to country x biome by
  # design, so it is reported rather than asserted.
  t1 <- donor$donor_tier == 1L
  pair_scale <- 1e10
  expected_t1 <- unlist(Map(
    function(uid, sk) uid * pair_scale + as.double(sk),
    pa$pa_uid, pa_strata
  ), use.names = FALSE)
  observed_t1 <- donor$pa_uid[t1] * pair_scale + as.double(d_sk[t1])
  bad_t1 <- !observed_t1 %in% expected_t1
  if (any(bad_t1)) {
    stop(sprintf("%s tier-1 donor centres are outside their OWN PA's strata.",
                 fmt_n(sum(bad_t1))))
  }

  # Tier 2 may relax bigregion, but never country x biome. Validate that rule
  # against the serving PA rather than against a global registry set.
  cb_scale <- 1e6
  pa_cb <- lapply(pa_strata,
                  function(sk) sort(unique(as.double(sk) %/% 10000L)))
  expected_t2 <- unlist(Map(
    function(uid, cb) uid * cb_scale + cb,
    pa$pa_uid, pa_cb
  ), use.names = FALSE)
  observed_t2 <- donor$pa_uid[!t1] * cb_scale +
                 (as.double(d_sk[!t1]) %/% 10000L)
  bad_t2 <- !observed_t2 %in% expected_t2
  if (any(bad_t2)) {
    stop(sprintf("%s tier-2 donor centres leave their OWN PA's country-biome set.",
                 fmt_n(sum(bad_t2))))
  }
  cat(sprintf(paste0("  PASS: %s tier-1 centres use their PA's exact strata; ",
                     "%s tier-2 centres retain their PA's country-biome.\n"),
              fmt_n(sum(t1)), fmt_n(sum(!t1))))

  # --- area-weighted covariate means over the whole unit ---
  # One covariate at a time: the gather is 66.5M doubles and holding all eight
  # would be 4.3 GB for no reason, since each collapses independently.
  t0 <- proc.time()
  cov_mean <- matrix(NA_real_, nrow = n_units, ncol = length(mlist),
                     dimnames = list(NULL, mlist))
  for (v in mlist) {
    cov_mean[, v] <- collapse_units(d[[v]][urow]) / n_cells_unit
  }
  cat(sprintf("  %d area-weighted covariate means in %s\n", length(mlist),
              elapsed_min(t0)))

  # The covariates are complete on the eligible surface BY CONSTRUCTION -- the
  # mask is complete.cases() over exactly these columns -- so an NA mean here
  # would mean the gather went wrong, not that data are missing.
  if (anyNA(cov_mean)) {
    stop(sprintf(paste0(
      "%s covariate means are NA, but the eligibility mask requires complete ",
      "covariates. The union-to-row gather is wrong."), fmt_n(sum(is.na(cov_mean)))))
  }
  cat("  PASS: no NA covariate means.\n")

  rm(d, urow, centre_row); invisible(gc())

  # The position matrices have done their work: 34 layers and 8 covariates are
  # collapsed. Freeing them here is ~2.4 GB the write does not have to carry.
  rm(posmat, pa_cells, ucell, centre_pos); invisible(gc())
  cat(sprintf("  RSS after dropping the universe and the position index: %.1f GB\n",
              rss_gb()))
}

############################
### the unit table #########
############################
{
  cat("\n=== Assembling the unit table ===\n")

  u <- data.frame(
    unit_id   = integer(n_units),
    pa_uid    = pa$pa_uid[expand_pa],
    wdpaid    = pa$wdpaid[expand_pa],
    arm       = as.integer(is_pa),
    donor_idx = NA_integer_,
    n         = n_cells_unit,
    n_built   = n_obs$built,
    n_light   = n_obs$light,
    n_settlement = n_obs$settlement,
    pa_year_designated = as.integer(pa$pa_year_designated[expand_pa]),
    stringsAsFactors = FALSE
  )
  u$unit_id[is_pa]  <- pa$pa_uid * 101L
  u$unit_id[dpos]   <- donor$unit_id
  u$donor_idx[dpos] <- donor$donor_idx

  # Donor geometry and provenance. NA on the PA rows: a protected area has no
  # centre draw, no growth radius and no tier, and writing 0 there would invite
  # someone to average it in.
  for (v in c("centre_cell", "r_final", "mult", "fill")) {
    u[[v]] <- NA_real_
    u[[v]][dpos] <- as.numeric(donor[[v]])
  }
  u$donor_tier <- NA_integer_
  u$donor_tier[dpos] <- as.integer(donor$donor_tier)

  # Centre attributes. A PA takes its HOME stratum
  # and the country and biome that key decomposes into, so the three are
  # internally consistent on every row of the panel, PA or donor.
  u$stratum_id   <- pa$stratum_id[expand_pa]
  u$stratum_id[dpos] <- d_sk
  u$country_rast <- as.integer(u$stratum_id %/% 1000000L)
  u$biome_raster <- as.integer((u$stratum_id %/% 10000L) %% 100L)
  if (!identical(u$country_rast[dpos], d_cr) ||
      !identical(u$biome_raster[dpos], d_br)) {
    stop("Decomposed donor country/biome disagree with the values read at the ",
         "centre cell.")
  }

  # gid_0 from country_rast, never from the registry: see the crosswalk note.
  u$gid_0 <- cw$gid_0[match(u$country_rast, cw$country_rast)]
  if (anyNA(u$gid_0)) {
    stop(sprintf("%s units have a country_rast absent from the crosswalk.",
                 fmt_n(sum(is.na(u$gid_0)))))
  }
  n_reg_diff <- sum(u$gid_0[is_pa] != pa$gid_0, na.rm = TRUE)
  cat(sprintf(paste0("  gid_0 derived from country_rast; differs from the ",
                     "registry's first-pixel gid_0 for %s of %s PAs ",
                     "(multi-country PAs: %s)\n"),
              fmt_n(n_reg_diff), fmt_n(nrow(pa)),
              fmt_n(sum(pa$n_countries > 1L))))

  # THE COUNTRY CROSS-SECTION, keyed on the gid_0 just derived. A match() into a
  # 237-row table rather than a merge(), because a merge would reorder u and the
  # donor block positions are load-bearing everywhere below.
  #
  # KEYED PER UNIT, AND THE TWO ARMS OF A PA DO NOT ALWAYS AGREE. A donor's
  # gid_0 is the country of its CENTRE cell, and 2,574 of 2,855,224 donors
  # (0.09%, 171 PAs) sit in a different country than the PA they serve --
  # concentrated in donor_tier 2, which relaxes the stratum draw (11.5% of tier 2
  # against 0.077% of tier 1). Five countries reach the panel on donor rows only.
  #
  # SO A COUNTRY ATTRIBUTE READ OFF A DONOR ROW IS NOT THE PA'S. Everything
  # downstream takes it off the PA row for exactly that reason.
  #
  # This does not restrict the merge: every one of the 144 panel countries has a
  # countryvars row, which the assertion below is what establishes.
  cvi <- match(u$gid_0, as.character(country_vars$gid_0))
  if (anyNA(cvi)) {
    absent <- sort(unique(u$gid_0[is.na(cvi)]))
    stop(sprintf(paste0(
      "%s of %s panel countries have no countryvars row (%s). Halting rather ",
      "than writing %d all-NA columns, which would read as a coverage problem ",
      "rather than the missing join key it is."),
      fmt_n(length(absent)), fmt_n(length(unique(u$gid_0))),
      paste(head(absent, 5), collapse = ", "), length(cv_cols)))
  }
  for (v in cv_cols) u[[v]] <- country_vars[[v]][cvi]
  cat(sprintf("  PASS: every panel country has a countryvars row | %d columns attached\n",
              length(cv_cols)))

  # Area-weighted covariate means over the whole unit.
  for (v in mlist) u[[v]] <- cov_mean[, v]

  # PA-level attributes INHERITED BY DONORS. They describe the protected area the
  # donor stands in for, not the donor: a donor has no IUCN category and no WDPA
  # area. They are here so a heterogeneity split can be taken on the panel alone.
  u$size                  <- pa$size[expand_pa]
  u$iucn_class            <- pa$iucn_class[expand_pa]
  u$size_class            <- pa$size_class[expand_pa]
  u$n_strata              <- as.integer(pa$n_strata[expand_pa])
  u$n_countries           <- as.integer(pa$n_countries[expand_pa])
  u$share_in_home_stratum <- pa$share_in_home_stratum[expand_pa]
  u$n_donors              <- as.integer(pa$n_donors[expand_pa])
  u$eff_donors            <- pa$eff_donors[expand_pa]
  u$usable_built          <- as.integer(pa$usable_built[expand_pa])
  u$usable_light          <- as.integer(pa$usable_light[expand_pa])
  u$usable_settlement     <- as.integer(pa$usable_settlement[expand_pa])

  # The censored pre-record stock, as a time-invariant column. Named for its
  # year rather than "base" so it cannot be read as a panel-year observation.
  # It duplicates panel year 1985 and is kept anyway: a caller narrowing
  # year_min loses the row and keeps the column, and a baseline to condition on
  # has to outlive the frame it is a baseline for.
  u$s_settlement_1985 <- settle_base[, 1L]

  assert_unique(u$unit_id, "unit_id")
  if (nrow(u) != n_units) stop("Unit table row count mismatch.")

  # THE 57 DONORLESS PAs MUST BE PRESENT AS PA-ONLY UNITS. Dropping them would be
  # invisible -- every other count would still balance -- and would silently
  # remove protected areas from the registry the analysis is sized against.
  lonely <- pa$pa_uid[n_don_by_pa == 0L]
  if (!all(lonely * 101L %in% u$unit_id)) {
    stop("Some donorless PAs are missing from the unit table.")
  }
  cat(sprintf("  PASS: all %s donorless PAs present as PA-only units.\n",
              fmt_n(length(lonely))))

  # Low-cardinality character columns become factors ONCE, here, so every chunk
  # inherits identical global levels -- a chunk whose levels differ from the
  # Parquet schema's is a late and confusing failure. stratum_id is a factor to
  # save space: 4 bytes against 8, on every row.
  u$stratum_id <- factor(u$stratum_id)
  for (v in c("gid_0", "iucn_class", "size_class")) u[[v]] <- factor(u[[v]])
  cat(sprintf("  %s units x %d attributes | factors: stratum_id %d, gid_0 %d, iucn_class %d, size_class %d\n",
              fmt_n(nrow(u)), ncol(u), nlevels(u$stratum_id), nlevels(u$gid_0),
              nlevels(u$iucn_class), nlevels(u$size_class)))

  rm(d_sk, d_cr, d_br, cvi); invisible(gc())
}

############################
### year-level constants ###
############################
{
  year_vec <- as.integer(sort(PAPANEL_YEARS))
  ny       <- length(year_vec)

  built_idx  <- match(sort(PAPANEL_EPOCHS), year_vec)
  light_idx  <- match(sort(PAPANEL_LIGHT_YEARS), year_vec)
  settle_idx <- match(sort(PAPANEL_WSF_YEARS), year_vec)
  if (anyNA(built_idx) || anyNA(light_idx) || anyNA(settle_idx)) {
    stop("PAPANEL_EPOCHS / PAPANEL_LIGHT_YEARS / PAPANEL_WSF_YEARS contain ",
         "years outside PAPANEL_YEARS.")
  }

  observed_vec <- as.integer(year_vec %in% PAPANEL_EPOCHS)

  # Epoch index 1..7, NA in the 34 years built-up is not measured. match()
  # delivers both in one step and cannot drift from PAPANEL_EPOCHS. The NA is
  # what makes event_time_epoch the BUILT-UP AXIS rather than a 5-year binning
  # of the calendar.
  epoch_idx_vec <- match(year_vec, sort(PAPANEL_EPOCHS))

  era_vec <- factor(
    ifelse(!(year_vec %in% PAPANEL_LIGHT_YEARS), NA_character_,
           ifelse(year_vec <= LIGHT_SEAM_YEAR, "calDMSP", "simVIIRS")),
    levels = c("calDMSP", "simVIIRS")
  )

  ti_cols <- names(u)
  tv_cols <- c("year", "s_built", "built_observed", "s_light", "light_era",
               "s_settlement", "event_time", "event_time_epoch")
  papanel_col_order <- c("unit_id", "year",
                         setdiff(ti_cols, "unit_id"),
                         setdiff(tv_cols, "year"))

  cat(sprintf("\n  Panel years: %d-%d (%d) | %d unit attributes + %d time-varying = %d columns\n",
              min(year_vec), max(year_vec), ny, length(ti_cols),
              length(tv_cols), length(papanel_col_order)))
  cat(sprintf("  Panel rows:  %s x %d = %s\n", fmt_n(n_units), ny,
              fmt_n(as.numeric(n_units) * ny)))
}

############################
### chunk builder ##########
############################

# Validation runs on every chunk, whole, never sampled. All O(n) vectorised.
validate_chunk <- function(chunk, idx, n_u, label) {
  fail <- function(...) stop(sprintf("[%s] ", label), sprintf(...), call. = FALSE)

  if (nrow(chunk) != n_u * ny) {
    fail("chunk has %s rows, expected %s units x %d years = %s.",
         fmt_n(nrow(chunk)), fmt_n(n_u), ny, fmt_n(n_u * ny))
  }

  # s_built is NA in exactly the years built-up was not measured, plus wherever
  # the product observes nothing at all. Both directions matter: a value
  # off-epoch would be invented, an NA on-epoch a silent hole in the outcome.
  exp_na <- chunk$built_observed == 0L | chunk$n_built == 0L
  if (any(is.na(chunk$s_built) != exp_na)) {
    fail("s_built NA-ness disagrees with built_observed / n_built.")
  }

  # LIGHT'S GAP RUNS IN BOTH DIRECTIONS ON THIS PANEL, unlike on the pixel one:
  # the series starts in 1992 and the panel opens in 1985, so 1985-1991 are NA
  # at the front as 2019-2025 are at the back. `%in%` covers both without
  # naming either end, which is why the window is a set here and not a range.
  exp_na <- !(chunk$year %in% PAPANEL_LIGHT_YEARS) | chunk$n_light == 0L
  if (any(is.na(chunk$s_light) != exp_na)) {
    fail("s_light NA-ness disagrees with the light window / n_light.")
  }
  if (any(is.na(chunk$light_era) == (chunk$year %in% PAPANEL_LIGHT_YEARS))) {
    fail("light_era NA-ness disagrees with the light window.")
  }

  # Settlement closes in 2015 while the panel runs to 2025, so ten years of NA
  # are correct and expected. It opens WITH the panel, so unlike light there is
  # no gap at the front. Asserting it here is what stops the closing years being
  # read as zero settlement rather than as no observation.
  exp_na <- !(chunk$year %in% PAPANEL_WSF_YEARS) | chunk$n_settlement == 0L
  if (any(is.na(chunk$s_settlement) != exp_na)) {
    fail("s_settlement NA-ness disagrees with the WSF window / n_settlement.")
  }

  # THE BASELINE COLUMN AND THE YEAR-1985 ROW MUST AGREE. They are the same
  # quantity read from the same raster by two different code paths -- the
  # baseline pass and the panel collapse -- and nothing else compares them.
  # Exact, not tolerant: both sides are the same sum of the same doubles.
  b85 <- chunk$year == WSF_BASE_YEAR
  if (any(b85) &&
      !identical(chunk$s_settlement[b85], chunk$s_settlement_1985[b85])) {
    fail("s_settlement_1985 disagrees with s_settlement at year %d.",
         WSF_BASE_YEAR)
  }

  # event_time reconstructs from the chunk's OWN columns. This is a check on the
  # EXPANSION -- that year and pa_year_designated line up row by row -- not on
  # the arithmetic, which is trivially right.
  if (!identical(chunk$event_time, chunk$year - chunk$pa_year_designated)) {
    fail("event_time does not reconstruct from year and pa_year_designated.")
  }

  # event_time_epoch is defined on exactly the epoch rows and nowhere else.
  if (any(is.na(chunk$event_time_epoch) != (chunk$built_observed == 0L))) {
    fail("event_time_epoch is not defined on exactly the epoch rows.")
  }

  # Unit attributes must be constant within a unit. Four are checked, drawn from
  # four different sources -- the registry, the collapse, the centre pass and the
  # country cross-section -- so an expansion that used the wrong index shows up
  # wherever it happened.
  for (v in c("n", "n_light", "n_settlement", "pa_year_designated", "POL_cap")) {
    if (!identical(chunk[[v]], rep(u[[v]][idx], each = ny))) {
      fail("%s is not constant within unit_id.", v)
    }
  }

  invisible(TRUE)
}

build_chunk <- function(idx, label) {
  n_u    <- length(idx)
  n_rows <- n_u * ny
  expand <- rep(seq_len(n_u), each = ny)

  # (years x units) matrices: NA everywhere the series is not observed, values
  # laid into the rows for the observed years. as.vector() then reads
  # column-major, i.e. unit-major with years ascending inside each unit -- the
  # panel's natural order, obtained without sorting.
  bmat <- matrix(NA_real_, nrow = ny, ncol = n_u)
  bmat[built_idx, ] <- t(S_built[idx, , drop = FALSE])

  lmat <- matrix(NA_real_, nrow = ny, ncol = n_u)
  lmat[light_idx, ] <- t(S_light[idx, , drop = FALSE])

  smat <- matrix(NA_real_, nrow = ny, ncol = n_u)
  smat[settle_idx, ] <- t(S_settle[idx, , drop = FALSE])

  year_col  <- rep(year_vec, times = n_u)
  event_col <- year_col - rep(u$pa_year_designated[idx], each = ny)

  # The cohort in EPOCH units: the index of the first epoch AT OR AFTER
  # designation. findInterval(g - 1L, .) counts the epochs strictly below g, so
  # +1 is the first at or after it. Same form as merge.R and off the same
  # PANEL_EPOCHS, so the two cannot drift.
  g_epoch <- findInterval(u$pa_year_designated[idx] - 1L, sort(PAPANEL_EPOCHS)) + 1L
  epoch_event_col <- rep(epoch_idx_vec, times = n_u) - rep(g_epoch, each = ny)

  out <- lapply(u[idx, , drop = FALSE], function(col) col[expand])

  out$year             <- year_col
  out$s_built          <- as.vector(bmat)
  out$built_observed   <- rep(observed_vec, times = n_u)
  out$s_light          <- as.vector(lmat)
  out$light_era        <- rep(era_vec, times = n_u)
  out$s_settlement     <- as.vector(smat)
  out$event_time       <- event_col
  out$event_time_epoch <- epoch_event_col

  out <- structure(out[papanel_col_order],
                   class = "data.frame",
                   row.names = .set_row_names(n_rows))

  validate_chunk(out, idx, n_u, label)
  out
}

############################
### plan the chunks ########
############################
{
  cat("\n=== Planning chunks ===\n")

  # Boundaries fall on PA boundaries, so a PA and all of its donors land in one
  # chunk and therefore in adjacent row groups. Walk the PA blocks and cut once
  # the accumulated unit count would exceed the budget.
  chunk_plan <- list()
  cur_from <- 1L
  cur_n    <- 0L
  for (i in seq_len(nrow(pa))) {
    cur_n <- cur_n + blk_len[i]
    last  <- i == nrow(pa)
    if (cur_n >= PAPANEL_CHUNK_UNITS || last) {
      cur_to <- blk_start[i] + blk_len[i] - 1L
      chunk_plan[[length(chunk_plan) + 1L]] <- cur_from:cur_to
      cur_from <- cur_to + 1L
      cur_n    <- 0L
    }
  }
  if (sum(lengths(chunk_plan)) != n_units ||
      !identical(unlist(chunk_plan, use.names = FALSE), seq_len(n_units))) {
    stop("The chunk plan does not cover every unit exactly once, in order.")
  }
  cat(sprintf("  %d chunks, %s-%s units each (up to %s rows)\n",
              length(chunk_plan), fmt_n(min(lengths(chunk_plan))),
              fmt_n(max(lengths(chunk_plan))),
              fmt_n(max(lengths(chunk_plan)) * ny)))
}

############################
### write ##################
############################
{
  cat("\n=== Writing the panel ===\n")

  proto <- build_chunk(seq_len(min(50L, n_units)), "schema probe")
  papanel_schema <- Table$create(proto)$schema
  rm(proto); invisible(gc())

  t0 <- proc.time()
  written <- atomic_write_parquet_stream(
    chunk_fun = function(i) build_chunk(chunk_plan[[i]], sprintf("chunk %d", i)),
    n_chunks  = length(chunk_plan),
    schema    = papanel_schema,
    output_path    = paths$papanel,
    expected_rows  = as.numeric(n_units) * ny,
    progress_every = 1L
  )
  cat(sprintf("  %s (%.2f GB, %s rows, %s)\n", paths$papanel,
              file.size(paths$papanel) / 1024^3, fmt_n(written),
              elapsed_min(t0)))
  write_artifact_manifest(
    paths$papanel,
    producer = "code/paurban.data.papanel.R",
    inputs = list(
      padonors = padonors_fingerprint,
      unmatched = unmatched_fingerprint,
      countryvars = countryvars_fingerprint,
      built = lapply(built_paths, file_fingerprint, algorithm = "stat"),
      light = lapply(light_paths, file_fingerprint, algorithm = "stat"),
      settlement_manifest = file_fingerprint(paths$settlement_grids_manifest,
                                             "md5")
    ),
    contract = list(
      rows = written, columns = papanel_col_order,
      years = PAPANEL_YEARS, built_years = PAPANEL_EPOCHS,
      light_years = PAPANEL_LIGHT_YEARS,
      settlement_years = PAPANEL_WSF_YEARS
    )
  )
}

############################
### coverage report ########
############################
{
  cat("\n=== Coverage report ===\n")

  # Per PA: what its pool looks like once outcomes are on it. A DIAGNOSTIC, so it
  # goes to data/tmp/ -- results/ is for results.
  don_of <- rep(seq_len(nrow(pa)), times = n_don_by_pa)
  agg <- function(x) {
    v <- rep(NA_real_, nrow(pa))
    s <- tapply(x, don_of, mean, na.rm = TRUE)
    v[as.integer(names(s))] <- s
    v
  }
  b_last <- ncol(S_built)
  l_last <- ncol(S_light)
  s_last <- ncol(S_settle)

  # Per OBSERVED cell, never per cell: dividing a sum taken over n_obs cells by
  # the unit's full cell count would report a unit that is half unobserved as
  # half as developed. NA rather than NaN where nothing was observed.
  per_obs <- function(s, n) ifelse(n > 0L, s / n, NA_real_)

  rep_df <- data.frame(
    pa_uid             = pa$pa_uid,
    wdpaid             = pa$wdpaid,
    gid_0              = as.character(u$gid_0[blk_start]),
    pa_year_designated = pa$pa_year_designated,
    n_cells            = pa$n_pixels_eligible,
    n_donors           = n_don_by_pa,
    cover_built_pa     = n_obs$built[blk_start] / pa$n_pixels_eligible,
    cover_light_pa     = n_obs$light[blk_start] / pa$n_pixels_eligible,
    cover_light_donor  = agg(n_obs$light[dpos] / n_cells_unit[dpos]),
    built_last_pa      = per_obs(S_built[blk_start, b_last], n_obs$built[blk_start]),
    built_last_donor   = agg(per_obs(S_built[dpos, b_last], n_obs$built[dpos])),
    light_last_pa      = per_obs(S_light[blk_start, l_last], n_obs$light[blk_start]),
    light_last_donor   = agg(per_obs(S_light[dpos, l_last], n_obs$light[dpos])),
    settle_last_pa     = per_obs(S_settle[blk_start, s_last], n_obs$settlement[blk_start]),
    settle_last_donor  = agg(per_obs(S_settle[dpos, s_last], n_obs$settlement[dpos])),
    stringsAsFactors = FALSE
  )
  for (v in mlist) {
    rep_df[[paste0("d_", v)]] <- agg(cov_mean[dpos, v]) - cov_mean[blk_start, v]
  }

  # The four composite moderators, per PA. Coverage RELATIVE TO THE REGISTRY:
  # countryvars.R cannot compute it -- it never sees which countries hold a PA --
  # so it belongs here, at the merge, exactly as merge.R computes the pixel
  # panel's. An NA here is a gap in the source, never a failed join: the join was
  # asserted complete above.
  for (v in countryvar_index_names) rep_df[[v]] <- u[[v]][blk_start]
  cv_na <- vapply(countryvar_index_names,
                  function(v) sum(is.na(rep_df[[v]])), integer(1))
  cv_pa_countries <- length(unique(rep_df$gid_0))
  cat(sprintf("  Composite moderators, PAs with NA: %s (of %s PAs in %s countries)\n",
              paste(sprintf("%s %s", countryvar_index_names, fmt_n(cv_na)),
                    collapse = " | "),
              fmt_n(nrow(rep_df)), fmt_n(cv_pa_countries)))

  # Every number in the header is COMPUTED. Hardcoding the ones measured on this
  # run is how a header goes stale the first time a parameter changes.
  w  <- pa$n_pixels_eligible
  wm <- function(x) sum(x * w, na.rm = TRUE) / sum(w[!is.na(x)])
  hdr <- paste0(
    "# paurban.data.papanel.R | PA-level panel coverage. DIAGNOSTIC, not a result. ",
    "One row per PA; the _donor columns are means over that PA's donors, and the ",
    "d_* columns are donor-minus-PA covariate gaps. ",
    "DONORS ARE MORE DEVELOPED THAN THE PAs THEY SERVE: pixel-weighted, ",
    sprintf("%s averages %.0f m2/cell on donors against %.0f on PA cells (%.1fx), ",
            names(built_paths)[b_last], wm(rep_df$built_last_donor),
            wm(rep_df$built_last_pa),
            wm(rep_df$built_last_donor) / wm(rep_df$built_last_pa)),
    sprintf("and %s %.2f against %.2f DN. ", names(light_paths)[l_last],
            wm(rep_df$light_last_donor), wm(rep_df$light_last_pa)),
    sprintf("%s averages %.0f m2/cell on donors against %.0f on PA cells (%.1fx). ",
            names(settle_paths)[s_last], wm(rep_df$settle_last_donor),
            wm(rep_df$settle_last_pa),
            wm(rep_df$settle_last_donor) / wm(rep_df$settle_last_pa)),
    "That is expected -- padonors.R matched donors on STRATUM AND AREA ONLY, not ",
    "on the eight matching covariates -- and it is why the d_* gaps are here; it ",
    "is a screening problem for the analysis, not a defect in the pool. ",
    "DO NOT take an unweighted mean of anything in this file: ",
    sprintf("%.0f%% of PAs are 1-3 cells and hold %.1f%% of the cell mass. ",
            100 * mean(w <= 3L), 100 * sum(w[w <= 3L]) / sum(w)),
    "Settlement is PRESENT as a stock (s_settlement, 1985-2015, NA after), and ",
    "IT IS WHY THIS PANEL OPENS SEVEN YEARS BEFORE THE PIXEL PANEL: the year ",
    "axis is PAPANEL_YEARS (1985-2025), so light is NA in 1985-1991 as well as ",
    "after 2018. s_settlement_1985 duplicates panel year 1985 as a ",
    "time-invariant covariate, so it survives a narrowed year_min; it is the ",
    "censored pre-record stock and never an outcome. THE FLOW IS NOT A COLUMN: ",
    "difference s_settlement within unit_id, which yields a series from 1986, ",
    "1985 being a stock rather than a year of growth. ",
    sprintf(paste0("THE COUNTRY CROSS-SECTION RIDES ON THE PANEL: all %d ",
                   "countryvars columns are merged on gid_0 here, at the data ",
                   "stage, so no analysis script joins them. "),
            length(cv_cols)),
    sprintf(paste0("Country-variable source vintage %s; its producer manifest ",
                   "is validated before the panel is built, and this panel's ",
                   "own manifest records the exact input fingerprint. "),
            format(file.mtime(paths$countryvars), "%Y-%m-%d %H:%M")),
    sprintf("PAs with a missing composite moderator: %s.",
            paste(sprintf("%s %d", countryvar_index_names, cv_na),
                  collapse = ", "))
  )
  dir.create(dirname(paths$papanel_report), recursive = TRUE, showWarnings = FALSE)
  report_tmp <- tempfile(pattern = paste0(".", basename(paths$papanel_report), "."),
                         tmpdir = dirname(paths$papanel_report), fileext = ".csv")
  writeLines(hdr, report_tmp)
  suppressWarnings(write.table(rep_df, report_tmp, sep = ",",
                               row.names = FALSE, qmethod = "double",
                               append = TRUE))
  atomic_rename(report_tmp, paths$papanel_report)
  cat(sprintf("  %s (%.1f KB)\n", paths$papanel_report,
              file.size(paths$papanel_report) / 1024))
  cat(sprintf("  Donor/PA ratio, pixel-weighted: built %.2fx | light %.2fx | settlement %.2fx\n",
              wm(rep_df$built_last_donor) / wm(rep_df$built_last_pa),
              wm(rep_df$light_last_donor) / wm(rep_df$light_last_pa),
              wm(rep_df$settle_last_donor) / wm(rep_df$settle_last_pa)))
}

############################
### summary ################
############################
{
  cat("\n=== PAPANEL SUMMARY ===\n")
  cat(sprintf("  Units:       %s (%s PAs + %s donors)\n", fmt_n(n_units),
              fmt_n(nrow(pa)), fmt_n(nrow(donor))))
  cat(sprintf("  Years:       %d-%d (%d)\n", min(year_vec), max(year_vec), ny))
  cat(sprintf("  Rows:        %s\n", fmt_n(as.numeric(n_units) * ny)))
  cat(sprintf("  Columns:     %d\n", length(papanel_col_order)))
  cat(sprintf("  Cells summed:%s slots over %s distinct cells\n",
              fmt_n(EXPECT_SLOTS), fmt_n(EXPECT_UNION)))
  cat(sprintf("  Artifact:    %.2f GB\n", file.size(paths$papanel) / 1024^3))
  cat(sprintf("  Total:       %s\n", elapsed_min(t_start)))
  cat("\nDone.\n")
}
