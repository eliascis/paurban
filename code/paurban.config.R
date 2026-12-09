#####################################################
### paurban.config.R ################################
### Shared configuration for the pipeline ###########
#####################################################
#
# Purpose: THE config. Paths, grid constants, product time axes, column groups
#          and shared helpers for every paurban.data.*.R script, plus the sample
#          definitions, the estimand, the inference helpers and the figure
#          conventions every paurban.analysis*.R script uses. Sourced, never run
#          standalone.
#
# Layout:  paths | grid and raster contracts | data products and their axes |
#          I/O, manifest and assertion helpers | the PA-level branch (donor
#          pool, samples, estimand) | regression and figure conventions |
#          artifact contracts
#
# Usage:   source("code/paurban.config.R")   # from the project root
#
# Input:   none
#
# Output:  none (definitions only)
#


suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(fst)
  library(terra)
  # The PA-level panel is Parquet, not fst: write_fst() has no append mode, and
  # arrow's ParquetFileWriter appends row groups, so the panel is written a
  # chunk at a time.
  library(arrow)
})

# Progress bars are meaningless in a piped log and shred the output.
terraOptions(progress = 0)

#################################
### paths #######################
#################################

# The two roots outside this project. `pathreat_root` is the sister project's
# tree, which provides the pixel universe and the boundary layers;
# `database_root` holds the raw rasters that are read in place (nightlights,
# WSF Evolution). The defaults suit a clone with pathreat beside it and the
# rasters under data/external/database. Any other layout sets the two
# variables in the environment, or in an untracked `paurban.local.env` at the
# project root (lines of the form NAME=value), which is read here.
if (file.exists("paurban.local.env")) readRenviron("paurban.local.env")
pathreat_root <- Sys.getenv("PAURBAN_PATHREAT_ROOT", "../pathreat")
database_root <- Sys.getenv("PAURBAN_DATABASE_ROOT", "data/external/database")

paths <- list(
  # --- external inputs ---
  # The pixel universe of protected and unprotected land -- pathreat's own
  # matching input (paths$data_unmatched there). Staged whole; it is the
  # geometry/covariate input to padonors.R and papanel.R.
  pathreat_unmatched = file.path(
    pathreat_root, "data/store/pathreat.data.merge.unmatched.fst"
  ),
  # Read-only. pathreat fingerprints its own matching input, so staging can
  # prove that this manifest, whose strata padonors.R validates against,
  # describes the staged unmatched file.
  pathreat_matching_manifest = file.path(
    pathreat_root, "data/store/pathreat.data.matching.manifest.Rds"
  ),
  # Attribute authority used to attach WDPA ownership to the fitted PA pair
  # panel. The query reads SITE_ID and OWN_TYPE only, never polygon geometry.
  pathreat_wdpa_union = file.path(
    pathreat_root, "data/store/pathreat.data.wdpa.union.poly.gpkg"
  ),
  # Staged copy of the unmatched universe, and its manifest.
  unmatched          = "data/external/pathreat.data.merge.unmatched.fst",
  unmatched_manifest = "data/store/paurban.data.unmatched.manifest.Rds",

  # Harmonized annual nightlights, staged by paurban.data.external.R from the
  # raw-data root.
  light_source_dir = file.path(
    database_root, "nightlight/Xuecao-Li/9828827"
  ),
  light_manifest   = "data/store/paurban.data.light.manifest.Rds",

  # World Settlement Footprint Evolution, read straight from the raw-data root
  # -- NOT staged into data/external/. It is a single 5.7 GB file. The manifest
  # below fingerprints it in place; paurban.data.settlement.R warps it to
  # data/tmp/ and never writes back to the source.
  wsf_source = file.path(
    database_root, "built-up/DLR-WSF/WSFevolution_cog.tif"
  ),
  wsf_manifest     = "data/store/paurban.data.wsf.manifest.Rds",

  built_dir        = "data/external/built",
  pop_dir          = "data/external/GHS_POP",
  smod_dir         = "data/external/GHS_SMOD",
  light_dir        = "data/external/light",
  countryvar_dir   = "data/external/TO_USE",

  # --- pipeline artifacts ---
  settlement_grids_manifest =
    "data/store/paurban.data.settlement.grids.manifest.Rds",
  countryvars      = "data/store/paurban.data.countryvars.fst",

  # The PA-level donor pool. ONE uncompressed RDS holding a nested list -- see
  # the donor pool section below for why uncompressed and why nested. Built by
  # paurban.data.padonors.R, which depends only on the staged unmatched file.
  padonors         = "data/store/paurban.data.padonors.rds",
  padonors_report  = "results/paurban.data.padonors.feasibility.csv",
  padonors_chunks  = "data/tmp/padonors.chunks",

  # The PA-level panel: the donor pool with outcomes on it. ONE Parquet file,
  # built by paurban.data.papanel.R. Every unit attribute RIDES ON THE PANEL,
  # repeated across all years, which is what makes this a single unified
  # artifact rather than a panel plus a registry to join. A plain read is
  # arrow::open_dataset(paths$papanel); a read that DEFINES A SAMPLE goes
  # through load_papanel_sample(), which is the one place the restrictions, the
  # analytical frame and the cohort rule are written down.
  #
  # The coverage report is a DIAGNOSTIC and goes to data/tmp/, not results/.
  papanel          = "data/store/paurban.data.papanel.parquet",
  papanel_report   = "data/tmp/papanel.coverage.csv",

  # --- output directories ---
  store_dir        = "data/store",
  tmp_dir          = "data/tmp",
  results_dir      = "results",
  figures_dir      = "pub/figures",
  tables_dir       = "pub/tables"
)

##############################################################
### GRID AND RASTER CONTRACTS ################################
##############################################################

#################################
### grid parameters #############
#################################

# All GHSL products staged in data/external/ share one grid, which is NOT the
# pathreat grid (38000 x 20000, extent +/-19,000,000 x +/-10,000,000). The two
# are co-registered: the x offset (959,000 m) and y offset (1,000,000 m) are
# exact multiples of the 1-km cell, so a pathreat cell corner is also a GHSL
# cell corner. Extraction is therefore a pure coordinate lookup -- no
# resampling, no reprojection.
grid_ncols <- 36082L
grid_nrows <- 18000L
grid_xmin  <- -18041000
grid_xmax  <-  18041000
grid_ymin  <-  -9000000
grid_ymax  <-   9000000
grid_res   <- 1000
grid_crs   <- "ESRI:54009"

# pathreat's (x, y) are UPPER-LEFT CELL CORNERS, not centroids
# (see pathreat/code/pathreat.data.rasterbase.R). Centroids are offset by
# (+res/2, -res/2). Never pass raw corners to terra -- boundary points resolve
# by a convention that is correct today and fragile to floating point.
grid_res_half <- grid_res / 2

# Destination cells are exactly grid_res^2 in area everywhere on the map,
# because Mollweide is an equal-area projection. That constant is what lets the
# density round trip in ensure_on_grid() end in a single multiplication instead
# of a second area raster.
dst_cell_area <- grid_res^2

# Canonical grid template. Derived from an actual staged raster rather than
# constructed from constants, so the geometry comes from the data itself and
# the CRS is read from the file's embedded WKT (no proj.db lookup required).
# The constants above are the contract; this function asserts the file honours
# them, which also catches a corrupt or swapped template.
grid_template_path <- "data/external/built/built_2000.tif"

ghsl_grid <- function(template = grid_template_path) {
  if (!file.exists(template)) {
    stop("Grid template not found: ", template)
  }
  g <- rast(template)
  e <- as.vector(ext(g))

  mismatch <- c(
    if (nrow(g) != grid_nrows) sprintf("nrows %d != %d", nrow(g), grid_nrows),
    if (ncol(g) != grid_ncols) sprintf("ncols %d != %d", ncol(g), grid_ncols),
    if (e[["xmin"]] != grid_xmin) sprintf("xmin %g != %g", e[["xmin"]], grid_xmin),
    if (e[["xmax"]] != grid_xmax) sprintf("xmax %g != %g", e[["xmax"]], grid_xmax),
    if (e[["ymin"]] != grid_ymin) sprintf("ymin %g != %g", e[["ymin"]], grid_ymin),
    if (e[["ymax"]] != grid_ymax) sprintf("ymax %g != %g", e[["ymax"]], grid_ymax)
  )
  if (length(mismatch) > 0L) {
    stop("Grid template does not match the contract in paurban.config.R:\n  ",
         paste(mismatch, collapse = "\n  "))
  }
  g
}

#################################
### grid resolution #############
#################################

# Return a path to `src` expressed on the project grid, warping it if needed.
#
# Rasters already on the grid are returned unchanged at zero cost -- the common
# case. For anything else:
#
#   extensive = TRUE  (a COUNT, e.g. persons per cell)
#     Counts cannot be averaged across projections. Source cells shrink toward
#     the poles (854,797 m2 at the equator, 90,615 m2 at 84N -- a 9.4x spread)
#     while Mollweide cells are equal-area, so "persons per cell" means
#     something different in every source row. Three steps:
#       1. divide by each source cell's true area -> persons per m2 (INTENSIVE)
#       2. gdalwarp -r average, which is correct for an intensive quantity
#       3. multiply by dst_cell_area -> counts again
#     Mass conservation is then verified against the source total.
#
#   extensive = FALSE (a RATE, e.g. radiance)
#     Warped directly with -r average; no density round trip. This is the path
#     nighttime lights take: a DN is an index, not a count, so there is no mass
#     to conserve and averaging it directly is the correct operation.
#
# gdalwarp's own -r sum would do the extensive case in one step and is the
# textbook answer, but it is unusable at this size: measured at ~0.15% progress
# after 21 minutes at 100% CPU and 16 GB RSS, extrapolating to days. The same
# warp with -r average takes 12 seconds.
#
# clear_na_flag / dst_nodata exist because sources need opposite behaviour and
# the difference is not cosmetic:
#
#   defaults           A source whose declared NoData is an ordinary value (a
#                      population raster declaring 255) must NOT have it
#                      honoured. The grid is global, so nothing is left
#                      unpainted.
#   lights             The light rasters stop at 75N/65S. With -dstnodata None
#                      gdalwarp initialises the uncovered rows to 0, and 0 in a
#                      DN layer means "dark", not "unobserved" -- it would code
#                      the Arctic as genuinely unlit. "nan" makes those cells
#                      NA so the gap is visible and assertable downstream.
#
# Intermediates are written to data/tmp/ and are KEPT, with skip-if-exists on
# each stage, so a re-run costs nothing. Nothing here deletes anything.
#
# Lives here rather than in a data script because several stages need it, and
# only config.R is on every script's path.
ensure_on_grid <- function(src, label, extensive = TRUE,
                           clear_na_flag = TRUE, dst_nodata = "None") {

  if (!file.exists(src)) stop("Source raster not found: ", src)

  r <- rast(src)
  template <- ghsl_grid()
  already_aligned <- isTRUE(compareGeom(
    r, template, crs = TRUE, ext = TRUE, rowcol = TRUE, res = TRUE,
    stopOnError = FALSE, messages = FALSE
  ))
  rm(template)
  if (already_aligned) {
    rm(r)
    return(src)                       # already aligned -- no work to do
  }

  cat(sprintf("\n  --- %s is off-grid: %d x %d, resolving ---\n",
              label, nrow(r), ncol(r)))
  cat(sprintf("      source: %g deg (lonlat)  ->  target: %d x %d @ %g m Mollweide\n",
              res(r)[1], grid_nrows, grid_ncols, grid_res))
  rm(r)

  density_path <- file.path(paths$tmp_dir, sprintf("%s.density.tif", label))
  warped_dens_path <- file.path(paths$tmp_dir,
                                sprintf("%s.density.projgrid.tif", label))
  out_path <- file.path(paths$tmp_dir, sprintf("%s.projgrid.tif", label))
  contract_path <- paste0(out_path, ".contract.Rds")
  manifest_path <- paste0(out_path, ".manifest.Rds")

  # Content, parameters and complete destination geometry are all cache keys.
  # Hashing is paid only for an off-grid source and is small beside the warp it
  # protects. A cache without this contract is deliberately not adopted.
  source_contract <- file_fingerprint(src, "md5")
  # MD5 is the content key. Do not make a harmless mtime-only Box sync invalidate
  # an otherwise byte-identical multi-gigabyte warp cache.
  source_contract$mtime <- NULL
  contract <- list(
    contract_version = "paurban_ensure_on_grid_v2",
    source            = source_contract,
    label             = label,
    extensive         = isTRUE(extensive),
    clear_na_flag     = isTRUE(clear_na_flag),
    dst_nodata        = as.character(dst_nodata),
    resampling        = "average",
    grid              = list(crs = grid_crs, nrow = grid_nrows,
                             ncol = grid_ncols,
                             extent = c(grid_xmin, grid_xmax,
                                        grid_ymin, grid_ymax),
                             resolution = grid_res)
  )

  rebuild_output <- FALSE
  if (file.exists(out_path)) {
    if (!file.exists(manifest_path)) {
      cat("      untrusted legacy cache has no manifest; regenerating atomically.\n")
      rebuild_output <- TRUE
    } else {
      got <- readRDS(manifest_path)
      if (!identical(got$contract, contract)) {
        cat("      cached raster has a different source or warp contract; ",
            "regenerating atomically.\n", sep = "")
        rebuild_output <- TRUE
      } else {
        validate_file_fingerprint(out_path, got$output,
                                  paste0(label, " cached grid raster"))
        assert_project_grid(out_path, paste0(label, " cached grid raster"))
        cat("      fingerprinted on-grid cache matches source and warp contract — skipping.\n")
        return(out_path)
      }
    }
  }

  intermediates <- if (extensive) c(density_path, warped_dens_path) else
    character(0)
  intermediates <- intermediates[file.exists(intermediates)]
  if (length(intermediates) > 0L) {
    if (!file.exists(contract_path) ||
        !identical(readRDS(contract_path), contract)) {
      stop("Untrusted intermediate cache exists for ", label, ":\n  ",
           paste(intermediates, collapse = "\n  "),
           "\n  Move it aside and rerun; existence alone is not provenance.")
    }
  } else {
    atomic_save_rds(contract, contract_path)
  }

  # gdalwarp is only required when a warp is actually needed, so the check
  # lives here rather than at the top of the script -- otherwise this script
  # would fail on a machine without GDAL even when every layer is on-grid.
  if (!nzchar(Sys.which("gdalwarp"))) {
    stop("gdalwarp not found on PATH, but ", label, " needs warping.\n",
         "  Install GDAL (brew install gdal), or stage an on-grid version of ",
         "the raster.")
  }

  src_r <- rast(src)
  if (clear_na_flag) {
    # See the note above: this is for a source whose declared NoData is an
    # ordinary value. Do NOT do this to a sensor product whose sentinel is real.
    NAflag(src_r) <- NA
  }

  warp_input <- src

  if (extensive) {
    ## --- step 1: counts -> density (persons per m2) ---
    cat("      [1/3] converting counts to density...\n")
    t0 <- proc.time()
    if (file.exists(density_path)) {
      cat("            cached density raster found — skipping.\n")
      tryCatch(rast(density_path), error = function(e) {
        stop("Cached density raster is unreadable: ", density_path)
      })
    } else {
      area_r <- cellSize(src_r, unit = "m", transform = FALSE)
      cat(sprintf("            source cell area: %s m2 (max) .. %s m2 (min)\n",
                  fmt_n(round(max(minmax(area_r)))),
                  fmt_n(round(min(minmax(area_r))))))
      dens_r <- src_r / area_r
      atomic_write_raster(
        dens_r, density_path, datatype = "FLT8S",
        gdal = c("COMPRESS=DEFLATE", "BIGTIFF=YES")
      )
      cat(sprintf("            wrote %s (%.2f GB) in %s\n",
                  basename(density_path),
                  file.size(density_path) / 1024^3, elapsed_min(t0)))
      rm(area_r, dens_r); invisible(gc())
    }
    warp_input <- density_path
  }

  ## --- step 2: warp onto the project grid ---
  cat(sprintf("      [%s] warping to the project grid (-r average)...\n",
              if (extensive) "2/3" else "1/2"))
  warp_output <- if (extensive) warped_dens_path else out_path

  if (file.exists(warp_output) && !rebuild_output) {
    cat("            cached warp found — skipping.\n")
    assert_project_grid(warp_output, paste0(label, " cached warp"))
  } else {
    temporary_warp <- tempfile(
      pattern = paste0(".", basename(warp_output), "."),
      tmpdir = dirname(warp_output), fileext = ".tif"
    )
    on.exit(unlink(temporary_warp), add = TRUE)
    args <- c(
      "-overwrite", "-multi", "-wo", "NUM_THREADS=ALL_CPUS",
      "-t_srs", shQuote("+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"),
      # format() with scientific = FALSE: R would otherwise render the extent
      # as "-9e+06", which GDAL parses but which is needlessly ambiguous in
      # logs and in any command a reader copies out of them.
      "-te", format(c(grid_xmin, grid_ymin, grid_xmax, grid_ymax),
                    scientific = FALSE, trim = TRUE),
      "-ts", format(c(grid_ncols, grid_nrows), scientific = FALSE, trim = TRUE),
      "-r", "average",
      "-srcnodata", "None", "-dstnodata", dst_nodata,
      "-ot", if (extensive) "Float64" else "Float32",
      "-co", "COMPRESS=DEFLATE", "-co", "BIGTIFF=YES",
      "-wm", "2048",
      shQuote(warp_input), shQuote(temporary_warp)
    )
    t0 <- proc.time()
    status <- system2("gdalwarp", args, stdout = TRUE, stderr = TRUE)
    exit_code <- attr(status, "status")
    if (!is.null(exit_code) && exit_code != 0L) {
      cat(paste(utils::tail(status, 20), collapse = "\n"), "\n")
      stop("gdalwarp failed for ", label, " (exit ", exit_code, ")")
    }
    assert_project_grid(temporary_warp, paste0(label, " candidate warp"))
    atomic_rename(temporary_warp, warp_output)
    cat(sprintf("            warped in %s\n", elapsed_min(t0)))
  }

  if (extensive) {
    ## --- step 3: density -> counts on the equal-area destination grid ---
    cat("      [3/3] converting density back to counts...\n")
    t0 <- proc.time()
    warped_dens <- rast(warped_dens_path)
    counts <- warped_dens * dst_cell_area
    atomic_write_raster(
      counts, out_path, datatype = "FLT4S",
      gdal = c("COMPRESS=DEFLATE", "BIGTIFF=YES")
    )
    cat(sprintf("            wrote %s in %s\n", basename(out_path),
                elapsed_min(t0)))
    rm(warped_dens, counts); invisible(gc())
  }

  ## --- validate ---
  # Runs only on a fresh warp, not on the cached path: it needs a full
  # global(sum) pass over the source, and re-paying that to re-verify an
  # unchanged file is not worth it. The geometry check is cheap and always run.
  cat("      --- validating ---\n")
  dst_r <- rast(out_path)

  assert_project_grid(dst_r, paste0(label, " resolved raster"))
  cat(sprintf("            full geometry %d x %d  PASS\n",
              nrow(dst_r), ncol(dst_r)))

  if (extensive) {
    # The real test of the density round trip: total population must survive
    # it. Averaging raw counts instead would fail here loudly.
    src_total <- as.numeric(global(src_r, "sum", na.rm = TRUE))
    dst_total <- as.numeric(global(dst_r, "sum", na.rm = TRUE))
    rel_diff <- abs(dst_total - src_total) / src_total

    cat(sprintf("            source total:  %.4e\n", src_total))
    cat(sprintf("            warped total:  %.4e\n", dst_total))
    cat(sprintf("            relative diff: %.3f%%\n", 100 * rel_diff))

    if (rel_diff > 0.01) {
      stop(sprintf(
        "Warping %s changed the total by %.2f%% (> 1%%). The density round trip ",
        label, 100 * rel_diff
      ), "should conserve mass; check the resampling method and target extent.")
    }
    cat("            PASS: total conserved within 1%.\n")
  }

  # Band statistics: terra can only read min/max that someone wrote into the
  # file. On the extensive path step 3 writes out_path through writeRaster(),
  # which stores them; on the rate path out_path comes straight out of gdalwarp,
  # which does not, so minmax() returns the Inf/-Inf placeholder. The previous
  # unconditional `min(minmax(dst_r)) < 0` therefore read -Inf as a negative
  # value and aborted every rate warp -- the first thing the light layer hit.
  # compute = TRUE costs one pass and is only paid when the stats are absent.
  dst_range <- suppressWarnings(minmax(dst_r))
  if (!all(is.finite(dst_range))) {
    dst_range <- minmax(dst_r, compute = TRUE)
  }
  cat(sprintf("            value range:   %.4g .. %.4g\n",
              dst_range[1], dst_range[2]))

  if (dst_range[1] < 0) {
    stop("Warped ", label, " contains negative values (min ", dst_range[1],
         ") -- likely an unmasked nodata sentinel in the source.")
  }

  cat(sprintf("            output: %s (%.0f MB)\n", out_path,
              file.size(out_path) / 1024^2))
  atomic_save_rds(
    list(contract = contract, output = file_fingerprint(out_path, "stat")),
    manifest_path
  )
  rm(src_r, dst_r); invisible(gc())

  out_path
}

#################################
### raster extraction ###########
#################################

# Extract raster values at pre-computed cell indices.
#
# Reading scattered cells from a 36082 x 18000 tiled GeoTIFF is dominated by
# block seeks, so cells are sorted ascending (sequential block access) and read
# in chunks, then restored to the caller's order. This is the fast path pathreat uses
# in pathreat.data.species-count.R, generalised.
extract_at_cells <- function(raster_path, cell_id, chunk_size = 2000000L,
                             label = basename(raster_path)) {
  if (!file.exists(raster_path)) {
    stop("Raster not found: ", raster_path)
  }
  r <- rast(raster_path)

  # Cell-index extraction is meaningful only under the complete grid geometry.
  # Equal dimensions are not enough: a shifted extent or wrong CRS returns
  # plausible values from the wrong places.
  tryCatch(
    assert_project_grid(r, label),
    error = function(e) stop(
      conditionMessage(e), "\n  Source: ", raster_path,
      "\n  Resolve it through ensure_on_grid() before extracting.",
      call. = FALSE
    )
  )

  out <- rep(NA_real_, length(cell_id))
  valid <- which(!is.na(cell_id))
  if (length(valid) == 0L) {
    warning("No valid cells for ", label)
    return(out)
  }

  ord <- valid[order(cell_id[valid])]
  n_chunks <- ceiling(length(ord) / chunk_size)
  t0 <- proc.time()

  for (i in seq_len(n_chunks)) {
    from <- (i - 1L) * chunk_size + 1L
    to   <- min(i * chunk_size, length(ord))
    idx  <- ord[from:to]
    out[idx] <- r[cell_id[idx]][, 1]
    if (i %% 2L == 0L || i == n_chunks) {
      cat(sprintf("      chunk %d/%d (%s cells)\n", i, n_chunks,
                  format(to, big.mark = ",")))
    }
  }

  cat(sprintf("    %s: %.1f min, %s NA (%.2f%%)\n", label,
              (proc.time() - t0)[3] / 60,
              format(sum(is.na(out)), big.mark = ","),
              100 * mean(is.na(out))))
  rm(r); gc()
  out
}

##############################################################
### DATA PRODUCTS AND THEIR AXES #############################
##############################################################

#################################
### GHSL built-up ###############
#################################

# Every GHSL built-up epoch staged locally. The epochs mark which panel years
# carry an observed built-up value; nothing is carried forward between them.
BUILT_EPOCHS <- c(1995L, 2000L, 2005L, 2010L, 2015L, 2020L, 2025L)

built_raster_path <- function(epoch) {
  if (epoch == 2025L) {
    file.path(paths$built_dir,
              "GHS_BUILT_S_E2025_GLOBE_R2023A_54009_1000_V1_0.tif")
  } else {
    file.path(paths$built_dir, sprintf("built_%d.tif", epoch))
  }
}

#################################
### nighttime lights ############
#################################

# Nighttime lights: the Li et al. (2020) harmonized global product, 1992-2018,
# staged into data/external/light/ by paurban.data.external.R.
#
#   Li, X., Zhou, Y., Zhao, M., Zhao, X. (2020). A harmonized global nighttime
#   light dataset 1992-2018. Scientific Data 7, 168.
#   doi:10.1038/s41597-020-0510-y   (figshare 9828827.v2)
#
# Chosen over the raw DMSP-OLS v4 archive that also sits in the database
# because DMSP stops in 2013; the harmonized series spans the whole window with
# no product splice. Two sensor eras share one DN scale:
#
#   1992-2013  Harmonized_DN_NTL_<year>_calDMSP.tif    inter-calibrated DMSP
#   2014-2018  Harmonized_DN_NTL_<year>_simVIIRS.tif   DMSP-like, simulated from VIIRS
#
# The era suffix is provenance, so staged files keep their original names and
# the resolver below accepts either. DN is an index on [0, 63], not a count --
# see LIGHT_DN_MAX and the extensive = FALSE contract in ensure_on_grid().
#
# Support is 75N to 65S (the rasters simply end there).
#
# THE WINDOW IS THE WHOLE PRODUCT, and both ends are hard limits, not choices:
# 1992 is where the DMSP-OLS record itself begins (the first composite is
# satellite F10, 1992) and 2018 is where this product ends. PA designations in
# this sample span 2001-2020, so 1992-2000 is nine years of clean
# pre-treatment, free of the seam, since everything before 2014 is calDMSP.
#
# Extending FORWARD past 2018 is not possible with this product and would mean
# splicing a second one on top of the calDMSP/simVIIRS break already inside the
# series. Don't, without deciding that explicitly.
LIGHT_YEARS <- 1992:2018

# The calDMSP/simVIIRS boundary. 2013 is published in BOTH eras and the value
# carried for 2013 is the calDMSP one, so the era test is `year <= 2013`.
# Crossing this boundary shifts mean DN -- an artefact of the convention change,
# not urbanisation. paurban.data.papanel.R stamps every panel row with its era.
LIGHT_SEAM_YEAR <- 2013L

# DMSP digital numbers saturate at 63. -r average over Byte DN cannot exceed
# the input maximum, so anything above this is a defect, not a bright city.
LIGHT_DN_MAX <- 63

# The product ships a 2013 overlap file in BOTH eras, specifically so the
# calDMSP/simVIIRS splice can be quantified. Used as a diagnostic only.
light_seam_path <- function(dir = paths$light_dir) {
  file.path(dir, "DN_NTL_2013_simVIIRS.tif")
}

# Resolve a staged year to its raster, whichever sensor era it belongs to.
# Returns NA_character_ when absent; the caller's presence check handles that.
light_raster_path <- function(year, dir = paths$light_dir) {
  hits <- Sys.glob(file.path(dir, sprintf("Harmonized_DN_NTL_%d_*.tif", year)))
  if (length(hits) != 1L) return(NA_character_)
  hits
}

# Sensor era for a given year, for logging and the seam diagnostic.
light_era <- function(year) if (year <= 2013L) "calDMSP" else "simVIIRS"

#################################
### settlement (WSF Evolution) ##
#################################

# World Settlement Footprint (WSF) Evolution, DLR / EOC, released 2021-11-01,
# CC BY 4.0. Annual global settlement extent 1985-2015 at 30 m, EPSG:4326.
# Marconcini, Metz-Marconcini, Esch & Gorelick (2021), GI_Forum 1:33-38,
# doi:10.1553/giscience2021_01_s33. Full provenance, licence and the DLR
# correspondence behind the caveats below:
#   research_supplements/database/built-up/DLR-WSF/README.txt
#
# A SECOND, INDEPENDENT URBANISATION OUTCOME. GHSL built-up and WSF measure the
# same construct from different sensors and different methods (Landsat-5/7
# temporal features into a Random Forest, versus GHSL's own classifier), so
# agreement between them is evidence and disagreement is a finding. WSF is also
# ANNUAL, where built is 5-yearly -- it is the only outcome here with real
# year-to-year variation.
#
# THE PIXEL VALUE IS A YEAR, NOT A QUANTITY. Each 30 m cell carries the year it
# was FIRST detected as settled; 0 means never settled. Two consequences that
# are easy to get wrong and expensive to get wrong:
#
#   1. The raster declares 0 as its NoData value, but 0 is a real observation
#      ("never settled"), not a gap. Any warp of this product must pass
#      -srcnodata None or it will average only the settled cells and return
#      ~1.0 wherever any settlement exists.
#   2. Averaging the year values themselves is meaningless. The series is built
#      by reclassifying to a CUMULATIVE BINARY mask per year -- settled iff
#      0 < value <= y -- and averaging that, which yields the settled share of
#      each 1-km cell. See paurban.data.settlement.R.
#
# ONE-WAY RATCHET. Because the value is the year of FIRST detection, settlement
# extent is monotonically non-decreasing by construction: it can never fall.
# Within-pixel variation comes entirely from new detection, never from loss, so
# the series tracks expansion but cannot track contraction. This is a design
# choice by DLR (settlement demolition is rare at Landsat resolution), not a
# defect, but it is a real restriction on what can be identified from it, and
# paurban.data.papanel.R asserts it on every unit.
#
# 1985 IS THE LEFT-CENSORED BASELINE, NOT A FIRST YEAR OF GROWTH. Value 1985
# does not mean "first detected in 1985" -- there was no Landsat coverage for
# that year at all. It means "already settled when the record opens", so it
# absorbs the entire built-up stock accumulated before 1985. In a 3000 x 3000
# window of the source over NW Europe, value 1985 is 52.7% of the settled
# pixels, against 1.2% for 1986 and comparable single-digit-percent increments
# for every later year.
#
#   CONSEQUENCE FOR IDENTIFICATION: over half the settlement in this series has
#   no detection date and is pre-treatment for every PA in the sample
#   (designations run 2001-2020). settlement_1985 is a stock to condition on,
#   never an outcome to explain. Growth from 1985 is the estimable quantity.
#
# Do NOT confuse this with DLR's published note that "given the unavailability
# of Landsat data for the year 1985, the corresponding estimated settlement
# extent is set equal to that of 1986". That statement is about the ADM0
# COUNTRY-STATISTICS table (settlement extent in km^2 per country), not about
# the raster. In the raster the two years are distinct.
#
# Support is 78N to 60S. NOTE THE SOUTHERN LIMIT IS TIGHTER THAN THE LIGHT
# SERIES' 65S.
#
# The window is the whole product and neither end is a choice. Extending forward
# past 2015 would mean splicing a different product onto a monotone series;
# don't, without deciding that explicitly.
WSF_YEARS <- 1985:2015

#################################
### the PA-level panel's axis ###
#################################

# THE PA-LEVEL PANEL OPENS IN 1985, where the WSF record opens. The panel is
# read by one estimator -- a synthetic control fitted per protected area
# against its own pseudo-PAs -- and what identifies that estimator is the
# length of the PRE-TREATMENT PATH. Designations run 2001-2020, so every year
# WSF covers before them is clean pre-treatment for every protected area in the
# registry.
#
# Measured on the fitted sample (cohorts <= 2015, the ones settlement observes
# treated), pre-treatment years per PA, min / median / max:
#
#   opening 1992    9 / 15 / 23     (where the light series opens)
#   opening 1985   16 / 22 / 30
#
# This does NOT make the weights identified -- ~100 donors against 22 periods
# still leaves an optimal face of the simplex, so LAMBDA_W in the SCM scripts
# is still what picks a point on it. It is simply the largest improvement
# available to that estimator.
#
# 1985 IS A REAL LEVEL BUT NOT A YEAR OF GROWTH. It is the left-censored stock
# of everything settled before the record opens (~52% of the 2015 total), so it
# is a legitimate first pre-period for a level outcome and the first FLOW year
# on this panel is 1986. See WSF_BASE_YEAR below.
PAPANEL_YEARS <- 1985:2025

# The derived vectors, declared once here so consumers do not recompute them.
PAPANEL_EPOCHS      <- intersect(PAPANEL_YEARS, BUILT_EPOCHS)
PAPANEL_LIGHT_YEARS <- intersect(PAPANEL_YEARS, LIGHT_YEARS)

# The WHOLE WSF product, 1985-2015, with no gap at the opening. The settlement
# gap runs in ONE direction only -- 2016-2025, panel years the product does not
# reach, which arrive as NA. Light has a two-directional gap: NA in 1985-1991
# before the series starts as well as in 2019-2025 after it ends.
PAPANEL_WSF_YEARS <- intersect(PAPANEL_YEARS, WSF_YEARS)

# The 1985 baseline rides on the PA panel as a time-invariant column as well as
# panel year 1985. Value 1985 is not a year of growth but the left-censored
# pre-1985 stock (see the block above), it is pre-treatment for every PA here,
# and the identification advice throughout this project is to condition on it.
WSF_BASE_YEAR <- 1985L

# Settled share of a 1-km cell can never exceed 1 before the m^2 conversion, and
# can never exceed the cell area after it. -r average over a 0/1 mask cannot
# exceed the input maximum, so anything above this is a defect -- almost
# certainly the source NoData=0 having been honoured -- not dense settlement.
WSF_SHARE_MAX <- 1

# The annual settlement mosaics on the PROJECT GRID, written by
# paurban.data.settlement.R. Float32 settled share per 1-km cell, 36082 x 18000
# Mollweide, one file per year, over every land tile.
#
# They are a dependency of the PA-level branch, not scratch:
# paurban.data.papanel.R reads them at the donor surface, which is why they
# live in data/store/ and why the accessor lives here rather than in the
# writing script.
#
# NA OUTSIDE 78N/60S IS CORRECT, not a coverage gap. WSF's support stops there
# -- tighter in the south than the light series' 65S -- and the warp writes NaN
# rather than 0 so "unobserved" cannot be read as "unsettled".
settlement_grid_raster <- function(year, dir = paths$store_dir) {
  file.path(dir, sprintf("paurban.data.settlement.grid.%d.tif", year))
}

#################################
### population layers ###########
#################################

# GHS_POP residential population counts for 2000, on the project grid. RAW
# source, read in place by paurban.data.pa.population.pressure.R. Nothing in
# data/external/ is ever written to by the pipeline.
pop_layers <- list(
  pop_2000 = file.path(paths$pop_dir,
    "GHS_POP_E2000_GLOBE_R2023A_54009_1000_V1_0",
    "GHS_POP_E2000_GLOBE_R2023A_54009_1000_V1_0.tif")
)

# GHS-SMOD (Degree of Urbanisation) on the project grid. RAW source, read in
# place by paurban.data.pa.urban.proximity.R; class 30 is the urban centre.
smod_layers <- list(
  smod_2000 = file.path(paths$smod_dir,
    "GHS_SMOD_E2000_GLOBE_R2023A_54009_1000_V2_0",
    "GHS_SMOD_E2000_GLOBE_R2023A_54009_1000_V2_0.tif")
)

#################################
### country variables ###########
#################################

# NAMING: these are "country variables", not "covariates". In this project
# `covariate` already means the pixel-level MATCHING covariates inherited from
# pathreat -- elevation, slope, pop_2000, access, and the rest of `mlist`.
# Reusing the word for country-level political-economy moderators would blur
# the two.
#
# TIMING: every moderator is taken at ONE fixed calendar year, the same for
# every country. A designation-specific year would mix a moderator's level with
# the PA's designation timing: a PA designated in 2019 would have its
# Rule_of_law measured 19 calendar years after a 2001 PA's, and any moderator
# interaction would absorb that secular trend.
#
# 2000 is safe as a common baseline because PA designations in this sample span
# 2001-2020 -- so 2000 is strictly pre-treatment for every PA, with no
# exceptions to carve out. It also lines up with pop_2000 and the GHSL
# population epoch.
countryvar_baseline_year <- 2000L

countryvar_files <- c(
  GDP             = "GDP.csv",
  GDP_growth      = "GDP_growth_rate.csv",
  Political_stab  = "Political_stability.csv",
  Pop_growth_rate = "Pop_growth_rate.csv",
  Rule_of_law     = "Rule_of_law.csv",
  state_cap       = "State_capacity.csv",
  Employ_agr      = "Employment_in_ag_total.csv",
  Liberal         = "Liberal_political_institutions_clean.csv"
)

# Each of the eight becomes one column carrying the baseline year in its name --
# GDP2000, Rule_of_law2000, and so on -- so a column read out of the panel says
# when it was measured without reference to any other column.
countryvar_names <- sprintf("%s%d", names(countryvar_files),
                            countryvar_baseline_year)

# Supplementary indicators. These are genuinely time-invariant -- to_add.csv has
# one row per ISO3 and no year columns at all -- so they keep bare names. A year
# suffix on them would assert a measurement date the source does not have.
countryvar_extra_file <- "to_add.csv"

# Canonical supplementary interface. Keep this explicit rather than discovering
# columns from to_add.csv at runtime: these five fields are part of the durable
# country cross-section consumed by both panels and by downstream data stages.
countryvar_extra_names <- c(
  "Exp_env", "Total_GEF", "GBF_GEF", "Total_GBF_GEF", "PPP_avg"
)

#################################
### composite indices ###########
#################################

# Four composite moderators, built in paurban.data.countryvars.R as equal-weight
# averages of standardized components. They exist because the raw moderators
# cannot be entered jointly: at country level (107 sample countries, unweighted)
# the eight give VIFs of 11.7 (Rule_of_law), 7.2 (state_cap) and 7.0 (Liberal),
# with Rule_of_law and Liberal correlating 0.92 -- they are one variable. The
# four indices below bring the worst VIF to 4.3 (POL_cap), on the 97 sample
# countries complete on all four.
#
# EQUAL WEIGHTS, NOT PCA. A PCA score on the political block correlates 0.9999
# with the equal-weight average and 0.9998 on the development block, so loadings
# estimated off ~100 countries buy nothing and cost interpretability.
#
# TWO POLITICAL INDICES, NOT ONE. Every internal-consistency diagnostic says
# combine all four political variables -- PC1 takes 82.6% of their variance and
# Cronbach's alpha is 0.929 -- but capacity/order and rule-of-law/rights do not
# behave alike against the outcome, and averaging them cancels the signal. On
# the archived country-level effects the split beats the composite (F = 4.83,
# p = 0.03) and only POL_cap carries signal. That test is exploratory and was run
# on the archived estimates, so it is a reason to KEEP THE TWO SEPARABLE, not a
# result. POL_cap and POL_rule
# correlate 0.81, so entering both is defensible (VIF 3.6 / 2.9) but not free --
# orthogonalize one against the other if the two coefficients are read
# separately.
#
# SIGNS are set so that higher is always the named direction: stronger capacity,
# stronger rule of law, more developed, faster growth.
countryvar_index_defs <- list(
  POL_cap  = c(state_cap2000       = +1, Political_stab2000 = +1),
  POL_rule = c(Rule_of_law2000     = +1, Liberal2000        = +1),
  DEV      = c(Employ_agr2000      = -1, PPP_avg            = -1,
               GDP2000             = +1),
  PRESS    = c(Pop_growth_rate2000 = +1, GDP_growth2000     = +1)
)

countryvar_index_names <- names(countryvar_index_defs)

# THE ONE COUNTRY-FIELD INTERFACE. All 17 non-key columns written by
# paurban.data.countryvars.R, carried by both panels, and available to any
# downstream data stage are named here in their canonical order: eight fixed-
# baseline variables, five supplementary fields, and four composite indices.
countryvar_interface_names <- c(
  countryvar_names, countryvar_extra_names, countryvar_index_names
)
if (length(countryvar_interface_names) != 17L ||
    anyDuplicated(countryvar_interface_names)) {
  stop("The canonical country-variable interface must contain 17 unique fields.")
}

# Elementwise equality that treats two missing source values as equal. Missing
# country-variable values are legitimate coverage gaps and must retain their NA
# pattern when the interface is copied between artifacts.
countryvar_same_or_na <- function(x, y) {
  if (length(x) != length(y)) {
    stop("Country-variable equality requires vectors of equal length.")
  }
  eq <- x == y
  eq[is.na(eq)] <- FALSE
  (is.na(x) & is.na(y)) | eq
}

# Logged before standardizing. GDP.csv is GDP (current US$) -- an AGGREGATE, so
# in levels it is a country-size measure rather than a development one: its
# correlation with state capacity is 0.34 raw and 0.66 logged, and with rule of
# law 0.30 raw and 0.52 logged. Nothing else in the four indices is a level.
countryvar_log_vars <- c("GDP2000")

# COUNTRY KEY: use `gid_0`, the GADM ISO3 code, NOT `iso3`.
#
# pathreat's pixel file carries both. `iso3` is a WDPA attribute of the
# protected area, so it is NA on every unprotected pixel -- joining country
# variables on it would silently drop the entire control side. `gid_0` is the
# pixel's GADM country and is complete.
country_key <- "gid_0"

#################################
### column groups ###############
#################################

# The complete WDPA ownership vocabulary in the Pathreat source. Keep this
# centralized so the pair-panel contract and its ownership consumer cannot
# silently disagree on spelling or omit a category.
wdpa_ownership_levels <- c(
  "State", "Communal", "Individual landowners", "Joint ownership",
  "Multiple ownership", "For-profit organisations",
  "Non-profit organisations", "Not Reported"
)

# Schema contract for the staged UNMATCHED universe. This is an assertion that
# the file is pathreat's matching input, not a subset instruction -- the file is
# staged whole, all 70 columns.
#
# Scoped to what makes this file the matching universe -- identity, geography,
# treatment, the matching covariates, and `built`. Context columns the
# diagnostics do not depend on are not listed, so a harmless upstream column
# drop does not halt staging.
#
# `light` is not listed: the file carries pathreat's single 2018 cross-section
# under that name, which the annual series staged by external.R supersedes.
unmatched_required_cols <- c(
  # identity / geography
  "pixel_id", "x", "y", "biome_raster", "country_rast", "gid_0", "country",
  "admin1_id",
  # treatment and the matching-eligibility fields
  "treat", "ever_pa", "buffer_5km", "wdpaid", "iso3", "pa_year_designated",
  # matching covariates
  "elevation", "pop_2000", "annual_total_precipitation", "slope",
  "temperature", "access", "cropsuit2", "forest2000_parea",
  # outcome
  "built"
)

#################################
### covariate display spec ######
#################################
{
  # The pathreat matching covariates, in DISPLAY order (pathreat's
  # Data_summary.xlsx `order`). `lower` / `upper` are HARD bounds on the native
  # scale, used for KDE boundary reflection and to clamp bin grids. NA means
  # unbounded: elevation runs below sea level and temperature below zero, so
  # neither is bounded at 0 and neither may be clamped there.
  cov_spec <- data.frame(
    cov = c(
      "elevation", "pop_2000", "annual_total_precipitation", "slope",
      "temperature", "access", "cropsuit2", "forest2000_parea"
    ),
    label = c(
      "Elevation", "Population 2000", "Precipitation", "Slope",
      "Temperature", "Access", "Crop suitability", "Forest cover 2000"
    ),
    unit = c(
      "m", "persons", "mm", "degrees",
      "deg. C", "minutes", "kg DW/ha", "share of cell"
    ),
    # Transformed where the raw skew makes a linear axis unreadable: pop_2000
    # has skewness 74 (median 0.24, p99 124, max 17,047) and slope 3.6.
    #
    # pop_2000 needs more than log1p. Its non-zero mass runs from 0.0009 to 140
    # persons per cell, and log1p barely moves anything below 1 -- the median of
    # the positive part lands at 6% of the plotted range, crushing every curve
    # against the left edge. log10(x + 0.01) puts it at 37%. The 0.01 offset is
    # an order of magnitude below the GPW dasymetric product's meaningful
    # resolution, so it discards nothing real, and it lands exactly on the
    # transformed lower bound so the zero atom stays a clean point mass.
    transform = c(
      "identity", "log10p01", "identity", "log1p",
      "identity", "identity", "identity", "identity"
    ),
    tf_label = c(
      NA, "log10, +0.01", NA, "log1p",
      NA, NA, NA, NA
    ),
    lower = c(NA, 0, 0, 0, NA, 0, 0, 0),
    upper = c(NA, NA, NA, NA, NA, NA, NA, 1),
    stringsAsFactors = FALSE
  )

  # The matching covariates as a plain vector. Note this is "covariate" in the
  # pixel-level MATCHING sense; the country-level political-economy moderators
  # are "country variables" and live in the countryvar_* objects above. The two
  # are deliberately named apart.
  mlist <- cov_spec$cov
}

##############################################################
### I/O, MANIFEST AND ASSERTION HELPERS ######################
##############################################################

#################################
### input contracts #############
#################################

# Environment switches are part of a run's specification, so permissive
# truthiness is unsafe: `nzchar("0")` used to turn a switch ON. Accept only the
# spellings below and fail on everything else.
strict_env_flag <- function(name, default = FALSE) {
  raw <- trimws(tolower(Sys.getenv(name, unset = "")))
  if (!nzchar(raw)) {
    if (!is.logical(default) || length(default) != 1L || is.na(default)) {
      stop("Default for ", name, " must be one TRUE/FALSE value.")
    }
    return(default)
  }
  if (raw %in% c("1", "true", "yes", "on")) return(TRUE)
  if (raw %in% c("0", "false", "no", "off")) return(FALSE)
  stop(sprintf(
    "%s must be one of 1/0, true/false, yes/no or on/off; got '%s'.",
    name, Sys.getenv(name)
  ))
}

strict_env_int <- function(name, default, min = 1L, max = .Machine$integer.max) {
  raw <- trimws(Sys.getenv(name, unset = ""))
  if (!nzchar(raw)) {
    value <- suppressWarnings(as.integer(default))
    if (length(default) != 1L || is.na(value) ||
        as.numeric(default) != value || value < min || value > max) {
      stop(sprintf("Default for %s must be an integer in [%d, %d].",
                   name, min, max))
    }
    return(value)
  }
  value <- suppressWarnings(as.integer(raw))
  if (is.na(value) || !grepl("^[0-9]+$", raw) || value < min || value > max) {
    stop(sprintf("%s must be an integer in [%d, %d]; got '%s'.",
                 name, min, max, raw))
  }
  value
}

# A standardized fingerprint for every durable input and cache contract. `stat`
# is cheap and records what was actually opened; `md5` is used where content,
# not merely vintage, decides whether a cache can be reused.
file_fingerprint <- function(path, algorithm = c("stat", "md5")) {
  algorithm <- match.arg(algorithm)
  if (!file.exists(path)) stop("Cannot fingerprint missing file: ", path)
  info <- file.info(path)
  stamp <- format(info$mtime, "%Y-%m-%dT%H:%M:%OS6%z")
  value <- if (algorithm == "md5") {
    unname(tools::md5sum(path))
  } else {
    sprintf("%.0f@%s", info$size, stamp)
  }
  list(
    path      = normalizePath(path, mustWork = TRUE),
    size      = unname(info$size),
    mtime     = stamp,
    algorithm = algorithm,
    value     = value
  )
}

# Record a digest already computed as part of a copy/integrity check without
# hashing a multi-gigabyte file a second time merely to shape the manifest.
fingerprint_from_digest <- function(path, value, algorithm = "md5") {
  if (!file.exists(path)) stop("Cannot fingerprint missing file: ", path)
  info <- file.info(path)
  list(
    path = normalizePath(path, mustWork = TRUE),
    size = unname(info$size),
    mtime = format(info$mtime, "%Y-%m-%dT%H:%M:%OS6%z"),
    algorithm = algorithm,
    value = as.character(value)
  )
}

# Verify the file that is about to be read, not just two manifests that repeat
# the same old hash. A previously hashed file takes the cheap size+mtime path;
# if either moved, its content is hashed before it can be accepted.
validate_file_fingerprint <- function(path, expected, label = basename(path)) {
  if (is.null(expected$size) || is.null(expected$algorithm) ||
      is.null(expected$value)) {
    stop("Incomplete expected fingerprint for ", label, ".")
  }
  current <- file_fingerprint(path, "stat")
  stat_same <- identical(as.numeric(current$size), as.numeric(expected$size)) &&
    !is.null(expected$mtime) && identical(current$mtime, as.character(expected$mtime))

  if (identical(expected$algorithm, "stat")) {
    if (!stat_same || !identical(current$value, expected$value)) {
      stop(label, " differs from its recorded size/mtime fingerprint.")
    }
    return(invisible(current))
  }
  if (!identical(expected$algorithm, "md5")) {
    stop("Unsupported fingerprint algorithm for ", label, ": ",
         expected$algorithm)
  }
  if (!stat_same) {
    current <- file_fingerprint(path, "md5")
    if (!identical(current$value, as.character(expected$value))) {
      stop(label, " differs from its recorded MD5.\n  expected: ",
           expected$value, "\n  current:  ", current$value)
    }
  } else {
    current$algorithm <- "md5"
    current$value <- as.character(expected$value)
  }
  invisible(current)
}

# Backward-compatible bridge for manifests written before standardized nested
# fingerprints existed. A legacy manifest without the staged file's mtime takes
# the content-hash path rather than being trusted on size alone.
validate_manifest_file <- function(path, manifest, fingerprint_field,
                                   size_field, mtime_field = NULL,
                                   md5_field = NULL,
                                   label = basename(path)) {
  expected <- manifest[[fingerprint_field]]
  if (is.null(expected)) {
    expected <- list(
      size      = manifest[[size_field]],
      mtime     = if (is.null(mtime_field)) NULL else
                    format(manifest[[mtime_field]], "%Y-%m-%dT%H:%M:%OS6%z"),
      algorithm = if (!is.null(md5_field) && !is.null(manifest[[md5_field]]))
                    "md5" else "stat",
      value     = if (!is.null(md5_field) && !is.null(manifest[[md5_field]]))
                    as.character(manifest[[md5_field]]) else {
                      if (is.null(mtime_field)) NA_character_ else
                        sprintf("%.0f@%s", manifest[[size_field]],
                                format(manifest[[mtime_field]],
                                       "%Y-%m-%dT%H:%M:%OS6%z"))
                    }
    )
  }
  validate_file_fingerprint(path, expected, label)
}

artifact_manifest_path <- function(output_path) paste0(output_path, ".manifest.Rds")

write_artifact_manifest <- function(output_path, producer, inputs,
                                    contract = list(), manifest_path =
                                      artifact_manifest_path(output_path)) {
  manifest <- list(
    contract_version = "paurban_artifact_v1",
    created          = Sys.time(),
    producer         = producer,
    output           = file_fingerprint(output_path, "stat"),
    inputs           = inputs,
    contract         = contract
  )
  atomic_save_rds(manifest, manifest_path)
  invisible(manifest)
}

#################################
### atomic writers ##############
#################################

atomic_rename <- function(temporary_path, output_path) {
  if (!file.rename(temporary_path, output_path)) {
    stop("Atomic rename failed: ", temporary_path, " -> ", output_path)
  }
  invisible(output_path)
}

atomic_copy_file <- function(source_path, output_path, expected_md5 = NULL) {
  if (!file.exists(source_path)) stop("Copy source not found: ", source_path)
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  temporary_path <- tempfile(
    pattern = paste0(".", basename(output_path), "."),
    tmpdir  = dirname(output_path),
    fileext = paste0(".", tools::file_ext(output_path), ".tmp")
  )
  on.exit(unlink(temporary_path), add = TRUE)
  if (!file.copy(source_path, temporary_path, overwrite = TRUE)) {
    stop("Failed to copy ", source_path, " to a temporary file beside ",
         output_path)
  }
  if (file.size(temporary_path) != file.size(source_path)) {
    stop("Candidate copy size differs from source: ", output_path)
  }
  if (!is.null(expected_md5)) {
    got <- unname(tools::md5sum(temporary_path))
    if (!identical(got, as.character(expected_md5))) {
      stop("Candidate copy MD5 differs from source: ", output_path)
    }
  }
  atomic_rename(temporary_path, output_path)
}

atomic_save_rds <- function(object, output_path, compress = TRUE) {
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  temporary_path <- tempfile(
    pattern = paste0(".", basename(output_path), "."),
    tmpdir  = dirname(output_path),
    fileext = ".tmp"
  )
  on.exit(unlink(temporary_path), add = TRUE)
  saveRDS(object, temporary_path, compress = compress)
  atomic_rename(temporary_path, output_path)
}

atomic_write_lines <- function(text, output_path, ...) {
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  temporary_path <- tempfile(
    pattern = paste0(".", basename(output_path), "."),
    tmpdir = dirname(output_path), fileext = ".tmp"
  )
  on.exit(unlink(temporary_path), add = TRUE)
  writeLines(text, temporary_path, ...)
  atomic_rename(temporary_path, output_path)
}

atomic_write_csv <- function(object, output_path, header = NULL,
                             row.names = FALSE) {
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  temporary_path <- tempfile(
    pattern = paste0(".", basename(output_path), "."),
    tmpdir = dirname(output_path), fileext = ".tmp"
  )
  on.exit(unlink(temporary_path), add = TRUE)
  con <- file(temporary_path, open = "wt")
  con_open <- TRUE
  on.exit(if (con_open) close(con), add = TRUE)
  if (!is.null(header)) writeLines(header, con)
  write.csv(object, con, row.names = row.names)
  close(con)
  con_open <- FALSE
  check <- tryCatch(read.csv(temporary_path, comment.char = "#"), error = identity)
  if (inherits(check, "error") || nrow(check) != nrow(object)) {
    stop("Candidate CSV failed read-back validation: ", output_path)
  }
  atomic_rename(temporary_path, output_path)
}

atomic_write_fst <- function(object, output_path, compress = 50) {
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  temporary_path <- tempfile(
    pattern = paste0(".", basename(output_path), "."),
    tmpdir  = dirname(output_path),
    fileext = ".fst"
  )
  on.exit(unlink(temporary_path), add = TRUE)
  write_fst(object, temporary_path, compress = compress)
  check <- tryCatch(fst::fst(temporary_path), error = identity)
  if (inherits(check, "error") || nrow(check) != nrow(object)) {
    stop("Candidate FST failed read-back validation: ", output_path)
  }
  atomic_rename(temporary_path, output_path)
}

atomic_write_raster <- function(object, output_path, ...) {
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  ext <- tools::file_ext(output_path)
  temporary_path <- tempfile(
    pattern = paste0(".", basename(output_path), "."),
    tmpdir  = dirname(output_path),
    fileext = if (nzchar(ext)) paste0(".", ext) else ".tif"
  )
  on.exit(unlink(temporary_path), add = TRUE)
  writeRaster(object, temporary_path, overwrite = TRUE, ...)
  check <- tryCatch(rast(temporary_path), error = identity)
  if (inherits(check, "error") || nlyr(check) != nlyr(object)) {
    stop("Candidate raster failed read-back validation: ", output_path)
  }
  rm(check)
  atomic_rename(temporary_path, output_path)
}

# Rows per Parquet row group, passed to WriteTable(chunk_size=). Row groups are
# the unit of read pruning: one million rows keeps them fine enough to prune,
# at no meaningful write cost.
PARQUET_ROW_GROUP <- 1000000L

# The same write-elsewhere-then-rename contract for the Parquet panel, which is
# too large for atomic_write_fst()'s take-an-object signature. `chunk_fun(i)`
# must return the i-th chunk as a data frame with exactly `schema`'s columns and
# types, or NULL to stop early.
#
# Read-back validation is the row count, as in atomic_write_fst(). It is worth
# more here: a Parquet file whose writer was never closed is not merely short,
# it has no footer and cannot be opened at all, so a crashed build leaves the
# tempfile unreadable and the real path untouched.
atomic_write_parquet_stream <- function(chunk_fun, n_chunks, schema, output_path,
                                        expected_rows = NULL,
                                        row_group = PARQUET_ROW_GROUP,
                                        compression = "zstd",
                                        compression_level = 3L,
                                        progress_every = 20L) {
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  temporary_path <- tempfile(
    pattern = paste0(".", basename(output_path), "."),
    tmpdir  = dirname(output_path),
    fileext = ".parquet"
  )
  on.exit(unlink(temporary_path), add = TRUE)

  sink <- FileOutputStream$create(temporary_path)
  writer <- ParquetFileWriter$create(
    schema, sink = sink,
    properties = ParquetWriterProperties$create(
      column_names      = names(schema),
      compression       = compression,
      compression_level = compression_level
    )
  )

  written <- 0
  closed  <- FALSE
  # Close both handles on any exit path. Without this an error mid-loop leaves
  # the sink open and the tempfile locked until the session ends.
  on.exit({
    if (!closed) {
      try(writer$Close(), silent = TRUE)
      try(sink$close(), silent = TRUE)
    }
  }, add = TRUE)

  for (i in seq_len(n_chunks)) {
    chunk <- chunk_fun(i)
    if (is.null(chunk)) break
    # The explicit schema is the guard: a chunk with drifted factor levels or a
    # changed type fails HERE, naming the chunk, rather than corrupting a file
    # that only fails on read.
    tbl <- Table$create(chunk, schema = schema)
    writer$WriteTable(tbl, chunk_size = row_group)
    written <- written + nrow(chunk)
    rm(chunk, tbl)
    if (i %% progress_every == 0L || i == n_chunks) {
      cat(sprintf("    chunk %d/%d  %s rows written\n",
                  i, n_chunks, format(written, big.mark = ",")))
      invisible(gc())
    }
  }

  writer$Close()
  sink$close()
  closed <- TRUE

  if (!is.null(expected_rows) && written != expected_rows) {
    stop(sprintf("Wrote %s rows, expected %s.",
                 format(written, big.mark = ","),
                 format(expected_rows, big.mark = ",")))
  }
  check <- tryCatch(open_dataset(temporary_path), error = identity)
  if (inherits(check, "error")) {
    stop("Candidate Parquet failed read-back validation: ", output_path)
  }
  if (nrow(check) != written) {
    stop(sprintf(
      "Candidate Parquet read back %s rows, wrote %s.",
      format(nrow(check), big.mark = ","), format(written, big.mark = ",")
    ))
  }
  rm(check)
  atomic_rename(temporary_path, output_path)
  invisible(written)
}

#################################
### assertions ##################
#################################

assert_unique <- function(x, label, allow_na = FALSE) {
  if (!allow_na && anyNA(x)) {
    stop(sprintf("%s contains %s missing key values.", label,
                 format(sum(is.na(x)), big.mark = ",")))
  }
  n_dup <- sum(duplicated(x))
  if (n_dup > 0L) {
    stop(sprintf("%s is not unique: %s duplicated values.",
                 label, format(n_dup, big.mark = ",")))
  }
  invisible(TRUE)
}

assert_binary <- function(x, label, allow_na = FALSE) {
  if (!allow_na && anyNA(x)) {
    stop(sprintf("%s contains %s missing values.", label,
                 format(sum(is.na(x)), big.mark = ",")))
  }
  bad <- !is.na(x) & !(x %in% c(0L, 1L))
  if (any(bad)) {
    stop(sprintf("%s contains %s values outside {0,1}.", label,
                 format(sum(bad), big.mark = ",")))
  }
  invisible(TRUE)
}

assert_project_grid <- function(raster, label = basename(raster)) {
  r <- if (inherits(raster, "SpatRaster")) raster else rast(raster)
  template <- ghsl_grid()
  ok <- compareGeom(r, template, crs = TRUE, ext = TRUE, rowcol = TRUE,
                    res = TRUE, stopOnError = FALSE, messages = FALSE)
  if (!isTRUE(ok)) {
    stop(label, " does not match the complete project-grid geometry ",
         "(CRS, extent, resolution and dimensions).")
  }
  invisible(TRUE)
}

#################################
### misc ########################
#################################

fmt_n <- function(x) format(x, big.mark = ",")

elapsed_min <- function(t0) sprintf("%.1f min", (proc.time() - t0)[3] / 60)

# Directories the pipeline writes into.
for (d in c(paths$store_dir, paths$tmp_dir,
            paths$results_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
rm(d)

##############################################################
### THE PA-LEVEL BRANCH: DONOR POOL, SAMPLES, ESTIMAND #######
##############################################################

#################################
### PA donor pool ###############
#################################
# Parameters and shared helpers for paurban.data.padonors.R: the PA-level donor
# pool, 100 equal-area "pseudo-PAs" grown on the never-protected surface per
# protected area.
#
# The two functions here are pathreat's eligibility mask and stratum key,
# transcribed from load_matching_input() (pathreat/code/pathreat.data.matching.R).
# They exist as functions so that this project holds one copy; a second is how
# the two projects silently drift apart.
{
  # Australia, Brazil, Canada, Russia: the four countries pathreat subdivides by
  # admin1 when forming strata. These are country_rast codes, NOT names.
  BIG_COUNTRY_RAST <- c(14L, 32L, 42L, 180L)

  # --- donor pool parameters ---
  DONOR_N          <- 100L      # donors per PA
  DONOR_RMAX_MULT  <- 1.5       # growth cap as a multiple of r0 = sqrt(N/pi).
                                # A LOCAL-DENSITY knob. It is NOT a scatter knob
                                # and fill is NOT mult^-2: fill is a lattice
                                # ratio, so that relation is only the
                                # Gauss-circle approximation (10.2% off at
                                # N = 41) and is out of range whenever
                                # R_final < r0, since fill <= 1 < mult^-2.
                                # Tune off PAs with N >= 100 only: r0 < 1 cell
                                # for N <= 3, which is ~40% of the registry, and
                                # mult/fill carry no signal there.
  DONOR_SEP_CELLS  <- 2L        # minimum centre separation, in cells. NOT r0:
                                # packing 100 centres pairwise >= r0 apart needs
                                # eligible area ~46*N, which 846-955 PAs holding
                                # ~half the treated pixels do not have (aggregate
                                # demand is 8.45x supply). This forbids identical
                                # donors and nothing more; overlap is REPORTED,
                                # not prevented.
  DONOR_FLOOR      <- 20L       # below this many accepted donors, escalate tier
  DONOR_MAX_TRIES  <- 400L      # centre draws per donor before giving up
  DONOR_PA_TRIES   <- 20000L    # centre draws per PA before giving up. Required:
                                # the draw loop otherwise terminates only on
                                # success, and mclapply has NO timeout, so one
                                # supply-starved PA hangs the run with no error.
  DONOR_SEED       <- 20260729L
  DONOR_CHUNKS     <- 96L       # PA work chunks. The parallel unit is the PA and
                                # never the stratum: 1,724 PAs span 2-6 strata
                                # (46.8% of eligible treated pixels) and a
                                # stratum fan-out would visit them twice.

  # pathreat's eligibility mask, reproduced exactly.
  #
  # `%in% TRUE` is which()'s NA behaviour and it is load-bearing: every control
  # pixel carries NA pa_year_designated, so a plain `d$pa_year_designated > 2020`
  # would be NA and dplyr::filter() would drop the entire control arm silently.
  # Returns a logical vector, so the caller decides whether to subset or index.
  matching_keep_mask <- function(d) {
    need <- c("biome_raster", "country_rast", "pa_year_designated", "treat",
              "buffer_5km", "admin1_id", mlist)
    missing <- setdiff(need, names(d))
    if (length(missing) > 0L) {
      stop("matching_keep_mask() needs column(s): ",
           paste(missing, collapse = ", "))
    }
    # complete.cases() over these columns, WITHOUT `d[, cols]` -- on a 127M-row
    # table that sub-frame copy is ~7.6 GB of avoidable peak memory. Accumulating
    # is.na() in place is the identical predicate.
    cc <- rep(TRUE, nrow(d))
    for (v in c("biome_raster", "country_rast", mlist)) {
      cc <- cc & !is.na(d[[v]])
    }
    cc &
      !((d$pa_year_designated >  2020) %in% TRUE) &
      !((d$pa_year_designated <= 2000) %in% TRUE) &
      !((d$treat == 0L & d$buffer_5km == 1L) %in% TRUE) &
      !is.na(d$admin1_id)
  }

  # pathreat's stratum key: country x biome x bigregion, packed into one integer.
  #
  # REJECTS NA rather than crashing on it. Some treated pixels carry NA
  # biome_raster, so any caller that builds a key before masking hits this.
  stratum_key <- function(country_rast, biome_raster, admin1_id) {
    if (anyNA(country_rast) || anyNA(biome_raster)) {
      stop(sprintf(paste0(
        "stratum_key(): %s NA country_rast and %s NA biome_raster. Apply ",
        "matching_keep_mask() first -- a stratum is undefined without both."),
        fmt_n(sum(is.na(country_rast))), fmt_n(sum(is.na(biome_raster)))))
    }
    bigregion <- ifelse(country_rast %in% BIG_COUNTRY_RAST, admin1_id, 0L)
    if (anyNA(bigregion)) {
      stop("stratum_key(): NA admin1_id inside a subdivided country.")
    }
    if (max(biome_raster) >= 100L || max(bigregion) >= 10000L) {
      stop("Stratum key would overflow: biome_raster or bigregion out of range.")
    }
    (country_rast * 100L + biome_raster) * 10000L + bigregion
  }

  # Cell index on the GHSL project grid from pathreat's cell CORNERS.
  #
  # This is cellFromXY(ghsl_grid(), cbind(x + 500, y - 500)) done in arithmetic,
  # which matters because it must run inside forked workers where opening the
  # template raster per call would dominate. paurban.data.padonors.R asserts it
  # against terra on a sample. NOT pixel_id: that is a compacted land-cell
  # sequence, unsorted and running past the row count, so dr*ncol + dc is
  # meaningless on it.
  ghsl_cell_from_corner <- function(x, y) {
    col <- as.integer(floor((x + grid_res_half - grid_xmin) / grid_res))
    row <- as.integer(floor((grid_ymax - (y - grid_res_half)) / grid_res))
    if (any(col < 0L | col >= grid_ncols | row < 0L | row >= grid_nrows)) {
      stop("ghsl_cell_from_corner(): coordinate off the project grid.")
    }
    row * grid_ncols + col + 1L
  }
}

#################################
### PA-level sample #############
#################################
# THE definition of a papanel sample -- the restrictions, the analytical time
# frame and the cohort exclusion in ONE function instead of retyped in each
# estimation script. Retyping them is how the three pixel-level event-study
# siblings ended up on four different populations.
#
# NOTHING IS RESTRICTED BY DEFAULT. Called with an outcome and nothing else it
# returns every unit over every year that outcome is observed. Each restriction
# is opted into, and every one of them is logged and named in the returned
# `sample` label, so no number from this panel can be quoted without the sample
# that produced it.
#
# A MINIMUM-SIZE RULE HAS NO DEFENSIBLE DEFAULT. A rule of 10 cells removes
# roughly two thirds of the PA registry while keeping almost all of the cell
# mass, because a protected area is one observation here rather than a weight.
# So min_pa_cells has no default, and the reader reports both the PA count and
# the cell mass it costs, which are the two numbers that disagree.
{
  # Per outcome: where the sum and its observed-cell count live, which event-time
  # axis serves it, which usability flag the panel already carries, and the last
  # year the product observes.
  #
  # year_end is DERIVED from the pipeline constants rather than written out, so
  # it cannot drift from the panel.
  #
  # THE YEAR VECTORS ARE THE PAPANEL_* ONES, NEVER THE PIXEL PANEL'S. Two of the
  # three carry identical content today, which is exactly why naming the wrong
  # one would go unnoticed until the axes next diverge.
  papanel_out_spec <- list(
    built = list(sum = "s_built", n_obs = "n_built", axis = "event_time_epoch",
                 usable = "usable_built", years = sort(PAPANEL_EPOCHS),
                 extra = character(0), axis_unit = "epochs"),
    light = list(sum = "s_light", n_obs = "n_light", axis = "event_time",
                 usable = "usable_light", years = sort(PAPANEL_LIGHT_YEARS),
                 # The 2013/2014 sensor seam is large and is not signal, so the
                 # era rides along: a specification spanning it can absorb it
                 # without a second read of the panel.
                 extra = "light_era", axis_unit = "years"),
    # Settlement is a STOCK on the calendar axis,
    # running the WHOLE product 1985-2015 -- so it opens EARLIER than the other
    # two and closes earliest of the three, and narrowing year_end drops cohorts
    # as well as rows.
    #
    # s_settlement_1985 rides along even though 1985 is now an ordinary panel
    # year, because it is the baseline to condition ON rather than a row to read:
    # a caller passing year_min > 1985 loses the panel row and keeps the column.
    # papanel.R asserts that the column and the 1985 panel row agree.
    settlement = list(sum = "s_settlement", n_obs = "n_settlement",
                      axis = "event_time", usable = "usable_settlement",
                      years = sort(PAPANEL_WSF_YEARS),
                      extra = "s_settlement_1985",
                      axis_unit = "years")
  )

  # A total is comparable across the treated PA and its pseudo-PAs only when
  # every unit observes the cell target it was built to represent. This helper
  # enforces that contract before any outcome enters an estimator. A treated
  # unit with incomplete support removes its whole PA group; an incomplete
  # donor removes only that donor. If a donor-pool restriction was requested,
  # it is re-evaluated AFTER those donor removals rather than trusted from the
  # registry's pre-outcome donor count.
  papanel_support_contract <- function(d,
                                       min_donors = NA_integer_,
                                       require_full_support = TRUE) {
    need <- c("unit_id", "pa_uid", "arm", "n", "n_obs")
    miss <- setdiff(need, names(d))
    if (length(miss) > 0L) {
      stop("PA-panel support contract is missing: ",
           paste(miss, collapse = ", "), ".")
    }
    if (!is.logical(require_full_support) || length(require_full_support) != 1L ||
        is.na(require_full_support)) {
      stop("require_full_support must be one TRUE/FALSE value.")
    }
    if (!is.na(min_donors) &&
        (length(min_donors) != 1L || !is.finite(min_donors) ||
         min_donors < 0L || min_donors != as.integer(min_donors))) {
      stop("min_donors must be NA or one non-negative integer.")
    }
    assert_binary(d$arm, "PA-panel arm")
    if (anyNA(d[, need])) {
      stop("unit_id, pa_uid, arm, n and n_obs must be complete before the ",
           "PA-panel support contract is evaluated.")
    }
    if (any(d$n <= 0L)) {
      stop("Every PA-panel unit must have a positive target cell count n.")
    }
    if (any(d$n != floor(d$n)) || any(d$n_obs != floor(d$n_obs))) {
      stop("n and n_obs must be integer cell counts on every row.")
    }
    if (any(d$n_obs < 0L | d$n_obs > d$n)) {
      stop("Observed cell counts must satisfy 0 <= n_obs <= n on every row.")
    }

    first <- !duplicated(d$unit_id)
    unit <- d[first, c("unit_id", "pa_uid", "arm", "n")]
    unit_i <- match(d$unit_id, unit$unit_id)
    if (any(d$pa_uid != unit$pa_uid[unit_i]) ||
        any(d$arm != unit$arm[unit_i]) ||
        any(d$n != unit$n[unit_i])) {
      stop("pa_uid, arm and target n must be invariant within unit_id.")
    }
    n_pa_units <- table(unit$pa_uid[unit$arm == 1L])
    if (length(n_pa_units) == 0L ||
        length(n_pa_units) != length(unique(unit$pa_uid)) ||
        any(n_pa_units != 1L)) {
      stop("Each pa_uid must contain exactly one treated PA unit.")
    }
    pa_target <- unit[unit$arm == 1L, c("pa_uid", "n")]
    target_i <- match(unit$pa_uid, pa_target$pa_uid)
    if (anyNA(target_i) || any(unit$n != pa_target$n[target_i])) {
      stop("Every donor target n must equal its treated PA's n within pa_uid.")
    }

    incomplete_row <- d$n_obs != d$n
    incomplete_unit <- unique(d$unit_id[incomplete_row])
    incomplete_i <- match(incomplete_unit, unit$unit_id)
    incomplete_pa <- unique(unit$pa_uid[incomplete_i[unit$arm[incomplete_i] == 1L]])
    incomplete_donor <- incomplete_unit[unit$arm[incomplete_i] == 0L]

    result <- list(
      data = d,
      n_incomplete_rows = sum(incomplete_row),
      n_incomplete_pa = length(incomplete_pa),
      n_incomplete_donor = length(incomplete_donor),
      n_thin_pa = 0L,
      incomplete_pa = incomplete_pa,
      incomplete_donor = incomplete_donor,
      thin_pa = d$pa_uid[FALSE]
    )
    if (!require_full_support) return(result)

    if (length(incomplete_pa) > 0L || length(incomplete_donor) > 0L) {
      d <- d[!d$pa_uid %in% incomplete_pa &
             !d$unit_id %in% incomplete_donor, ]
    }
    if (nrow(d) == 0L) {
      stop("Full-support enforcement removed every PA-panel row.")
    }

    thin_pa <- d$pa_uid[FALSE]
    if (!is.na(min_donors)) {
      unit_left <- d[!duplicated(d$unit_id), c("unit_id", "pa_uid", "arm")]
      pa_left <- unit_left$pa_uid[unit_left$arm == 1L]
      donor_count <- table(unit_left$pa_uid[unit_left$arm == 0L])
      n_left <- as.integer(donor_count[match(pa_left, names(donor_count))])
      n_left[is.na(n_left)] <- 0L
      thin_pa <- pa_left[n_left < min_donors]
      if (length(thin_pa) > 0L) d <- d[!d$pa_uid %in% thin_pa, ]
    }
    if (nrow(d) == 0L) {
      stop("No PA survives full-support and post-support donor-pool checks.")
    }
    if (any(d$n_obs != d$n)) {
      stop("Internal error: incomplete unit survived full-support enforcement.")
    }

    result$data <- d
    result$n_thin_pa <- length(thin_pa)
    result$thin_pa <- thin_pa
    result
  }

  # Read the PA-level panel as an analysis sample.
  #
  # `year_min` / `year_end` open and close the analytical frame and DEFAULT TO
  # THE WHOLE AVAILABLE WINDOW -- the panel's first year through the last year
  # this outcome is observed. Narrowing the opening is the usual reason to pass
  # them (the pixel siblings run from 2000); narrowing the close changes the
  # POPULATION as well as the window, through the cohort rule below.
  #
  # Returns one row per (unit, year), PA rows and donor rows together, with the
  # sample's provenance in attributes -- which `[` drops, so read them on arrival.
  load_papanel_sample <- function(outcome,
                                  year_min     = NULL,
                                  year_end     = NULL,
                                  min_pa_cells = NA_integer_,
                                  access_q     = NA_integer_,
                                  access_nq    = 4L,
                                  min_donors   = NA_integer_,
                                  require_full_support = TRUE,
                                  pa_ids       = NULL,
                                  pa_ids_label = NULL,
                                  ref          = -1L,
                                  columns      = NULL,
                                  path         = paths$papanel,
                                  max_gb       = 16,
                                  verbose      = TRUE) {
    say <- function(...) if (verbose) cat(sprintf(...))
    t0  <- proc.time()

    if (!is.logical(require_full_support) || length(require_full_support) != 1L ||
        is.na(require_full_support)) {
      stop("require_full_support must be one TRUE/FALSE value.")
    }
    if (!is.null(pa_ids)) {
      pa_ids <- unique(pa_ids)
      if (length(pa_ids) == 0L || anyNA(pa_ids)) {
        stop("pa_ids must be NULL or a non-empty, complete set.")
      }
      if (!is.character(pa_ids_label) || length(pa_ids_label) != 1L ||
          is.na(pa_ids_label) || !nzchar(pa_ids_label)) {
        stop("A non-empty pa_ids restriction requires one pa_ids_label.")
      }
    } else if (!is.null(pa_ids_label)) {
      stop("pa_ids_label cannot be supplied without pa_ids.")
    }

    if (!file.exists(path)) {
      stop("PA-level panel not found: ", path,
           "\n  Run code/paurban.data.papanel.R first.")
    }
    panel_manifest_path <- artifact_manifest_path(path)
    if (!file.exists(panel_manifest_path)) {
      stop("PA-level panel has no artifact manifest: ", panel_manifest_path,
           "\n  Re-run code/paurban.data.papanel.R; an unattested legacy panel ",
           "is not admitted to estimation.")
    }
    panel_manifest <- readRDS(panel_manifest_path)
    validate_file_fingerprint(path, panel_manifest$output, "PA-level panel")
    # The stock is on the panel; the FLOW is not, and that is deliberate. A
    # unit-level flow is s_settlement differenced within unit_id, which the
    # caller can do in one line and which this reader would otherwise have to do
    # on every call. Naming it here would also imply the stock's frame for a
    # series that is one year shorter at the opening: 1985 is the left-censored
    # pre-record stock and not a year of growth, so the FIRST FLOW YEAR IS 1986.
    if (identical(outcome, "settlement_growth")) {
      stop("settlement_growth is not a column on the PA-level panel. Load ",
           "'settlement' and difference s_settlement within unit_id, ordered ",
           "by year; the flow is defined from 1986, since 1985 is the ",
           "left-censored stock rather than a year of growth.")
    }
    sp <- papanel_out_spec[[outcome]]
    if (is.null(sp)) {
      stop("Unknown outcome '", outcome, "'. The PA-level panel carries: ",
           paste(names(papanel_out_spec), collapse = ", "), ".")
    }

    # The frame. Both ends default to the widest window the outcome supports.
    out_last <- max(sp$years)
    year_min <- if (is.null(year_min)) min(PAPANEL_YEARS) else as.integer(year_min)
    year_end <- if (is.null(year_end)) out_last          else as.integer(year_end)
    if (year_min < min(PAPANEL_YEARS)) {
      stop(sprintf("year_min = %d is before the panel opens (%d).",
                   year_min, min(PAPANEL_YEARS)))
    }
    if (year_end > out_last) {
      stop(sprintf(paste0("year_end = %d is past the last year %s is observed ",
                          "(%d); those rows are NA, not zero."),
                   year_end, outcome, out_last))
    }
    if (year_end < year_min) {
      stop(sprintf("Empty frame: year_min = %d, year_end = %d.",
                   year_min, year_end))
    }
    # The years this outcome is actually observed inside the frame. Pushed into
    # the scan below, which is what keeps a built-up read off the 27 annual rows
    # per unit that carry no built-up.
    obs_years <- as.integer(sp$years[sp$years >= year_min & sp$years <= year_end])
    if (length(obs_years) == 0L) {
      stop(sprintf("%s is observed in no year of the frame %d-%d.",
                   outcome, year_min, year_end))
    }
    # The usability flags were computed over the product's WHOLE window, so they
    # are a valid cross-check on the cohort rule exactly when the frame closes
    # where the product does. year_min does not enter: the rule turns on k_hi.
    full_close <- year_end == out_last

    ds <- open_dataset(path)

    ### the PA arm: every restriction is decided here ###
    #
    # One scan at a single year, so each protected area appears exactly once and
    # every cut is measured on the FULL registry before any other cut is applied.
    # That is what makes the cuts commute -- measuring PA size after an access
    # cut would make "small" partly a statement about accessibility.
    #
    # Any panel year serves, since the panel is rectangular and every unit
    # carries every year; the opening is chosen so the scan cannot depend on an
    # outcome's window.
    scan_year <- min(PAPANEL_YEARS)
    pa <- ds %>%
      filter(year == !!scan_year, arm == 1L) %>%
      select(all_of(c("pa_uid", "n", "n_donors", "access",
                      "pa_year_designated", sp$usable))) %>%
      collect()
    assert_unique(pa$pa_uid, sprintf("pa_uid on the PA arm at %d", scan_year))
    n_pa_all   <- nrow(pa)
    cells_all  <- sum(as.numeric(pa$n))
    keep       <- rep(TRUE, n_pa_all)
    say("=== PA-level sample: %s, frame %d-%d ===\n", outcome, year_min, year_end)
    say("  registry: %s PAs, %s cells\n", fmt_n(n_pa_all), fmt_n(cells_all))

    # CALLER-OWNED PA SET. Applied before the frame scan so Arrow can prune the
    # PA row groups and avoid materialising units that the caller has already
    # declared out of scope. The label is mandatory and rides in provenance.
    if (!is.null(pa_ids)) {
      missing_ids <- setdiff(pa_ids, pa$pa_uid)
      if (length(missing_ids)) {
        stop("pa_ids contains ", fmt_n(length(missing_ids)),
             " protected areas absent from the PA-panel registry.")
      }
      keep <- pa$pa_uid %in% pa_ids
      say("  caller PA set (%s): %s of %s PAs\n",
          pa_ids_label, fmt_n(sum(keep)), fmt_n(n_pa_all))
    }

    # PA SIZE. Reported in both currencies deliberately: the share of PAs and the
    # share of cells disagree by an order of magnitude, and which one is the
    # relevant cost depends on whether the estimator weights.
    if (!is.na(min_pa_cells)) {
      if (anyNA(pa$n)) stop("n is NA on some PA rows; the size cut is undefined.")
      keep <- keep & pa$n > min_pa_cells
      say(paste0("  PA size > %d cells: %s of %s PAs (%.1f%%), holding %.1f%% ",
                 "of the registry's cells\n"),
          min_pa_cells, fmt_n(sum(keep)), fmt_n(n_pa_all),
          100 * sum(keep) / n_pa_all,
          100 * sum(as.numeric(pa$n[keep])) / cells_all)
    }

    # ACCESSIBILITY, cut GLOBALLY over protected areas rather than within
    # country, matching the pixel siblings. The quantile is taken on the whole
    # registry for the commuting argument above.
    access_cut <- NA_real_
    if (!is.na(access_q)) {
      if (anyNA(pa$access)) {
        stop(sprintf(paste0("access is NA on %s PAs; the quantile cut would be ",
                            "ill-defined."), fmt_n(sum(is.na(pa$access)))))
      }
      access_cut <- quantile(pa$access, access_q / access_nq, names = FALSE)
      n_pre <- sum(keep)
      keep  <- keep & pa$access <= access_cut
      say(paste0("  access quantile %d of %d (<= %s min, travel time to a city, ",
                 "cut globally): %s of %s PAs (%.1f%%)\n"),
          access_q, access_nq, format(round(access_cut), big.mark = ","),
          fmt_n(sum(keep)), fmt_n(n_pre), 100 * sum(keep) / max(1L, n_pre))
    }

    # DONOR POOL. No pixel-level counterpart: a PA whose pool is empty or thin
    # carries no comparison, and 57 PAs have no donors at all.
    if (!is.na(min_donors)) {
      n_pre <- sum(keep)
      keep  <- keep & pa$n_donors >= min_donors
      say("  >= %d donors: %s of %s PAs (%.1f%%)\n",
          min_donors, fmt_n(sum(keep)), fmt_n(n_pre),
          100 * sum(keep) / max(1L, n_pre))
    }
    n_lonely <- sum(pa$n_donors[keep] == 0L)
    if (n_lonely > 0L) {
      say(paste0("  NOTE: %s kept PAs have NO donors -- present as PA-only ",
                 "units, contributing no contrast. Set min_donors to drop ",
                 "them.\n"), fmt_n(n_lonely))
    }

    keep_uid <- pa$pa_uid[keep]
    if (length(keep_uid) == 0L) stop("No protected area survives the restrictions.")

    ### the frame ###
    #
    # pa_uid prunes row groups well: papanel.R writes chunks whose boundaries
    # fall on PA boundaries, so a PA and its donors sit together in the file.
    base_cols <- c("unit_id", "pa_uid", "arm", "year", "pa_year_designated",
                   "gid_0", "stratum_id", "n", sp$n_obs, sp$sum, sp$axis,
                   sp$extra)
    extra <- setdiff(columns, base_cols)
    unknown <- setdiff(extra, names(ds$schema))
    if (length(unknown) > 0L) {
      stop("Column(s) not on the PA-level panel: ", paste(unknown, collapse = ", "))
    }

    # Guard, not a preference. The row count is EXACT rather than estimated:
    # every unit carries every panel year, so the units are 1 PA + its donors and
    # the rows are those times the observed years. Only bytes per column per row
    # is a proxy.
    n_units_in <- sum(1 + as.numeric(pa$n_donors[keep]))
    n_col      <- length(base_cols) + length(extra)
    est_gb     <- n_units_in * length(obs_years) * 8 * n_col / 1024^3
    if (est_gb > max_gb) {
      stop(sprintf(paste0(
        "This request is about %.1f GB in memory (%s units x %d observed years ",
        "x %d columns), over the %.1f GB guard.\n",
        "  Restrict the sample, narrow the frame, or raise `max_gb =` if you ",
        "really have the memory."),
        est_gb, fmt_n(n_units_in), length(obs_years), n_col, max_gb))
    }

    # The year filter names the OBSERVED years rather than the frame's ends, so
    # the 27 annual rows per unit that carry no built-up never leave the file.
    # Equivalent to the NA drop below and applied before materializing.
    d <- ds %>%
      filter(pa_uid %in% !!keep_uid, year %in% !!obs_years) %>%
      select(all_of(c(base_cols, extra))) %>%
      collect()

    names(d)[names(d) == sp$sum]   <- "s"
    names(d)[names(d) == sp$n_obs] <- "n_obs"
    names(d)[names(d) == sp$axis]  <- "k"
    # Dictionary columns arrive as factors carrying every global level, so a
    # restricted sample would still report the full country and stratum counts.
    d$gid_0      <- as.character(d$gid_0)
    d$stratum_id <- as.character(d$stratum_id)

    # A total is meaningful only over the target cell set. Enforce that before
    # the n_obs gate below, which would otherwise turn a partially observed unit
    # into a seemingly valid (but smaller-support) total. The opt-out exists for
    # explicit sensitivity work and is recorded in the returned provenance.
    support <- papanel_support_contract(
      d,
      min_donors = min_donors,
      require_full_support = require_full_support
    )
    d <- support$data
    support_uid <- unique(d$pa_uid)
    n_units_support <- length(unique(d$unit_id))
    if (require_full_support) {
      if (support$n_incomplete_pa > 0L || support$n_incomplete_donor > 0L) {
        say(paste0("  full support: dropped %s incomplete PA groups and %s ",
                   "incomplete donor units\n"),
            fmt_n(support$n_incomplete_pa), fmt_n(support$n_incomplete_donor))
      }
      if (support$n_thin_pa > 0L) {
        say("  full support: dropped %s PAs below %d remaining donors\n",
            fmt_n(support$n_thin_pa), min_donors)
      }
    } else if (support$n_incomplete_rows > 0L) {
      say(paste0("  WARNING: partial outcome support explicitly allowed on %s ",
                 "rows across %s units\n"),
          fmt_n(support$n_incomplete_rows),
          fmt_n(length(unique(c(support$incomplete_pa,
                                support$incomplete_donor)))))
    }

    # THE OUTCOME IS THE UNIT TOTAL, NOT A PER-CELL MEAN. The panel collapses
    # cells to sums and the analysis reads that sum directly, so a settlement
    # gap is m2 of settlement and a built-up gap is m2 of built surface --
    # aggregable quantities that need no reweighting downstream.
    #
    # THE DIVISION THAT USED TO LIVE HERE IS GONE, deliberately. It was
    #   d$y <- ifelse(d$n_obs > 0L, d$s / d$n_obs, NA_real_)
    # which put every outcome on a per-observed-cell basis. On this panel the
    # donors are built to EXACTLY the treated PA's cell count and n_obs is
    # time-invariant within a unit, so that divisor was a single per-PA constant
    # applied identically to the treated column and all ~100 donors -- and the
    # SCM objective is homogeneous in the outcome, so it changed the units of
    # every reported level and nothing else. Removing it makes the reported gap
    # the quantity the collapse already produced.
    #
    # n_obs IS STILL THE GATE. NA rather than NaN where nothing was observed, so
    # a unit that observes no cells is dropped below rather than entering as a
    # zero total, which is a real observation of no development and is not the
    # same thing. Keep this guard if the numerator ever changes again.
    d$y <- ifelse(d$n_obs > 0L, d$s, NA_real_)
    n_rows_in <- nrow(d)
    d <- d[!is.na(d$y) & !is.na(d$k), ]
    # Only units observing nothing at all can be lost here -- the off-epoch rows
    # were never read. Reported so a hole in the outcome cannot pass silently.
    if (nrow(d) < n_rows_in) {
      say("  %s of %s rows carry no observed %s and are dropped\n",
          fmt_n(n_rows_in - nrow(d)), fmt_n(n_rows_in), outcome)
    }
    say("  %s supported units x %d observed years = %s rows\n",
        fmt_n(n_units_support), length(obs_years), fmt_n(n_rows_in))

    ### the cohort exclusion ###
    #
    # A protected area is eligible iff it reaches k >= 0 INSIDE the frame.
    # Designated after its outcome's record closes, it is a treated unit that is
    # never observed treated and contributes lead rows only. Read off realised k
    # coverage rather than compared against year_end, so this one expression is
    # correct on the epoch axis too, where a 2020 designation IS observed treated
    # at the 2020 epoch. pa_uid is unit-level, so the donors follow their PA.
    cov <- d[d$arm == 1L, ] %>%
      group_by(pa_uid) %>%
      summarise(k_lo = min(k), k_hi = max(k), .groups = "drop")
    ok <- cov$pa_uid[cov$k_hi >= 0L]

    # ASSERTION, NOT A FILTER: the sample definition is the single rule above.
    # This binds on nothing at the full frame and exists so that raising year_min
    # halts instead of silently normalising cohorts against a reference period
    # they never observe.
    no_ref <- cov$pa_uid[cov$k_hi >= 0L & cov$k_lo > ref]
    if (length(no_ref) > 0L) {
      stop(sprintf(paste0("%s: %s eligible PA(s) never reach the reference ",
                          "period k = %d inside the frame %d-%d. Opening the ",
                          "frame later changed the population; decide ",
                          "deliberately whether to drop them or move `ref`."),
                   outcome, fmt_n(length(no_ref)), ref, year_min, year_end))
    }

    # Kept PAs that carry no observed outcome at all disappear here rather than
    # through the rule, so they are named separately.
    blind <- setdiff(support_uid, cov$pa_uid)
    if (length(blind) > 0L) {
      say("  %s kept PAs have no observed %s anywhere in the frame\n",
          fmt_n(length(blind)), outcome)
    }
    if (length(ok) < nrow(cov)) {
      gone <- sort(setdiff(cov$pa_uid, ok))
      d <- d[d$pa_uid %in% ok, ]
      say(paste0("  frame %d-%d drops %s PAs never observed treated, donors ",
                 "with them (%.1f%% of those kept)\n"),
          year_min, year_end, fmt_n(length(gone)),
          100 * length(gone) / max(1L, length(support_uid)))
    }
    if (length(ok) == 0L) {
      stop(sprintf("No PA reaches k >= 0 inside the frame %d-%d.",
                   year_min, year_end))
    }

    # EVERY RESTRICTION IS TAKEN ON THE PROTECTED AREA AND CARRIES ITS
    # PSEUDO-PAs WITH IT. That is true by construction -- each cut above subsets
    # on pa_uid, never on unit_id or arm -- and is asserted here because the
    # failure is silent: a donor left standing for a PA that is no longer in the
    # sample does not error anywhere downstream, it just becomes a control unit
    # with no treated counterpart. The reverse, a PA with no donors, is legal.
    n_arm1 <- sum(!duplicated(d$unit_id[d$arm == 1L]))
    n_pa_d <- length(unique(d$pa_uid))
    if (n_arm1 != n_pa_d) {
      stop(sprintf(paste0("%s: %s protected areas but %s PA units. %s pseudo-PA ",
                          "group(s) have no protected area in the sample, so a ",
                          "restriction was applied to units rather than to PAs."),
                   outcome, fmt_n(n_pa_d), fmt_n(n_arm1),
                   fmt_n(abs(n_pa_d - n_arm1))))
    }

    # THE CROSS-CHECK. usable_* encodes n_pre >= 2 & n_post >= 1 over the
    # product's whole window, so when the frame closes where the product does the
    # cohort rule must reproduce it exactly. A narrowed close is EXPECTED to
    # differ -- that is what narrowing does -- so it is reported, not asserted.
    flagged <- intersect(pa$pa_uid[keep & pa[[sp$usable]] == 1L], support_uid)
    if (full_close) {
      if (!setequal(ok, flagged)) {
        stop(sprintf(paste0("The cohort rule keeps %s PAs but %s flags %s over ",
                            "the same window (%s in one and not the other). One ",
                            "of the two definitions has moved; do not proceed."),
                     fmt_n(length(ok)), sp$usable, fmt_n(length(flagged)),
                     fmt_n(length(union(setdiff(ok, flagged),
                                        setdiff(flagged, ok))))))
      }
      say("  [ok] cohort rule reproduces %s exactly (%s PAs)\n",
          sp$usable, fmt_n(length(ok)))
    } else {
      say(paste0("  frame closes at %d, before %s ends (%d): %s PAs against %s ",
                 "under %s -- expected to differ\n"),
          year_end, outcome, out_last, fmt_n(length(ok)),
          fmt_n(length(flagged)), sp$usable)
    }

    ### the regressor ###
    #
    # `post` is on the outcome's OWN axis and covers both arms; treat_post is the
    # DiD regressor. On the epoch axis k >= 0 is the first epoch at or after
    # designation, which is the same convention the calendar axis uses.
    d$post       <- as.integer(d$k >= 0L)
    d$treat_post <- as.integer(d$arm == 1L & d$k >= 0L)

    d <- d[, c("unit_id", "pa_uid", "arm", "year", "pa_year_designated",
               "gid_0", "stratum_id", "y", "s", "n_obs", "k", "post",
               "treat_post", sp$extra, extra)]

    ### provenance ###
    restrict_tag <- paste(c(
      if (!is.na(min_pa_cells)) sprintf("PA>%dcells", min_pa_cells),
      if (!is.na(access_q))     sprintf("access-Q%dof%d", access_q, access_nq),
      if (!is.na(min_donors))   sprintf(">=%ddonors", min_donors),
      if (!is.null(pa_ids))      pa_ids_label,
      if (require_full_support) "full outcome support"
      else "partial outcome support allowed"
    ), collapse = " & ")
    coh    <- range(d$pa_year_designated)
    n_pas  <- length(unique(d$pa_uid))
    n_unit <- length(unique(d$unit_id))
    label  <- sprintf("PA units (%s) | frame %d-%d, cohorts %d-%d",
                      if (nzchar(restrict_tag)) restrict_tag
                      else "no structural restriction",
                      year_min, year_end, coh[1], coh[2])

    attr(d, "sample") <- label
    attr(d, "restrictions") <- list(
      outcome = outcome, axis = sp$axis, axis_unit = sp$axis_unit,
      year_min = year_min, year_end = year_end, ref = ref,
      min_pa_cells = min_pa_cells, access_q = access_q, access_nq = access_nq,
      access_cut = access_cut, min_donors = min_donors,
      pa_ids_label = pa_ids_label,
      require_full_support = require_full_support,
      n_incomplete_rows = support$n_incomplete_rows,
      n_incomplete_pa_dropped = if (require_full_support) support$n_incomplete_pa else 0L,
      n_incomplete_donor_units_dropped = if (require_full_support) support$n_incomplete_donor else 0L,
      n_pa_post_support_donor_dropped = if (require_full_support) support$n_thin_pa else 0L,
      n_pa_registry = n_pa_all, n_pa_restricted = length(keep_uid),
      n_pa = n_pas, n_donorless = n_lonely, n_units = n_unit,
      n_donor_units = n_unit - n_pas, n_rows = nrow(d),
      cohort_min = coh[1], cohort_max = coh[2],
      k_min = min(d$k), k_max = max(d$k), label = label
    )

    say(paste0("  [ok] %s PAs + %s donor units = %s units, %s rows | cohorts ",
               "%d-%d | k %d..%d %s (%s)\n"),
        fmt_n(n_pas), fmt_n(n_unit - n_pas), fmt_n(n_unit), fmt_n(nrow(d)),
        coh[1], coh[2], min(d$k), max(d$k), sp$axis_unit, elapsed_min(t0))
    d
  }
}

#################################
### PA-SCM main sample ##########
#################################
{
  # THE SHARED STRUCTURAL REPORTING RULE. Settlement-growth estimator artifacts
  # cover the baseline-settled fit universe, so consumers impose the reporting
  # population after fitting: more than 10 observed PA cells and at least 20 donors that
  # actually entered the fit after full-outcome-support enforcement.
  PA_SCM_MIN_CELLS  <- 10L
  PA_SCM_MIN_DONORS <- 20L
  PA_SCM_STRUCTURAL_LABEL <- sprintf(
    "PA > %d observed cells and fitted donor count >= %d",
    PA_SCM_MIN_CELLS, PA_SCM_MIN_DONORS)

  papanel_scm_structural_screen <- function(d, quiet = FALSE) {
    if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) {
      stop("quiet must be one TRUE/FALSE value.")
    }
    need <- c("pa_uid", "n_cells", "n_donors")
    miss <- setdiff(need, names(d))
    if (length(miss)) {
      stop("Structural screen is missing: ", paste(miss, collapse = ", "), ".")
    }
    if (anyNA(d[, need]) || any(!is.finite(d$n_cells)) ||
        any(!is.finite(d$n_donors))) {
      stop("Structural-screen keys and counts must be complete and finite.")
    }
    if (any(d$n_cells <= 0 | d$n_cells != floor(d$n_cells)) ||
        any(d$n_donors < 1 | d$n_donors != floor(d$n_donors))) {
      stop("Structural-screen cell and fitted-donor counts are invalid.")
    }
    by_pa <- split(seq_len(nrow(d)), d$pa_uid)
    bad <- vapply(by_pa, function(ii) {
      length(unique(d$n_cells[ii])) != 1L ||
        length(unique(d$n_donors[ii])) != 1L
    }, logical(1))
    if (any(bad)) stop("Structural-screen counts vary within pa_uid.")
    u <- d[!duplicated(d$pa_uid), need, drop = FALSE]
    assert_unique(u$pa_uid, "PA-SCM structural-screen PA")
    keep_cells <- u$n_cells > PA_SCM_MIN_CELLS
    keep_donors <- keep_cells & u$n_donors >= PA_SCM_MIN_DONORS
    if (!any(keep_donors)) stop("The structural reporting screen excludes every PA.")
    if (!quiet) {
      cat(sprintf("  STRUCTURAL: registry %s PAs\n", fmt_n(nrow(u))))
      cat(sprintf("    n_cells > %d: %s kept (%.1f%%)\n",
                  PA_SCM_MIN_CELLS, fmt_n(sum(keep_cells)), 100 * mean(keep_cells)))
      cat(sprintf("    fitted n_donors >= %d: %s kept (%.1f%% of prior step)\n",
                  PA_SCM_MIN_DONORS, fmt_n(sum(keep_donors)),
                  100 * sum(keep_donors) / sum(keep_cells)))
    }
    list(pa_uid = u$pa_uid, keep = keep_donors,
         keep_cells = keep_cells, keep_donors = keep_donors,
         table = u, label = PA_SCM_STRUCTURAL_LABEL)
  }

  # THE SETTLEMENT-GROWTH FIT UNIVERSE. A flow counterfactual is fitted only for
  # treated PAs with some recorded settlement stock in 2000. This is the sole
  # substantive restriction on that producer's feed; PA size and fitted donor
  # count remain downstream reporting screens.
  PA_SETTLEMENT_BASELINE_YEAR <- 2000L
  PA_SETTLEMENT_BASELINE_LABEL <- paste0(
    "treated PA has WSF settlement extent > 0 in ",
    PA_SETTLEMENT_BASELINE_YEAR)

  papanel_settlement_growth_baseline_sample <- function(quiet = FALSE) {
    if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) {
      stop("quiet must be one TRUE/FALSE value.")
    }
    if (!file.exists(paths$papanel)) stop("PA-level panel not found: ", paths$papanel)
    manifest_path <- artifact_manifest_path(paths$papanel)
    if (!file.exists(manifest_path)) {
      stop("PA-level panel has no artifact manifest: ", manifest_path)
    }
    manifest <- readRDS(manifest_path)
    validate_file_fingerprint(paths$papanel, manifest$output, "PA-level panel")
    d <- open_dataset(paths$papanel) %>%
      filter(arm == 1L, year == PA_SETTLEMENT_BASELINE_YEAR) %>%
      select(pa_uid, pa_year_designated, settlement_2000 = s_settlement) %>%
      collect() %>%
      arrange(pa_uid)
    assert_unique(d$pa_uid, "treated PA at the settlement-growth baseline year")
    if (anyNA(d) || any(!is.finite(d$settlement_2000)) ||
        any(d$settlement_2000 < 0)) {
      stop("Settlement-growth baseline totals are missing, non-finite or negative.")
    }
    if (any(d$pa_year_designated <= PA_SETTLEMENT_BASELINE_YEAR)) {
      stop("The settlement-growth baseline year is not strictly pre-treatment.")
    }
    d$baseline_settled <- d$settlement_2000 > 0
    if (!any(d$baseline_settled)) stop("No PA has positive settlement in 2000.")
    if (!quiet) {
      cat(sprintf("  SETTLEMENT-GROWTH FIT UNIVERSE: %s of %s PAs (%.1f%%)\n",
                  fmt_n(sum(d$baseline_settled)), fmt_n(nrow(d)),
                  100 * mean(d$baseline_settled)))
      cat("    rule: ", PA_SETTLEMENT_BASELINE_LABEL, "\n", sep = "")
    }
    d
  }

  # THE SHARED BASELINE-DEVELOPMENT RULE FOR THE OTHER SCM OUTCOMES. Reporting
  # consumers intersect structurally eligible fitted PAs with this common,
  # outcome-independent baseline rule and then with their pre-fit screens:
  #
  #   s_built(2000) > 0 AND s_settlement(2000) > 0.
  #
  # Both are treated-PA totals. The rule is intentionally defined once here:
  # figures and moderator consumers must describe the same analytical
  # population, and the condition does not belong inside an SCM fit.
  PA_MAIN_BASELINE_YEAR  <- 2000L
  PA_MAIN_BASELINE_LABEL <- paste0(
    "treated PA has GHSL built-up area > 0 and WSF settlement extent > 0 in ",
    PA_MAIN_BASELINE_YEAR)

  papanel_main_baseline_sample <- function(pa_ids = NULL, quiet = FALSE) {
    if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) {
      stop("quiet must be one TRUE/FALSE value.")
    }
    if (!file.exists(paths$papanel)) {
      stop("PA-level panel not found: ", paths$papanel)
    }
    manifest_path <- artifact_manifest_path(paths$papanel)
    if (!file.exists(manifest_path)) {
      stop("PA-level panel has no artifact manifest: ", manifest_path)
    }
    manifest <- readRDS(manifest_path)
    validate_file_fingerprint(paths$papanel, manifest$output, "PA-level panel")

    d <- open_dataset(paths$papanel) %>%
      filter(arm == 1L, year == PA_MAIN_BASELINE_YEAR) %>%
      select(pa_uid, pa_year_designated, stratum_id, built_2000 = s_built,
             settlement_2000 = s_settlement) %>%
      collect() %>%
      arrange(pa_uid)

    assert_unique(d$pa_uid, "treated PA at the main-sample baseline year")
    if (anyNA(d) || any(!is.finite(d$built_2000)) ||
        any(!is.finite(d$settlement_2000)) ||
        any(d$built_2000 < 0) || any(d$settlement_2000 < 0)) {
      stop("The main-sample baseline carries missing, non-finite or negative ",
           "settlement totals.")
    }
    if (any(d$pa_year_designated <= PA_MAIN_BASELINE_YEAR)) {
      stop("The main-sample baseline year is not strictly pre-treatment for ",
           "every protected area.")
    }
    if (!is.null(pa_ids)) {
      pa_ids <- unique(pa_ids)
      if (anyNA(pa_ids) || anyDuplicated(pa_ids)) {
        stop("pa_ids must be complete and unique after coercion to a set.")
      }
      d <- d[match(pa_ids, d$pa_uid), , drop = FALSE]
      if (anyNA(d$pa_uid)) {
        stop("The PA panel baseline does not cover every requested pa_uid.")
      }
    }
    d$baseline_developed <- d$built_2000 > 0 & d$settlement_2000 > 0
    if (!any(d$baseline_developed)) {
      stop("The baseline-development rule excludes every requested PA.")
    }
    if (!quiet) {
      cat(sprintf("  BASELINE DEVELOPMENT: %s of %s PAs kept (%.1f%%)\n",
                  fmt_n(sum(d$baseline_developed)), fmt_n(nrow(d)),
                  100 * mean(d$baseline_developed)))
      cat("    rule: ", PA_MAIN_BASELINE_LABEL, "\n", sep = "")
    }
    d
  }
}

#################################
### the pre-fit credibility screen
#################################
{
  # THE ONE DEFINITION OF "THIS SYNTHETIC CONTROL FAILED ITS PRE-PERIOD", shared
  # by all four outcomes' .fig and .moderators consumers, by the pair-panel stage
  # and by the TWFE consumer. It lives here for the same reason
  # load_papanel_sample() does: ten scripts applying the rule inline is ten
  # chances to drift onto slightly different populations, which is exactly what
  # happened to the pixel-level event-study siblings.
  #
  # THREE FAILURE MODES, DELIBERATELY NOT COLLAPSED INTO ONE.
  #
  #   flat_pre : sd_pre = 0. The PA's pre-treatment path is constant, so no
  #              weighting fits it better than any other and rmspe_pre is ~0 BY
  #              CONSTRUCTION rather than by merit. nrmse is NA here, not Inf --
  #              the quantity is undefined, not large.
  #   misfit   : nrmse_ascm > max_nrmse. nrmse = rmspe_pre_ascm / sd_pre, so at
  #              the default threshold of 1 this reads "the synthetic control
  #              predicts the pre-period WORSE THAN THE PA'S OWN PRE-TREATMENT
  #              MEAN" -- it loses to a constant. That is a tuning-free
  #              threshold, which is why the ratio is the label and raw MSPE is
  #              not: the outcomes are unit totals spanning ~5 orders of
  #              magnitude and mixing DN with m2, so a large PA has a large
  #              rmspe_pre by construction and no absolute cut is portable.
  #   invalid  : sd_pre is finite and positive but nrmse_ascm is not finite.
  #              The fit diagnostic failed, so the PA cannot pass by default.
  #
  # THE THRESHOLD IS AN ARGUMENT, NOT A CONSTANT HERE. A threshold is a
  # reporting choice; freezing one into the config would put it beyond the reach
  # of the script that reports it, the same reason it is not written into any
  # data artifact.
  #
  # PRE-TREATMENT INFORMATION ONLY. Nothing about the post-period enters, so the
  # screen cannot select on the estimand. It does change what the estimate is an
  # estimate OF -- an effect for PAs their donor pool can track -- and that is a
  # statement for the write-up, not a defect.
  papanel_pre_fit_screen <- function(dg, max_nrmse = 1, require_pre_var = TRUE,
                                     quiet = FALSE) {
    if (length(max_nrmse) != 1L || !is.finite(max_nrmse) || max_nrmse < 0) {
      stop("max_nrmse must be one finite non-negative number.")
    }
    if (!is.logical(require_pre_var) || length(require_pre_var) != 1L ||
        is.na(require_pre_var)) {
      stop("require_pre_var must be one TRUE/FALSE value.")
    }
    if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) {
      stop("quiet must be one TRUE/FALSE value.")
    }
    miss <- setdiff(c("sd_pre", "nrmse_ascm"), names(dg))
    if (length(miss)) {
      stop("The diagnostics carry no ", paste(miss, collapse = " / "),
           ", so they predate the credibility screen and it cannot be applied. ",
           "Refit, or backfill the column.")
    }

    # Order matters for the REPORTING, not the result: flat is tested first
    # because nrmse is NA there, so a PA fails at most one category and the
    # printed counts add up to the dropped count.
    flat   <- !is.finite(dg$sd_pre) | dg$sd_pre <= 0
    invalid_fit <- !flat & !is.finite(dg$nrmse_ascm)
    # Numerical equality belongs with the threshold. In the settlement-flow
    # fits one ratio is 1 + 2e-16 in memory but exactly 1 after the historical
    # CSV round-trip; changing artifact formats must not change its sample.
    # Keep the tolerance at machine scale: a distinct observed case at
    # 1 + 5.2e-13 must still fail the max_nrmse = 1 rule.
    boundary_tol <- 100 * .Machine$double.eps * max(1, abs(max_nrmse))
    misfit <- !flat & !invalid_fit &
              dg$nrmse_ascm > max_nrmse + boundary_tol
    # A finite pre-path with no finite fit diagnostic is never evidence of an
    # acceptable fit. Drop it explicitly rather than letting NA/Inf compare
    # FALSE and pass through the screen.
    drop   <- (require_pre_var & flat) | invalid_fit | misfit
    keep   <- !drop
    if (!any(keep)) stop("The credibility screen excluded every PA.")

    if (!quiet) {
      cat("  SCREEN (pre-treatment information only):\n")
      cat(sprintf("    flat pre-path (sd_pre = 0)%s : %s (%.1f%%)\n",
                  if (require_pre_var) "        " else " [OFF]  ",
                  fmt_n(sum(flat)), 100 * mean(flat)))
      cat(sprintf("    pre-fit loses to a constant (nrmse > %g) : %s (%.1f%%)\n",
                  max_nrmse, fmt_n(sum(misfit)), 100 * mean(misfit)))
      cat(sprintf("    non-finite pre-fit diagnostic              : %s (%.1f%%)\n",
                  fmt_n(sum(invalid_fit)), 100 * mean(invalid_fit)))
      cat(sprintf("    KEPT %s of %s fitted PAs (%.1f%%)\n",
                  fmt_n(sum(keep)), fmt_n(nrow(dg)), 100 * mean(keep)))
      nq <- stats::quantile(dg$nrmse_ascm[keep], c(0.5, 0.9, 1), na.rm = TRUE)
      cat(sprintf("    kept nrmse_ascm: median %.3f, p90 %.3f, max %.3f\n",
                  nq[1], nq[2], nq[3]))
      # THE SCREEN IS WEAKEST WHERE THE PRE-PERIOD IS SHORTEST, and on the epoch
      # axis it is very short. sd_pre on 2-5 epochs carries 1-4 degrees of
      # freedom, so the ratio's DENOMINATOR is noisy and the failure rate climbs
      # as n_pre falls -- measured on built-up: 31.6% at n_pre = 2 against 18.5%
      # at n_pre = 5. Reported rather than corrected: a short pre-period is a
      # real limit on what any pre-fit screen can tell you.
      if ("n_pre" %in% names(dg) && stats::median(dg$n_pre) < 6) {
        cat(sprintf(paste0("    NOTE: median n_pre is %d. On a pre-period this ",
                           "short sd_pre has few degrees of freedom, so this ",
                           "screen is weak and partly reads pre-path variance ",
                           "rather than fit quality.\n"),
                    as.integer(stats::median(dg$n_pre))))
      }
    }

    list(keep = keep, flat = flat, invalid_fit = invalid_fit, misfit = misfit,
         n_kept = sum(keep), n_all = nrow(dg))
  }
}

#################################
### the summed-gap estimand #####
#################################
{
  # THE ONE DEFINITION OF A PA-LEVEL SETTLEMENT-GROWTH EFFECT: the
  # summed post-designation gap of a set of PAs, as a total and as a share of
  # their summed post-designation counterfactual. The pooled result and every
  # group result call this, so an "Overall" row cannot differ from the headline.
  #
  #   gap, cf : PA-arm rows -- observed minus synthetic, and the synthetic path
  #   post    : k >= 0, the designation year included
  #   block   : the unit resampled by the block bootstrap
  #   group   : optional; one row of output per group
  #   joint   : FALSE resamples each group's own blocks (a group's interval is
  #             conditional on its support); TRUE resamples all blocks once and
  #             evaluates every group on the same draws, which is what a
  #             CONTRAST between groups sharing blocks needs. The replicates
  #             ride along as attributes for exactly that purpose.
  #
  # The interval is symmetric normal on the bootstrap standard error, the
  # convention of the avoided-total and Figure 1 scripts. It conditions on the
  # fitted synthetic-control weights. The pre-designation columns are the same
  # quantity over k < 0 and are a placebo, not an input.
  # The caller sets the seed.
  pascm_summed_gap <- function(gap, cf, post, block, group = NULL,
                               boot = 1000L, joint = FALSE, z = stats::qnorm(0.975)) {
    n <- length(gap)
    if (is.null(group)) group <- rep("all", n)
    if (length(cf) != n || length(post) != n || length(block) != n || length(group) != n) {
      stop("pascm_summed_gap(): gap, cf, post, block and group differ in length.")
    }
    if (anyNA(gap) || anyNA(cf) || anyNA(post) || anyNA(block) || anyNA(group)) {
      stop("pascm_summed_gap(): missing values in an input.")
    }
    post <- as.logical(post)
    lev  <- if (is.factor(group)) levels(droplevels(group)) else unique(as.character(group))
    grp  <- factor(as.character(group), levels = lev)
    blk  <- factor(as.character(block))
    sums <- function(v, sel) {
      m <- tapply(v[sel], list(blk[sel], grp[sel]), sum)
      m[is.na(m)] <- 0
      m
    }
    Tp <- sums(gap, post);  Cp <- sums(cf, post)
    Tq <- sums(gap, !post); Cq <- sums(cf, !post)
    has <- tapply(post, list(blk, grp), any); has[is.na(has)] <- FALSE
    share <- function(t, cc) ifelse(cc > 0, 100 * t / cc, NA_real_)

    nb <- nlevels(blk)
    draw_joint <- if (joint && boot > 1L && nb > 1L) {
      matrix(sample.int(nb, nb * boot, replace = TRUE), nrow = nb)
    } else NULL
    rep_total <- matrix(NA_real_, boot, length(lev), dimnames = list(NULL, lev))
    rep_share <- rep_total; rep_pre <- rep_total

    out <- lapply(seq_along(lev), function(g) {
      tot <- sum(Tp[, g]); cft <- sum(Cp[, g])
      pre <- sum(Tq[, g]); cfp <- sum(Cq[, g])
      in_g <- which(has[, g])
      se_tot <- se_shr <- se_pre <- NA_real_
      if (boot > 1L && length(in_g) > 1L) {
        idx <- if (is.null(draw_joint)) {
          matrix(in_g[sample.int(length(in_g), length(in_g) * boot, replace = TRUE)],
                 nrow = length(in_g))
        } else draw_joint
        colsum <- function(v) colSums(matrix(v[idx], nrow = nrow(idx)))
        bt <- colsum(Tp[, g]); bc <- colsum(Cp[, g])
        bq <- colsum(Tq[, g]); bd <- colsum(Cq[, g])
        rep_total[, g] <<- bt
        rep_share[, g] <<- share(bt, bc)
        rep_pre[, g]   <<- share(bq, bd)
        se_tot <- stats::sd(bt)
        se_shr <- stats::sd(rep_share[, g], na.rm = TRUE)
        se_pre <- stats::sd(rep_pre[, g], na.rm = TRUE)
      }
      sh <- share(tot, cft)
      data.frame(
        group = lev[g],
        total_m2 = tot, total_se_m2 = se_tot,
        total_ci_low_m2 = tot - z * se_tot, total_ci_high_m2 = tot + z * se_tot,
        cf_total_m2 = cft,
        share_pct = sh, share_se_pct = se_shr,
        share_ci_low_pct = sh - z * se_shr, share_ci_high_pct = sh + z * se_shr,
        p_value = 2 * stats::pnorm(-abs(sh / se_shr)),
        p_value_total = 2 * stats::pnorm(-abs(tot / se_tot)),
        pre_total_m2 = pre, pre_cf_total_m2 = cfp,
        pre_share_pct = share(pre, cfp), pre_share_se_pct = se_pre,
        n_blocks = length(in_g), n_post_obs = sum(post & grp == lev[g]),
        stringsAsFactors = FALSE
      )
    })
    out <- do.call(rbind, out)
    attr(out, "boot_total") <- rep_total
    attr(out, "boot_share") <- rep_share
    attr(out, "boot_pre_share") <- rep_pre
    out
  }

  # One adjustment for multiple comparisons everywhere:
  # Benjamini-Hochberg within a family of estimates, with the matching
  # false-coverage-rate intervals of Benjamini and Yekutieli (2005). The
  # interval level is 1 - R q / m, with m estimates in the family and R of them
  # significant after adjustment (at least 1). With normal p-values an interval
  # then excludes zero exactly when the adjusted p-value is below q.
  pascm_bh_family <- function(estimate, se, p_value, q = 0.05) {
    n <- length(estimate)
    if (length(se) != n || length(p_value) != n) {
      stop("pascm_bh_family(): estimate, se and p_value differ in length.")
    }
    ok <- is.finite(estimate) & is.finite(se) & is.finite(p_value)
    if (!any(ok)) stop("pascm_bh_family(): no finite estimate in the family.")
    p_adj <- rep(NA_real_, n)
    p_adj[ok] <- stats::p.adjust(p_value[ok], method = "BH")
    m <- sum(ok)
    r <- sum(p_adj[ok] < q)
    level <- 1 - max(r, 1L) * q / m
    z <- stats::qnorm(1 - (1 - level) / 2)
    data.frame(
      p_value_bh = p_adj,
      ci_low_bh = ifelse(ok, estimate - z * se, NA_real_),
      ci_high_bh = ifelse(ok, estimate + z * se, NA_real_),
      bh_family_size = m, bh_n_significant = r, bh_ci_level = level,
      stringsAsFactors = FALSE)
  }
}

##############################################################
### REGRESSION AND FIGURE CONVENTIONS ########################
##############################################################

#################################
### regression conventions ######
#################################
{
  # The DiD regressor. treat is the time-invariant arm and post is the
  # pair-level period; neither is the interaction.
  DID_REGRESSOR <- "treat_post"
}

#################################
### figure conventions ##########
#################################
{
  # Science supplement text width. Exhibits are included at \linewidth and so
  # render at ~1:1, which is why base_size 11 prints as 11 pt and why panel
  # annotations must be sized against this number rather than against a screen.
  FIG_WIDTH_CM <- 17
  FIG_BASE_SIZE <- 11

  # cairo_pdf, not the default PDF device. The base device has no glyph for
  # U+2192 or the multiplication sign and substitutes silently -- it cost a
  # compile to find on the balance figure, and a second one on the estimation
  # figure.
  FIG_DEVICE <- grDevices::cairo_pdf

  pascm_quintile_contrast_note <- function(label, estimate, low, high) {
    stopifnot(length(estimate) == 1L, length(low) == 1L, length(high) == 1L,
              all(is.finite(c(estimate, low, high))), low <= estimate, estimate <= high)
    sprintf("%s: %.1f percentage points (95%% CI %.1f to %.1f)", label, estimate, low, high)
  }

  # Two quintile plots share an effect scale. Their table contains group ranges and counts.
  pascm_plot_two_panel_shares <- function(a, b, titles, range_headers, contrasts, out) {
    panels <- list(a, b)
    stopifnot(all(vapply(panels, nrow, integer(1)) == 5L),
              length(titles) == 2L, length(range_headers) == 2L, length(contrasts) == 2L)
    limits <- range(a$ci_low, a$ci_high, b$ci_low, b$ci_high, 0)
    ticks <- pretty(limits, n = 6)
    ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
    x_limits <- extendrange(limits, f = 0.045)
    quintiles <- paste0("Q", seq_len(5L))

    FIG_DEVICE(out, width = FIG_WIDTH_CM / 2.54, height = 9.8 / 2.54, pointsize = 10)
    on.exit(dev.off())
    layout(matrix(c(1L, 2L, 3L, 3L), nrow = 2L, byrow = TRUE), heights = c(1.04, 1))
    par(family = "sans", cex = 1, mai = c(0.28, 0.32, 0.25, 0.13))
    y <- rev(seq_along(quintiles))
    for (i in seq_along(panels)) {
      rows <- panels[[i]]
      plot.new()
      plot.window(xlim = x_limits, ylim = c(0.55, 5.45), xaxs = "i", yaxs = "i")
      segments(ticks, 0.7, ticks, 5.3, col = "grey90")
      segments(0, 0.7, 0, 5.3, col = "grey45", lty = "dashed", lwd = 1.2)
      segments(rows$ci_low, y, rows$ci_high, y, col = "black", lwd = 2.4, lend = "butt")
      points(rows$estimate, y, pch = 16, cex = 1.15, col = "black")
      axis(2L, at = y, labels = quintiles, las = 1, tick = FALSE, line = -0.45,
           cex.axis = 0.92)
      axis(1L, at = ticks, labels = paste0(ticks, "%"), tick = FALSE, line = -0.55,
           cex.axis = 0.87, col.axis = "grey25", gap.axis = 0)
      mtext(titles[i], side = 3L, adj = 0, line = 0.12, font = 2, cex = 0.93)
    }

    par(mai = c(0.03, 0.09, 0, 0.09))
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
    text(0.5, 0.97, "Settlement growth relative to synthetic controls (%)", cex = 0.95)
    notes <- contrasts[!is.na(contrasts)]
    text(0.015, c(0.82, 0.72)[seq_along(notes)], notes, adj = 0, cex = 0.85)
    columns <- seq(0.30, 0.93, length.out = 5L)
    text(columns, 0.57, quintiles, font = 2, cex = 0.9)
    segments(0.01, 0.51, 0.995, 0.51, col = "grey40", lwd = 0.7)
    for (i in seq_along(panels)) {
      rows <- panels[[i]]
      line_y <- c(0.43, 0.18)[i]
      text(0.015, line_y, range_headers[i], adj = 0, font = 2, cex = 0.88)
      text(columns, line_y, rows$label, cex = 0.88)
      text(0.015, line_y - 0.11, "Protected areas", adj = 0, cex = 0.87)
      text(columns, line_y - 0.11, formatC(rows$n_pa, format = "d", big.mark = ","),
           cex = 0.88)
      if (i == 1L) segments(0.01, 0.25, 0.995, 0.25, col = "grey83", lwd = 0.7)
    }
    segments(0.01, 0.01, 0.995, 0.01, col = "grey40", lwd = 0.7)
    cat("Wrote", out, "\n")
  }
}

##############################################################
### ARTIFACT CONTRACTS #######################################
##############################################################

###########################################
### embedded PA-SCM diagnostic contract ###
###########################################
{
  # Settlement growth has one fitted-data handoff: its gap database carries
  # both annual gap paths and the per-PA fit diagnostics. Other outcomes retain
  # the older two-artifact gap + diagnostics contract below.
  papanel_scm_embedded_diag_names <- c(
    "n_donors", "n_post", "pre_level", "sd_pre", "nrmse_ascm",
    "base_1985_per_cell", "lambda_a_cv", "cv_ok", "qp_gap",
    "donors_static", "rmspe_pre_scm", "rmspe_pre_ascm",
    "rmspe_post_scm", "gap_post_scm", "gap_post_ascm", "cf_negative",
    "cf_worst_neg", "ratio", "n_placebo", "placebo_ratio_med", "p_ratio",
    "p_pos", "eff_donors", "w_max", "hull", "n_donor_below")

  validate_papanel_scm_gap_artifact <- function(gaps) {
    req <- c("pa_uid", "run_id", "gid_0", "cohort", "n_cells", "no_growth",
             "n_pre", "year", "k", "gap_ascm", "gap_scm", "sample", "spec",
             papanel_scm_embedded_diag_names)
    miss <- setdiff(req, names(gaps))
    if (length(miss)) {
      stop("The PA-SCM gap artifact predates embedded diagnostics. Missing: ",
           paste(miss, collapse = ", "), ". Rebuild or migrate the owning fit.")
    }
    if (anyDuplicated(gaps[c("pa_uid", "year")])) {
      stop("The PA-SCM gap artifact has duplicate (pa_uid, year) rows.")
    }
    if (anyNA(gaps[c("pa_uid", "gid_0", "year", "k", "n_cells",
                     "gap_ascm", "gap_scm")]) || any(gaps$n_cells <= 0)) {
      stop("The PA-SCM gap artifact carries NA in a key/outcome field or a ",
           "non-positive n_cells value.")
    }
    rr <- unique(trimws(as.character(gaps$run_id)))
    if (length(rr) != 1L || !nzchar(rr) || anyNA(gaps$run_id)) {
      stop("The PA-SCM gap artifact does not identify exactly one fit run.")
    }
    const <- c("run_id", "gid_0", "cohort", "n_cells", "no_growth", "n_pre",
               "sample", "spec", papanel_scm_embedded_diag_names)
    bad <- vapply(const, function(nm) {
      any(vapply(split(gaps[[nm]], gaps$pa_uid), function(z) {
        length(unique(z[!is.na(z)])) > 1L ||
          (anyNA(z) && !all(is.na(z)))
      }, logical(1)))
    }, logical(1))
    if (any(bad)) {
      stop("Embedded PA diagnostics vary within pa_uid: ",
           paste(const[bad], collapse = ", "), ".")
    }
    dg <- gaps[!duplicated(gaps$pa_uid),
               c("pa_uid", "run_id", "gid_0", "cohort", "n_cells", "no_growth",
                 "n_pre", papanel_scm_embedded_diag_names), drop = FALSE]
    row.names(dg) <- NULL
    dg
  }

  # The two WDPA ownership columns of the pair panel. They are attributes of
  # the World Database on Protected Areas, so the public data deposit carries
  # the pair panel without them until code/paurban.data.deposit.restore.R has
  # restored them from a WDPA download. The pair-panel producer always writes
  # both; a file with exactly one of them is structurally wrong.
  pascm_wdpa_ownership_cols <- c("own_type", "own_type_lookup_md5")

  # Columns to request from the pair panel by a script that does not analyse
  # ownership: the two ownership columns are dropped from the request when the
  # file does not carry them, everything else stays required.
  pascm_optional_ownership_cols <- function(path, cols) {
    setdiff(cols, setdiff(pascm_wdpa_ownership_cols,
                          fst::metadata_fst(path)$columnNames))
  }

  # Called first by every script that analyses a WDPA attribute.
  pascm_require_wdpa_cols <- function(path, cols) {
    miss <- setdiff(cols, fst::metadata_fst(path)$columnNames)
    if (length(miss)) {
      stop("The settlement-growth pair panel carries no ",
           paste(miss, collapse = ", "), ".\n  These are attributes of the ",
           "World Database on Protected Areas and are not part of the public ",
           "data deposit.\n  Restore them with ",
           "code/paurban.data.deposit.restore.R, or rebuild the pair panel ",
           "from the raw inputs.")
    }
    invisible(TRUE)
  }

  pascm_settlement_growth_pa_arm <- function(pan) {
    country_miss <- setdiff(countryvar_interface_names, names(pan))
    if (length(country_miss)) {
      stop("The settlement-growth pseudopanel predates the canonical 17-field ",
           "country interface. Missing: ", paste(country_miss, collapse = ", "),
           ".\n  Rebuild it with code/paurban.data.pascm.pseudopanel.settlement.growth.R.")
    }
    # Ownership is validated whenever the panel carries it (see
    # pascm_wdpa_ownership_cols above).
    has_own <- pascm_wdpa_ownership_cols %in% names(pan)
    if (any(has_own) && !all(has_own)) {
      stop("The settlement-growth pseudopanel carries one WDPA ownership ",
           "column without the other. Rebuild its owning data stage.")
    }
    has_own <- all(has_own)
    req <- c("unit_id", "arm", "pair_id", "year", "k", "y", "gap_ascm",
             "gap_scm", "fit_run_id", "gid_0",
             if (has_own) pascm_wdpa_ownership_cols,
             "n_cells", "no_growth", "sd_pre",
             "nrmse_ascm", "sample", "spec", "pair_spec")
    miss <- setdiff(req, names(pan))
    if (length(miss)) {
      stop("The settlement-growth pseudopanel is missing: ",
           paste(miss, collapse = ", "), ". Rebuild its owning data stage.")
    }
    if (any(!pan$arm %in% c(0L, 1L)) ||
        anyDuplicated(pan[c("pair_id", "year", "arm")])) {
      stop("The settlement-growth pseudopanel is not uniquely paired by ",
           "(pair_id, year, arm).")
    }
    py <- unique(pan[c("pair_id", "year")])
    if (nrow(pan) != 2L * nrow(py) ||
        sum(pan$arm == 1L) != sum(pan$arm == 0L)) {
      stop("The settlement-growth pseudopanel does not contain two balanced ",
           "arms for every pair-year.")
    }
    rr <- unique(trimws(as.character(pan$fit_run_id)))
    if (length(rr) != 1L || !nzchar(rr) || anyNA(pan$fit_run_id)) {
      stop("The settlement-growth pseudopanel does not identify one fit run.")
    }

    # The interface describes the protected area and therefore the pair, not
    # either donor geography or one arm. It must be identical across years and
    # arms within pair_id, while retaining legitimate all-NA country gaps.
    pair_fields <- c("gid_0", if (has_own) pascm_wdpa_ownership_cols,
                     countryvar_interface_names)
    pair_ref <- pan[!duplicated(pan$pair_id), c("pair_id", pair_fields),
                    drop = FALSE]
    pair_i <- match(pan$pair_id, pair_ref$pair_id)
    bad_pair <- vapply(pair_fields, function(v) {
      any(!countryvar_same_or_na(pan[[v]], pair_ref[[v]][pair_i]))
    }, logical(1))
    if (any(bad_pair)) {
      stop("Settlement-growth pair attributes vary within pair_id: ",
           paste(pair_fields[bad_pair], collapse = ", "), ".")
    }
    if (has_own) {
      if (anyNA(pair_ref$own_type) ||
          !setequal(unique(pair_ref$own_type), wdpa_ownership_levels)) {
        stop("Settlement-growth ownership values are missing or differ from the ",
             "eight-category WDPA contract.")
      }
      own_hash <- unique(trimws(as.character(pair_ref$own_type_lookup_md5)))
      if (length(own_hash) != 1L || !nzchar(own_hash) ||
          anyNA(pair_ref$own_type_lookup_md5)) {
        stop("Settlement-growth ownership mapping has no single lookup hash.")
      }
    }

    # A fixed-baseline country field is single-valued within gid_0. An all-NA
    # source country is allowed; a mixture of NA and non-NA values is not.
    pair_ref$gid_0 <- as.character(pair_ref$gid_0)
    country_ref <- pair_ref[!duplicated(pair_ref$gid_0), , drop = FALSE]
    country_i <- match(pair_ref$gid_0, country_ref$gid_0)
    bad_country <- vapply(countryvar_interface_names, function(v) {
      any(!countryvar_same_or_na(pair_ref[[v]], country_ref[[v]][country_i]))
    }, logical(1))
    if (any(bad_country)) {
      stop("Settlement-growth country fields are not single-valued within gid_0: ",
           paste(countryvar_interface_names[bad_country], collapse = ", "), ".")
    }

    pa <- pan[pan$arm == 1L, , drop = FALSE]
    pa$pa_uid <- pa$pair_id
    pa <- pa[order(pa$pa_uid, pa$year), , drop = FALSE]
    row.names(pa) <- NULL
    pa
  }
}

#################################
### PA-SCM artifact contract ####
#################################
{
  # Gap databases and their one-row-per-PA diagnostics are a single producer
  # transaction. A matching PA set is not enough: a partial rerun can preserve
  # that set while changing values. Every producer therefore stamps both with
  # one run_id, and every consumer calls this before screening or aggregation.
  validate_papanel_scm_artifacts <- function(gaps, dg) {
    gap_req <- c("pa_uid", "gid_0", "year", "k", "n_cells", "gap_ascm",
                 "gap_scm", "sample", "spec", "run_id")
    dg_req  <- c("pa_uid", "gid_0", "n_cells", "run_id")
    gm <- setdiff(gap_req, names(gaps))
    dm <- setdiff(dg_req, names(dg))
    if (length(gm) || length(dm)) {
      stop("PA-SCM artifacts predate the required contract. Missing gaps: ",
           paste(gm, collapse = ", "), "; diagnostics: ",
           paste(dm, collapse = ", "), ". Refit the owning producer.")
    }
    if (anyNA(gaps[gap_req[1:7]]) || anyNA(dg[dg_req[1:3]])) {
      stop("PA-SCM artifacts carry NA in a key, outcome, or cell-count field.")
    }
    if (anyDuplicated(gaps[c("pa_uid", "year")])) {
      stop("The PA-SCM gap database has duplicate (pa_uid, year) rows.")
    }
    if (anyDuplicated(dg$pa_uid)) {
      stop("The PA-SCM diagnostics have duplicate pa_uid rows.")
    }
    if (!setequal(unique(gaps$pa_uid), dg$pa_uid)) {
      stop("The PA-SCM gap database and diagnostics cover different PA sets.")
    }
    if (any(gaps$n_cells <= 0) || any(dg$n_cells <= 0)) {
      stop("The PA-SCM artifacts carry a non-positive n_cells value.")
    }
    nc <- tapply(gaps$n_cells, gaps$pa_uid, function(z) length(unique(z)))
    if (any(nc != 1L)) {
      stop("n_cells varies within pa_uid in the PA-SCM gap database.")
    }
    gp <- gaps[!duplicated(gaps$pa_uid), c("pa_uid", "gid_0", "n_cells")]
    di <- match(gp$pa_uid, dg$pa_uid)
    if (anyNA(di) || any(as.character(gp$gid_0) != as.character(dg$gid_0[di])) ||
        any(as.numeric(gp$n_cells) != as.numeric(dg$n_cells[di]))) {
      stop("PA-SCM gap keys disagree with their diagnostics rows.")
    }
    if (anyNA(gaps$run_id) || anyNA(dg$run_id)) {
      stop("PA-SCM gap or diagnostics run_id is missing.")
    }
    gr <- unique(trimws(as.character(gaps$run_id)))
    dr <- unique(trimws(as.character(dg$run_id)))
    if (length(gr) != 1L || length(dr) != 1L || !identical(gr, dr) ||
        !nzchar(gr)) {
      stop("PA-SCM gap and diagnostics run_id values do not identify one run.")
    }
    invisible(gr)
  }
}
