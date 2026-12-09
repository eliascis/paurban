###############################################################
### paurban.data.pa.urban.proximity.R #########################
### DISTANCE FROM FOCAL PROTECTED AREAS TO URBAN CENTRES ######
###############################################################
#
# Purpose: Measure how far each focal PA lies from the nearest urban centre at
#          baseline. An urban centre is a GHS-SMOD 2000 cell of class 30
#          (Degree of Urbanisation). Distance is the great-circle distance
#          between cell centres, from every eligible focal-PA cell to its
#          nearest urban-centre cell, summarised per PA. The output is a
#          PA-level, downstream covariate. It never enters the donor pool,
#          synthetic-control fit, or fitted-gap artifact.
#
# Input:   data/store/paurban.data.padonors.rds + .manifest.Rds
#          data/external/GHS_SMOD/.../GHS_SMOD_E2000_...tif
#
# Output:  data/store/paurban.data.pa.urban.proximity.fst
#          data/store/paurban.data.pa.urban.proximity.fst.manifest.Rds

source("code/paurban.config.R")

suppressPackageStartupMessages(library(s2))

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  SMOD_YEAR          <- 2000L
  SMOD_RELEASE       <- "GHS-SMOD R2023A V2-0"
  SMOD_CLASSES       <- c(10L, 11L, 12L, 13L, 21L, 22L, 23L, 30L)
  URBAN_CENTRE_CLASS <- 30L
  MOLLWEIDE_RADIUS_M <- 6378137     # the semi-major axis the grid's CRS declares
  ROW_BLOCK          <- 500L        # raster rows per read
  QUERY_CHUNK        <- 500000L     # PA cells per nearest-neighbour call
  N_CHECK_PROJECTION <- 1000L
  N_CHECK_NEAREST    <- 500L
  SEED               <- 20261118L
  DISTANCE_DEFINITION <- paste0(
    "great-circle distance in km between project-grid cell centres, from each ",
    "eligible focal-PA cell to the nearest GHS-SMOD urban-centre cell; cells ",
    "that are themselves urban-centre cells have distance 0")

  paths$proximity <- file.path(
    paths$store_dir, "paurban.data.pa.urban.proximity.fst")
  paths$proximity_manifest <- artifact_manifest_path(paths$proximity)
  paths$padonors_manifest <- artifact_manifest_path(paths$padonors)
  paths$smod_2000 <- smod_layers$smod_2000

  # Project-grid cell id -> longitude and latitude of the cell centre. The
  # inverse Mollweide has a closed form, so no PROJ database is involved. The
  # grid is equal-area, not equidistant: distances must not be taken on it.
  cell_lonlat <- function(cells) {
    cells <- as.integer(cells)
    row <- (cells - 1L) %/% grid_ncols + 1L
    col <- (cells - 1L) %% grid_ncols + 1L
    x <- grid_xmin + (col - 0.5) * grid_res
    y <- grid_ymax - (row - 0.5) * grid_res
    s <- y / (sqrt(2) * MOLLWEIDE_RADIUS_M)
    if (anyNA(s) || any(abs(s) >= 1)) {
      stop("A cell centre lies on or beyond the pole line of the projection.")
    }
    theta <- asin(s)
    lon <- 180 * x / (2 * sqrt(2) * MOLLWEIDE_RADIUS_M * cos(theta))
    lat <- 180 / pi * asin((2 * theta + sin(2 * theta)) / pi)
    if (any(!is.finite(lon)) || any(!is.finite(lat)) || any(abs(lon) > 180)) {
      stop("A cell centre lies outside the valid area of the projection.")
    }
    cbind(lon = lon, lat = lat)
  }

  haversine_m <- function(lon1, lat1, lon2, lat2, radius) {
    r <- pi / 180
    a <- sin((lat2 - lat1) * r / 2)^2 +
      cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
    2 * radius * asin(pmin(1, sqrt(a)))
  }
}

#################################
### input contracts #############
#################################
{
  cat("=== Distance from focal protected areas to urban centres ===\n")
  required <- c(paths$padonors, paths$padonors_manifest, paths$smod_2000)
  missing <- required[!file.exists(required)]
  if (length(missing)) {
    stop("Missing input(s):\n  ", paste(missing, collapse = "\n  "))
  }

  padonors_manifest <- readRDS(paths$padonors_manifest)
  if (!identical(padonors_manifest$producer,
                 "code/paurban.data.padonors.R")) {
    stop("The PA-donor manifest does not name the expected producer.")
  }
  validate_file_fingerprint(paths$padonors, padonors_manifest$output,
                            "PA donor-pool artifact")

  smod <- rast(paths$smod_2000)
  assert_project_grid(smod, "GHS-SMOD 2000")

  cat("  reading exact focal-PA cells\n")
  pool <- readRDS(paths$padonors)
  pa <- pool$pa[, c("pa_uid", "wdpaid", "gid_0", "n_pixels_eligible")]
  pa_cells <- pool$pa_cells
  rm(pool)
  invisible(gc())

  if (nrow(pa) != length(pa_cells) || anyDuplicated(pa$pa_uid) ||
      anyDuplicated(pa$wdpaid) || anyNA(pa) ||
      !identical(names(pa_cells), as.character(pa$wdpaid)) ||
      !identical(as.integer(lengths(pa_cells)),
                 as.integer(pa$n_pixels_eligible))) {
    stop("The focal-PA registry and pa_cells list are not aligned one-to-one.")
  }
  if (any(lengths(pa_cells) == 0L) ||
      any(vapply(pa_cells, anyNA, logical(1)))) {
    stop("A focal PA has no eligible cells or an NA cell identifier.")
  }
  if (any(vapply(pa_cells, anyDuplicated, integer(1)) != 0L)) {
    stop("A focal PA repeats an eligible project-grid cell.")
  }
  cat(sprintf("  %s focal PAs validated\n", fmt_n(nrow(pa))))
}

#################################
### urban-centre cells ##########
#################################
{
  cat("\n=== Reading GHS-SMOD 2000 urban-centre cells ===\n")
  t_smod <- proc.time()

  n_blocks <- ceiling(grid_nrows / ROW_BLOCK)
  uc_parts <- vector("list", n_blocks)
  class_count <- setNames(numeric(length(SMOD_CLASSES)), SMOD_CLASSES)

  readStart(smod)
  for (b in seq_len(n_blocks)) {
    row_from <- (b - 1L) * ROW_BLOCK + 1L
    n_rows <- min(ROW_BLOCK, grid_nrows - row_from + 1L)
    v <- readValues(smod, row = row_from, nrows = n_rows,
                    col = 1L, ncols = grid_ncols)
    if (length(v) != n_rows * grid_ncols) {
      stop("A GHS-SMOD row block did not return the expected number of cells.")
    }
    k <- match(v, SMOD_CLASSES)
    unknown <- is.na(k) & !is.na(v)
    if (any(unknown)) {
      stop("GHS-SMOD carries a value outside its eight classes: ",
           paste(unique(v[unknown]), collapse = ", "))
    }
    class_count <- class_count + tabulate(k, nbins = length(SMOD_CLASSES))
    hit <- which(k == match(URBAN_CENTRE_CLASS, SMOD_CLASSES))
    uc_parts[[b]] <- as.integer((row_from - 1L) * grid_ncols + hit)
    rm(v, k, unknown, hit)
  }
  readStop(smod)

  uc_cells <- unlist(uc_parts, use.names = FALSE)
  rm(uc_parts)
  invisible(gc())
  if (!length(uc_cells) || anyNA(uc_cells) || anyDuplicated(uc_cells) ||
      length(uc_cells) != class_count[as.character(URBAN_CENTRE_CLASS)]) {
    stop("The urban-centre cell ledger is empty, repeated or miscounted.")
  }

  # Every urban-centre cell is a target. Keeping only the boundary cells of
  # each centre is exact on the plane but not on this grid, where the shear of
  # the projection can make an interior cell the nearest one.
  uc_ll <- cell_lonlat(uc_cells)
  cat(sprintf("  %s urban-centre cells (%s)\n", fmt_n(length(uc_cells)),
              elapsed_min(t_smod)))
}

#################################
### distances at PA cells #######
#################################
{
  cat("\n=== Great-circle distance from PA cells to the nearest urban centre ===\n")
  t_dist <- proc.time()

  flat <- unlist(pa_cells, use.names = FALSE)
  pa_len <- as.integer(lengths(pa_cells))
  rm(pa_cells)
  query_cells <- sort(unique(flat))
  query_ll <- cell_lonlat(query_cells)
  cat(sprintf("  %s PA-cell memberships, %s distinct cells\n",
              fmt_n(length(flat)), fmt_n(length(query_cells))))

  # Gate 1: the closed-form inverse projection against GDAL, which reads the
  # CRS from the raster itself.
  if (!nzchar(Sys.which("gdaltransform")) || !nzchar(Sys.which("gdalsrsinfo"))) {
    stop("gdaltransform and gdalsrsinfo are needed to check the projection.")
  }
  set.seed(SEED)
  chk <- sort(sample.int(length(query_cells),
                         min(N_CHECK_PROJECTION, length(query_cells))))
  chk_cells <- query_cells[chk]
  chk_row <- (chk_cells - 1L) %/% grid_ncols + 1L
  chk_col <- (chk_cells - 1L) %% grid_ncols + 1L
  wkt_file <- tempfile(fileext = ".wkt")
  xy_file <- tempfile(fileext = ".txt")
  writeLines(system2("gdalsrsinfo", c("-o", "wkt", shQuote(paths$smod_2000)),
                     stdout = TRUE), wkt_file)
  writeLines(sprintf("%.3f %.3f",
                     grid_xmin + (chk_col - 0.5) * grid_res,
                     grid_ymax - (chk_row - 0.5) * grid_res), xy_file)
  gdal_out <- system2(
    "gdaltransform",
    c("-s_srs", shQuote(wkt_file), "-t_srs",
      shQuote("+proj=longlat +datum=WGS84 +no_defs")),
    stdin = xy_file, stdout = TRUE)
  unlink(c(wkt_file, xy_file))
  gdal_ll <- do.call(rbind, lapply(strsplit(trimws(gdal_out), " +"),
                                   function(z) as.numeric(z[1:2])))
  if (!is.matrix(gdal_ll) || nrow(gdal_ll) != length(chk) || anyNA(gdal_ll)) {
    stop("gdaltransform did not return one coordinate pair per checked cell.")
  }
  projection_error_deg <- max(abs(gdal_ll - query_ll[chk, , drop = FALSE]))
  if (!is.finite(projection_error_deg) || projection_error_deg > 1e-6) {
    stop(sprintf("The inverse projection differs from GDAL by %.3e degrees.",
                 projection_error_deg))
  }
  cat(sprintf("  inverse projection matches GDAL on %s cells (max %.1e deg)\n",
              fmt_n(length(chk)), projection_error_deg))

  earth_radius_m <- s2_earth_radius_meters()
  targets <- s2_geog_point(uc_ll[, "lon"], uc_ll[, "lat"])
  dist_km <- numeric(length(query_cells))
  n_chunks <- ceiling(length(query_cells) / QUERY_CHUNK)
  for (j in seq_len(n_chunks)) {
    ii <- ((j - 1L) * QUERY_CHUNK + 1L):min(j * QUERY_CHUNK, length(query_cells))
    q <- s2_geog_point(query_ll[ii, "lon"], query_ll[ii, "lat"])
    nearest <- s2_closest_feature(q, targets)
    if (anyNA(nearest)) stop("A PA cell has no nearest urban-centre cell.")
    dist_km[ii] <- s2_distance(q, targets[nearest], radius = earth_radius_m) / 1000
    rm(q, nearest)
    if (j %% 5L == 0L || j == n_chunks) {
      cat(sprintf("  chunk %d/%d (%s)\n", j, n_chunks, elapsed_min(t_dist)))
    }
  }
  rm(targets)
  invisible(gc())
  if (anyNA(dist_km) || any(!is.finite(dist_km)) || any(dist_km < 0)) {
    stop("A PA-cell distance is missing, non-finite or negative.")
  }

  # Gate 2: the nearest-neighbour search against an exhaustive search.
  bf <- sort(sample.int(length(query_cells),
                        min(N_CHECK_NEAREST, length(query_cells))))
  bf_km <- vapply(bf, function(i) {
    min(haversine_m(query_ll[i, "lon"], query_ll[i, "lat"],
                    uc_ll[, "lon"], uc_ll[, "lat"], earth_radius_m)) / 1000
  }, numeric(1))
  nearest_error_m <- max(abs(bf_km - dist_km[bf])) * 1000
  if (!is.finite(nearest_error_m) || nearest_error_m > 1) {
    stop(sprintf("The nearest-neighbour search differs from an exhaustive search by %.3f m.",
                 nearest_error_m))
  }
  cat(sprintf("  nearest-neighbour search matches an exhaustive search on %s cells (max %.1e m)\n",
              fmt_n(length(bf)), nearest_error_m))

  # Gate 3: distance is zero exactly on the urban-centre cells.
  on_centre <- query_cells %in% uc_cells
  if (any(dist_km[on_centre] != 0) || any(dist_km[!on_centre] <= 0)) {
    stop("Distance is not zero exactly on the urban-centre cells.")
  }
  cat(sprintf("  %s distinct PA cells lie inside an urban centre\n",
              fmt_n(sum(on_centre))))
  rm(uc_ll, query_ll)
  invisible(gc())
}

#################################
### PA-level summary ############
#################################
{
  cat("\n=== Summarising distance per focal PA ===\n")
  map <- match(flat, query_cells)
  if (anyNA(map)) stop("A PA cell was lost from the distance ledger.")
  d_flat <- dist_km[map]
  rm(map, flat, dist_km, query_cells)

  pa_end <- cumsum(pa_len)
  pa_start <- pa_end - pa_len + 1L
  if (pa_end[length(pa_end)] != length(d_flat)) {
    stop("The PA cell ledger does not recombine to the distance vector.")
  }
  stat <- vapply(seq_len(nrow(pa)), function(i) {
    v <- d_flat[pa_start[i]:pa_end[i]]
    c(min(v), mean(v), stats::median(v), max(v))
  }, numeric(4))
  rm(d_flat)
  invisible(gc())

  out <- data.frame(
    pa_uid = pa$pa_uid,
    wdpaid = pa$wdpaid,
    gid_0 = pa$gid_0,
    n_pa_cells = pa$n_pixels_eligible,
    smod_year = SMOD_YEAR,
    urban_centre_class = URBAN_CENTRE_CLASS,
    dist_min_km = stat[1L, ],
    dist_mean_km = stat[2L, ],
    dist_median_km = stat[3L, ],
    dist_max_km = stat[4L, ],
    distance_definition = DISTANCE_DEFINITION,
    stringsAsFactors = FALSE) %>%
    arrange(pa_uid)
}

#################################
### output contract #############
#################################
{
  cat("\n=== Validating and writing PA-level proximity artifact ===\n")
  dist_cols <- c("dist_min_km", "dist_mean_km", "dist_median_km", "dist_max_km")
  if (nrow(out) != nrow(pa) || anyDuplicated(out$pa_uid) || anyNA(out) ||
      any(!is.finite(as.matrix(out[dist_cols])))) {
    stop("The proximity output is not one complete row per focal PA.")
  }
  tol <- 1e-9
  if (any(out$dist_min_km < 0) ||
      any(out$dist_min_km > out$dist_median_km + tol) ||
      any(out$dist_median_km > out$dist_max_km + tol) ||
      any(out$dist_min_km > out$dist_mean_km + tol) ||
      any(out$dist_mean_km > out$dist_max_km + tol) ||
      any(out$dist_max_km > pi * earth_radius_m / 1000)) {
    stop("The proximity output violates the ordering or bounds of its distances.")
  }

  atomic_write_fst(out, paths$proximity)
  write_artifact_manifest(
    paths$proximity,
    producer = "code/paurban.data.pa.urban.proximity.R",
    inputs = list(
      padonors = padonors_manifest$output,
      smod_2000 = file_fingerprint(paths$smod_2000, "md5")),
    contract = list(
      n_pa = nrow(pa),
      n_rows = nrow(out),
      smod_year = SMOD_YEAR,
      smod_release = SMOD_RELEASE,
      urban_centre_class = URBAN_CENTRE_CLASS,
      n_urban_centre_cells = length(uc_cells),
      smod_class_cells = class_count,
      distance_definition = DISTANCE_DEFINITION,
      targets = "all urban-centre cells",
      earth_radius_m = earth_radius_m,
      mollweide_radius_m = MOLLWEIDE_RADIUS_M,
      cell_size_m = grid_res,
      projection_check_max_deg = projection_error_deg,
      nearest_check_max_m = nearest_error_m))

  cat(sprintf("  wrote %s (%s rows)\n", paths$proximity, fmt_n(nrow(out))))
  cat(sprintf("  PAs touching an urban centre (minimum distance 0): %s\n",
              fmt_n(sum(out$dist_min_km == 0))))
}

cat(sprintf("\n=== PA urban-proximity artifact complete (%s) ===\n",
            elapsed_min(t_start)))
cat("Artifact: ", paths$proximity, "\n", sep = "")
cat("Manifest: ", paths$proximity_manifest, "\n", sep = "")
