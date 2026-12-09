##############################################################
### paurban.data.settlement.R ################################
### Warp annual WSF settlement extent onto the project grid ##
##############################################################
#
# Purpose: Warp the annual cumulative settlement extent onto the 1-km project
#          grid for every land tile, giving one settled-share raster per year.
#          The PA-level panel reads these rasters.
#
# Input:   The WSF Evolution COG, read IN PLACE from the shared research
#          database (paths$wsf_source). Not staged into data/external/; see the
#          fingerprint block in paurban.data.external.R for why.
#          data/external/built/ (GHSL built-up 2000, the land mask)
#
# Output:  data/store/paurban.data.settlement.grid.<year>.tif  (31 rasters)
#          data/store/paurban.data.settlement.grids.manifest.Rds
#          Units:   settled SHARE of each 1-km cell, on [0, 1]. Consumers
#                   convert to m^2 at the point of use.
#


source("code/paurban.config.R")

t_start <- proc.time()

############################
### warp helpers ###########
############################
{
  # Ported from agora/code/agora.data.wsf.by-year.100m.R, which solved the same
  # reclassify-then-warp problem against the same source. The ONLY substantive
  # change is the mapping in write_binary_vrt(): cumulative here, single-year
  # there. Kept local to this script rather than added to config.R, because
  # nothing else in the pipeline reclassifies a raster.

  wsf_binary_vrt <- function(year) {
    file.path(paths$tmp_dir, sprintf("settlement_%d.binary.vrt", year))
  }
  wsf_stack_vrt <- file.path(paths$tmp_dir, "settlement.stack.vrt")
  wsf_multiband <- file.path(paths$tmp_dir, "settlement.projgrid.multiband.tif")
  wsf_mosaic_vrt <- function(year) {
    file.path(paths$tmp_dir, sprintf("settlement_%d.mosaic.vrt", year))
  }
  # The only one of these five that is NOT scratch. The VRTs and the tiles are
  # intermediates this script can rebuild; the per-year mosaics are read by
  # paurban.data.papanel.R at the donor surface, so they live in data/store and
  # are addressed through settlement_grid_raster() in paurban.config.R.
  wsf_band <- function(year) settlement_grid_raster(year)

  xml_escape <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    x <- gsub("\"", "&quot;", x, fixed = TRUE)
    x
  }

  fmt_num <- function(x) formatC(x, digits = 16L, format = "fg", flag = "#")

  # Every call routed through here is short -- seconds, not minutes. The one long
  # step is the tiled warp, which runs under mclapply and calls system2()
  # directly so each worker can hand back its own error text. This helper used to
  # carry a stream = TRUE branch that let gdalwarp's progress bar reach the
  # console during the single global warp; tiling replaced that warp, so the
  # branch was dead and is gone.
  run_cmd <- function(cmd, args, label) {
    out <- system2(cmd, args, stdout = TRUE, stderr = TRUE)
    code <- attr(out, "status")
    if (!is.null(code) && code != 0L) {
      cat(paste(utils::tail(out, 20), collapse = "\n"), "\n")
      stop(sprintf("%s failed for %s (exit %s)", cmd, label, code))
    }
    invisible(out)
  }

  read_gdal_info <- function(path) {
    out <- system2("gdalinfo", c("-json", shQuote(path)), stdout = TRUE)
    jsonlite::fromJSON(paste(out, collapse = "\n"), simplifyVector = FALSE)
  }

  # THE TILE CACHE IS KEYED ON POSITION ONLY, SO IT NEEDS A CONTENT FINGERPRINT.
  #
  # warp_tile() reuses tile_<row>_<col>.tif whenever it exists, which is what
  # makes a killed run resumable. But (row, col) says nothing about WHAT was
  # warped into that tile: tiles built against earlier reclassification VRTs
  # would be reused silently, and range, monotonicity and the warp QC of one
  # year are all blind to stale content.
  #
  # So the tiles carry a manifest of everything that determines their content.
  # Plain text rather than a hash, so a mismatch can be read and diagnosed
  # instead of merely reported.
  warp_manifest_text <- function(tile_px) {
    files <- c(vapply(WSF_YEARS, wsf_binary_vrt, character(1)), wsf_stack_vrt)
    c("contract\tpaurban_wsf_tiles_v1",
      sprintf("source\t%s", paths$wsf_source),
      sprintf("source_size\t%.0f", file.size(paths$wsf_source)),
      sprintf("source_md5\t%s", wsf_fingerprint$value),
      sprintf("tile_px\t%d", tile_px),
      sprintf("grid\t%d x %d @ %g", grid_nrows, grid_ncols, grid_res),
      sprintf("years\t%d-%d (%d)", min(WSF_YEARS), max(WSF_YEARS),
              length(WSF_YEARS)),
      sprintf("%s\t%s", basename(files), unname(tools::md5sum(files))))
  }

  # One virtual band holding the cumulative settled mask for `year`.
  #
  # THE MAPPING IS THE WHOLE POINT: [0,0]=0 keeps "never settled" as a real 0
  # rather than a gap, [1,year]=1 marks every pixel first detected at or before
  # `year` -- that is what makes the series a STOCK -- and [year+1,999999]=0
  # excludes everything detected later. No NoDataValue is declared on the band
  # and no <NODATA> on the source, so the file's declared NoData=0 is ignored
  # here as well as at the warp.
  write_binary_vrt <- function(year, info, source_path, vrt_path) {
    size <- unlist(info$size)
    band <- info$bands[[1]]
    gt   <- unlist(info$geoTransform)
    crs_wkt <- info$coordinateSystem$wkt
    axis_mapping <- unlist(info$coordinateSystem$dataAxisToSRSAxisMapping)
    if (length(axis_mapping) != 2L) axis_mapping <- c(1L, 2L)
    block <- unlist(band$block)
    if (length(block) != 2L) block <- c(size[[1]], 1L)

    mapping <- sprintf("[0,0]=0;[1,%d]=1;[%d,999999]=0", year, year + 1L)

    vrt <- c(
      sprintf("<VRTDataset rasterXSize=\"%d\" rasterYSize=\"%d\">",
              size[[1]], size[[2]]),
      sprintf("  <SRS dataAxisToSRSAxisMapping=\"%s\">%s</SRS>",
              paste(axis_mapping, collapse = ","), xml_escape(crs_wkt)),
      sprintf("  <GeoTransform>%s</GeoTransform>",
              paste(fmt_num(gt), collapse = ", ")),
      "  <VRTRasterBand dataType=\"Float32\" band=\"1\" subClass=\"VRTDerivedRasterBand\">",
      "    <SimpleSource>",
      sprintf("      <SourceFilename relativeToVRT=\"0\">%s</SourceFilename>",
              xml_escape(normalizePath(source_path, mustWork = TRUE))),
      "      <SourceBand>1</SourceBand>",
      sprintf(paste0("      <SourceProperties RasterXSize=\"%d\" RasterYSize=\"%d\" ",
                     "DataType=\"%s\" BlockXSize=\"%d\" BlockYSize=\"%d\" />"),
              size[[1]], size[[2]], band$type, block[[1]], block[[2]]),
      sprintf("      <SrcRect xOff=\"0\" yOff=\"0\" xSize=\"%d\" ySize=\"%d\" />",
              size[[1]], size[[2]]),
      sprintf("      <DstRect xOff=\"0\" yOff=\"0\" xSize=\"%d\" ySize=\"%d\" />",
              size[[1]], size[[2]]),
      "    </SimpleSource>",
      "    <PixelFunctionType>reclassify</PixelFunctionType>",
      sprintf("    <PixelFunctionArguments mapping=\"%s\" />", mapping),
      "    <SourceTransferType>Float32</SourceTransferType>",
      "  </VRTRasterBand>",
      "</VRTDataset>"
    )
    writeLines(vrt, vrt_path, useBytes = TRUE)
  }

  # Stack the per-year masks into one N-band dataset. All bands read the same
  # underlying file, so gdalwarp can serve every band of a destination chunk
  # from one set of cached source blocks -- that is what turns 31 passes over a
  # 5.7 GB source into approximately one.
  write_stack_vrt <- function(years, info, stack_path) {
    size <- unlist(info$size)
    gt   <- unlist(info$geoTransform)
    crs_wkt <- info$coordinateSystem$wkt
    axis_mapping <- unlist(info$coordinateSystem$dataAxisToSRSAxisMapping)
    if (length(axis_mapping) != 2L) axis_mapping <- c(1L, 2L)

    vrt <- c(
      sprintf("<VRTDataset rasterXSize=\"%d\" rasterYSize=\"%d\">",
              size[[1]], size[[2]]),
      sprintf("  <SRS dataAxisToSRSAxisMapping=\"%s\">%s</SRS>",
              paste(axis_mapping, collapse = ","), xml_escape(crs_wkt)),
      sprintf("  <GeoTransform>%s</GeoTransform>",
              paste(fmt_num(gt), collapse = ", "))
    )
    for (i in seq_along(years)) {
      vrt <- c(
        vrt,
        sprintf("  <VRTRasterBand dataType=\"Float32\" band=\"%d\">", i),
        "    <SimpleSource>",
        sprintf("      <SourceFilename relativeToVRT=\"0\">%s</SourceFilename>",
                xml_escape(normalizePath(wsf_binary_vrt(years[[i]]),
                                         mustWork = TRUE))),
        "      <SourceBand>1</SourceBand>",
        sprintf("      <SrcRect xOff=\"0\" yOff=\"0\" xSize=\"%d\" ySize=\"%d\" />",
                size[[1]], size[[2]]),
        sprintf("      <DstRect xOff=\"0\" yOff=\"0\" xSize=\"%d\" ySize=\"%d\" />",
                size[[1]], size[[2]]),
        "    </SimpleSource>",
        "  </VRTRasterBand>"
      )
    }
    writeLines(c(vrt, "</VRTDataset>"), stack_path, useBytes = TRUE)
  }
}

############################
### check inputs ###########
############################
{
  cat("=== Checking WSF Evolution source ===\n")

  # Hard stop, not light.R's soft skip: there is exactly one source raster and
  # its absence is a real failure, not a partial series.
  if (!file.exists(paths$wsf_source)) {
    stop("WSF Evolution raster not found:\n  ", paths$wsf_source,
         "\n  It lives in the shared research database. Run",
         " code/paurban.data.external.R\n  to fingerprint it, and see",
         " built-up/DLR-WSF/README.txt there for provenance.")
  }
  if (!file.exists(paths$wsf_manifest)) {
    stop("WSF source manifest not found: ", paths$wsf_manifest,
         "\n  Run code/paurban.data.external.R first.")
  }
  wsf_manifest <- readRDS(paths$wsf_manifest)
  wsf_fingerprint <- validate_manifest_file(
    paths$wsf_source, wsf_manifest,
    fingerprint_field = "source_fingerprint",
    size_field = "source_size", md5_field = "source_md5",
    label = "WSF Evolution source"
  )
  if (!identical(as.integer(wsf_manifest$years), as.integer(WSF_YEARS))) {
    stop("WSF source manifest years disagree with WSF_YEARS.")
  }
  for (tool in c("gdalwarp", "gdal_translate", "gdalinfo")) {
    if (!nzchar(Sys.which(tool))) {
      stop(tool, " not found on PATH. This branch cannot warp without GDAL.")
    }
  }

  cat(sprintf("  Source: %s\n", paths$wsf_source))
  cat(sprintf("  Size:   %.2f GB\n", file.size(paths$wsf_source) / 1024^3))
  cat(sprintf("  Years:  %d (%d-%d), annual\n", length(WSF_YEARS),
              min(WSF_YEARS), max(WSF_YEARS)))
}

############################
### resolve onto grid ######
############################
{
  cat("\n=== Resolving WSF onto the project grid ===\n")

  band_paths <- setNames(vapply(WSF_YEARS, wsf_band, character(1)),
                         sprintf("settlement_%d", WSF_YEARS))

  # Tile size, needed by both the warp branch and the QC block below.
  TILE <- 100L
  tile_dir <- file.path(paths$tmp_dir, "settlement.tiles")
  warp_manifest <- file.path(tile_dir, "warp.manifest.txt")
  tile_path <- function(tr, tc) {
    file.path(tile_dir, sprintf("tile_%04d_%04d.tif", tr, tc))
  }
  # A tile file, as opposed to a half-written .part.tif from a killed worker.
  # "\\.tif$" matches both, and a partial tile that reaches gdalbuildvrt would
  # be mosaicked in silently -- and would break the QC column regex below into
  # as.integer(NA). The run is hours long, so the odds are not negligible.
  TILE_RE <- "^tile_[0-9]{4}_[0-9]{4}\\.tif$"

  # Which GHSL built epoch defines "land". Any epoch would do -- the NoData mask
  # is the product's land mask and does not move between epochs -- so this is
  # pinned rather than chosen, and 2000 is staged for certain.
  LAND_MASK_EPOCH <- 2000L
  land_src <- built_raster_path(LAND_MASK_EPOCH)
  if (!file.exists(land_src)) {
    stop(sprintf("Land mask source is missing: %s\n  Run paurban.data.external.R first.",
                 land_src))
  }
  assert_project_grid(rast(land_src), "settlement land mask")
  land_fingerprint <- file_fingerprint(land_src, "stat")
  n_tr <- ceiling(grid_nrows / TILE)
  n_tc <- ceiling(grid_ncols / TILE)
  DISK_HEADROOM_GB <- 15

  # WHAT THE CACHE COVERS, which warp.manifest.txt does not record.
  #
  # That manifest fingerprints the source, the tile geometry and every
  # reclassification VRT -- everything about HOW a tile was warped and nothing
  # about WHICH tiles were warped. It matters because of the shortcut
  # immediately below: if all 31 mosaics exist, the entire warp branch is
  # skipped, including the manifest check, so mosaics built for a narrower tile
  # set would be kept silently without this tag.
  coverage_path <- file.path(paths$tmp_dir, "settlement.coverage.txt")
  coverage_tag <- c(
    "contract\tpaurban_wsf_coverage_v1",
    "rule\tland",
    sprintf("land_mask\t%s", basename(land_src)),
    sprintf("land_fingerprint\t%s", land_fingerprint$value),
    sprintf("lattice\t%d x %d @ %d", n_tr, n_tc, TILE))
  coverage_ok <- file.exists(coverage_path) &&
    identical(readLines(coverage_path, warn = FALSE), coverage_tag)

  # Existence plus a coverage label is not provenance. Reuse the materialised
  # layers only if a collection manifest attests this source, land-mask contract
  # and every output's actual content and complete grid geometry.
  grid_cache_ok <- FALSE
  if (file.exists(paths$settlement_grids_manifest)) {
    grid_manifest <- readRDS(paths$settlement_grids_manifest)
    grid_cache_check <- tryCatch({
      if (!identical(grid_manifest$source$value, wsf_fingerprint$value) ||
          !identical(grid_manifest$land_mask$value, land_fingerprint$value) ||
          !identical(as.integer(grid_manifest$years), as.integer(WSF_YEARS)) ||
          !identical(names(grid_manifest$outputs), names(band_paths))) {
        stop("collection contract differs")
      }
      for (nm in names(band_paths)) {
        validate_file_fingerprint(band_paths[[nm]],
                                  grid_manifest$outputs[[nm]], nm)
        assert_project_grid(rast(band_paths[[nm]]), nm)
      }
      TRUE
    }, error = identity)
    if (inherits(grid_cache_check, "error")) {
      cat("  Settlement-grid cache is not reusable: ",
          conditionMessage(grid_cache_check), "\n", sep = "")
    } else {
      grid_cache_ok <- isTRUE(grid_cache_check)
    }
  }

  if (all(file.exists(band_paths)) && coverage_ok && grid_cache_ok) {
    cat(sprintf("  cached on-grid rasters found in %s -- skipping warp.\n",
                paths$store_dir))
    cat(sprintf("  Coverage: %s. Delete them to force a re-warp.\n",
                sub("^rule\t", "", coverage_tag[[2]])))
  } else {
    if (all(file.exists(band_paths)) && !coverage_ok) {
      cat("  On-grid rasters exist but were built under a different coverage rule.\n")
      cat("  Re-warping: cached tiles are reused, only the missing ones cost.\n")
      cat("  The mosaics below are rebuilt in place -- nothing is deleted.\n")
    }
    info <- read_gdal_info(paths$wsf_source)

    cat(sprintf("  source: %d x %d @ %g deg  ->  target: %d x %d @ %g m Mollweide\n",
                unlist(info$size)[[1]], unlist(info$size)[[2]],
                abs(unlist(info$geoTransform)[[2]]),
                grid_nrows, grid_ncols, grid_res))

    cat(sprintf("  [1/3] writing %d cumulative reclassification bands\n",
                length(WSF_YEARS)))
    for (y in WSF_YEARS) write_binary_vrt(y, info, paths$wsf_source, wsf_binary_vrt(y))
    write_stack_vrt(WSF_YEARS, info, wsf_stack_vrt)

    # WARP EVERY LAND TILE.
    #
    # The tile set is every tile holding at least one land cell, decided against
    # GHSL built-up: 18,470 of 64,980 tiles (28.4%). paurban.data.papanel.R needs
    # settlement at the PA-level DONOR surface and not only inside protected
    # areas, so if the set is ever narrowed that surface loses its outcome.
    #
    # Warping the FULL grid instead would cost roughly 3.5x this for ocean, so
    # the land mask is worth its one dependency. It is deliberately NOT clipped
    # to WSF's 78N/60S support: the tiles outside it come back all-NaN, an ~10%
    # overspend that buys one fewer bound to keep in sync.
    #
    # Tiles are warped several at a time: a single gdalwarp leaves most of a
    # multi-core machine idle.
    #
    # Correctness is unaffected. Each tile is an independent -ovr NONE warp on
    # the same stack VRT, and the warp QC block below re-checks the assembled
    # result.
    dir.create(tile_dir, recursive = TRUE, showWarnings = FALSE)

    # Refuse to reuse tiles that were not warped from the VRTs written above.
    # See warp_manifest_text() for why position alone is not a safe cache key.
    # This deliberately stops rather than deleting: a re-warp costs ~1.5 h, so
    # discarding 8,427 tiles is the caller's decision, not the script's.
    want_manifest <- warp_manifest_text(TILE)
    if (length(list.files(tile_dir, TILE_RE)) > 0L) {
      got_manifest <- if (file.exists(warp_manifest)) {
        readLines(warp_manifest, warn = FALSE)
      } else {
        character(0)
      }
      # The v1 manifest predates the explicit source_md5 line but already
      # fingerprints every VRT and the source size/path. Because the source MD5
      # was independently validated above, that exact legacy contract can be
      # upgraded in place without discarding a verified multi-hour tile cache.
      legacy_want <- want_manifest[!startsWith(want_manifest, "source_md5\t")]
      if (identical(got_manifest, legacy_want)) {
        atomic_write_lines(want_manifest, warp_manifest)
        got_manifest <- want_manifest
        cat("        upgraded the exact legacy tile manifest with source MD5.\n")
      }
      if (!identical(got_manifest, want_manifest)) {
        differs <- if (length(got_manifest) == 0L) {
          "the cache carries no manifest at all"
        } else {
          paste(setdiff(want_manifest, got_manifest), collapse = "\n    ")
        }
        stop(sprintf(
          "Cached tiles in %s were built from a DIFFERENT reclassification than
  the one this run just wrote, or from an unknown one. Reusing them would
  produce a settlement layer that passes every check below and is still wrong.

  What differs now:
    %s

  Delete the tile directory to force a clean re-warp (~1.5 h):
    rm -rf %s",
          tile_dir, differs, tile_dir))
      }
    }

    # WHICH TILES HOLD LAND. GHS_BUILT_S declares NoData 4294967295 over water
    # and carries a real 0 over unbuilt land, so its NoData mask IS a land mask,
    # already on the project grid and already staged. Coarsening it 100:1 with
    # -r average settles the question in one pass: average returns NoData only
    # where EVERY contributing cell is NoData, so a non-NaN output cell means
    # the tile holds at least one land cell.
    #
    # The -te width is n_tc * TILE = 36,100 columns, not grid_ncols = 36,082.
    # That is what aligns the coarse lattice to the tile origin; the 18-column
    # overhang falls outside the source and reads back as NoData, which matches
    # warp_tile()'s own min((tc + 1L) * TILE, grid_ncols) clamp.
    n_tr <- ceiling(grid_nrows / TILE)
    n_tc <- ceiling(grid_ncols / TILE)
    land_tiles_tif <- file.path(paths$tmp_dir, "settlement.landtiles.tif")
    if (!file.exists(land_tiles_tif) || !coverage_ok) {
      land_info <- read_gdal_info(land_src)
      land_nodata <- land_info$bands[[1]]$noDataValue
      if (is.null(land_nodata)) {
        stop(sprintf("%s declares no NoData value, so it cannot serve as a land mask.",
                     basename(land_src)))
      }
      run_cmd("gdalwarp", c(
        "--config", "GDAL_CACHEMAX", "512", "-overwrite", "-q",
        "-te", format(c(grid_xmin, grid_ymin,
                        grid_xmin + n_tc * TILE * grid_res, grid_ymax),
                      scientific = FALSE, trim = TRUE),
        "-ts", format(c(n_tc, n_tr), scientific = FALSE, trim = TRUE),
        "-r", "average",
        "-srcnodata", format(land_nodata, scientific = FALSE, trim = TRUE),
        "-dstnodata", "nan", "-ot", "Float32",
        shQuote(land_src), shQuote(land_tiles_tif)), basename(land_tiles_tif))
    }

    land_mat <- as.matrix(rast(land_tiles_tif), wide = TRUE)
    if (nrow(land_mat) != n_tr || ncol(land_mat) != n_tc) {
      stop(sprintf("Land-tile raster is %d x %d, expected %d x %d. Delete %s and re-run.",
                   nrow(land_mat), ncol(land_mat), n_tr, n_tc, land_tiles_tif))
    }
    occupied <- which(!is.na(land_mat), arr.ind = TRUE)
    tiles <- data.frame(tr = occupied[, 1] - 1L, tc = occupied[, 2] - 1L)
    tiles <- tiles[order(tiles$tr, tiles$tc), ]
    rm(land_mat, occupied); invisible(gc())

    n_cached <- sum(file.exists(tile_path(tiles$tr, tiles$tc)))

    cat(sprintf("  [2/3] warping %s land tiles of %s (%.1f%% of the grid)\n",
                fmt_n(nrow(tiles)),
                fmt_n(n_tr * n_tc),
                100 * nrow(tiles) * TILE^2 / (as.numeric(grid_ncols) * grid_nrows)))
    cat(sprintf("        %s already cached, %s to warp\n",
                fmt_n(n_cached), fmt_n(nrow(tiles) - n_cached)))

    warp_tile <- function(i) {
      tr <- tiles$tr[i]; tc <- tiles$tc[i]
      out <- tile_path(tr, tc)
      if (file.exists(out)) return(TRUE)          # resume a killed run
      c0 <- tc * TILE; c1 <- min((tc + 1L) * TILE, grid_ncols)
      r0 <- tr * TILE; r1 <- min((tr + 1L) * TILE, grid_nrows)
      te <- c(grid_xmin + c0 * grid_res, grid_ymax - r1 * grid_res,
              grid_xmin + c1 * grid_res, grid_ymax - r0 * grid_res)
      # The temp name ends .part.tif, not .tif.part, and -of GTiff is explicit.
      # gdalwarp picks its output driver from the FILE EXTENSION: a ".part"
      # suffix is not a format GDAL knows, so it exits 1 before doing any work.
      # That is how the first tiled run failed all 8,427 tiles in seconds.
      tmp <- sub("\\.tif$", ".part.tif", out)
      out_txt <- system2("gdalwarp", c(
        "--config", "GDAL_CACHEMAX", "512", "-overwrite", "-q",
        "-of", "GTiff",
        "-t_srs", shQuote("+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"),
        "-te", format(te, scientific = FALSE, trim = TRUE),
        "-ts", format(c(c1 - c0, r1 - r0), scientific = FALSE, trim = TRUE),
        "-r", "average", "-ovr", "NONE",
        "-srcnodata", "None", "-dstnodata", "nan", "-ot", "Float32",
        "-co", "INTERLEAVE=BAND", "-co", "COMPRESS=DEFLATE",
        shQuote(wsf_stack_vrt), shQuote(tmp)
      ), stdout = TRUE, stderr = TRUE)
      code <- attr(out_txt, "status")
      if (!is.null(code) && code != 0L) {
        unlink(tmp)
        # Return the message, not just FALSE. Discarding it is what made the
        # first failure undiagnosable from the log.
        return(paste0("tile ", tr, "_", tc, ": exit ", code, " ",
                      paste(utils::tail(out_txt, 3), collapse = " ")))
      }
      file.rename(tmp, out)                        # never leave a partial tile
    }

    # REFUSE TO START IF IT WILL NOT FIT. Project the disk need from the tiles
    # already on disk rather than from a constant: mean cached tile size is the
    # only honest per-tile estimate, and the mosaics cost about as much again.
    cached_tif <- list.files(tile_dir, TILE_RE, full.names = TRUE)
    if (length(cached_tif) > 0L) {
      per_tile_gb <- mean(file.size(cached_tif)) / 1024^3
      proj_gb <- per_tile_gb * (nrow(tiles) - n_cached) +   # tiles still to warp
                 per_tile_gb * nrow(tiles)                   # the 31 mosaics
      free_gb <- tryCatch({
        av <- system2("df", c("-k", shQuote(paths$store_dir)), stdout = TRUE)
        as.numeric(strsplit(trimws(av[length(av)]), "\\s+")[[1]][4]) / 1024^2
      }, error = function(e) NA_real_)
      cat(sprintf("        disk: %.1f GB projected, %.1f GB free\n",
                  proj_gb, free_gb))
      if (!is.na(free_gb) && proj_gb + DISK_HEADROOM_GB > free_gb) {
        stop(sprintf(
          "Projected %.1f GB of tiles and mosaics against %.1f GB free, with a
  %.0f GB headroom floor. Free space or lower the tile set before re-running --
  a warp that dies on ENOSPC leaves a partial cache the manifest will not stamp.",
          proj_gb, free_gb, DISK_HEADROOM_GB))
      }
    }

    # Workers. The default matches the two sibling WSF scripts, and the override
    # exists for the same reason theirs do -- but here it buys throughput rather
    # than politeness: a tile warp alternates between decompressing source
    # blocks (CPU) and waiting on them (idle), so measured utilisation on 10
    # workers swings between 74% idle and saturated. Oversubscribing fills the
    # gaps. Restarting to change it is free: warp_tile() skips any tile already
    # on disk, so only the in-flight ones are redone.
    n_detected <- suppressWarnings(parallel::detectCores())
    if (!is.finite(n_detected) || n_detected < 1L) n_detected <- 1L
    default_par <- max(1L, min(10L, n_detected - 2L))
    n_par <- strict_env_int("SETTLEMENT_CORES", default = default_par,
                            min = 1L, max = n_detected)
    cat(sprintf("        %d tiles at a time, -ovr NONE on every one\n", n_par))
    t0 <- proc.time()
    res <- parallel::mclapply(seq_len(nrow(tiles)), warp_tile, mc.cores = n_par)
    bad <- which(!vapply(res, isTRUE, logical(1)))
    if (length(bad) > 0L) {
      stop(sprintf("%d of %s tile warps failed. First three:\n  %s",
                   length(bad), fmt_n(nrow(tiles)),
                   paste(utils::head(unlist(res[bad]), 3), collapse = "\n  ")))
    }
    cat(sprintf("        %s tiles warped in %s (%.2f GB)\n", fmt_n(nrow(tiles)),
                elapsed_min(t0),
                sum(file.size(list.files(tile_dir, TILE_RE, full.names = TRUE))) / 1024^3))

    # Stamp the cache only once every tile is on disk, so an interrupted run
    # leaves no manifest and the next run re-checks from scratch rather than
    # trusting a partial set.
    atomic_write_lines(want_manifest, warp_manifest)
    cat(sprintf("        cache stamped: %s\n", basename(warp_manifest)))

    # [3/3] Assemble the tiles into one virtual raster per year.
    #
    # gdalbuildvrt -b i selects band i from every tile and mosaics them into a
    # single on-grid VRT covering the full 36082 x 18000 extent. The VRT is a
    # few hundred KB of XML -- no pixels are copied, so this is seconds rather
    # than the 707 MB and 12 h of materialising 31 global GeoTIFFs. Cells
    # outside the occupied tiles are nodata, which is correct: they hold no
    # land cell.
    cat("  [3/3] mosaicking tiles, then materialising one GeoTIFF per year\n")
    tif <- list.files(tile_dir, TILE_RE, full.names = TRUE)
    if (length(tif) == 0L) stop("No tiles were produced in ", tile_dir)
    lst <- file.path(paths$tmp_dir, "settlement.tiles.txt")
    writeLines(tif, lst)

    # THE MATERIALISATION IS NOT OPTIONAL. gdalbuildvrt mosaics the tiles into
    # one on-grid raster per year for a few hundred KB of XML, which is perfect
    # for a sequential read -- but extract_at_cells() does RANDOM cell access,
    # and every read from the VRT has to work out which source tile covers the
    # cell, which is orders of magnitude slower than from a plain GeoTIFF.
    # gdal_translate reads the VRT sequentially, so paying it once here is what
    # makes later extraction cheap.
    # Both guards below require the complete cache contract, not bare existence:
    # a mosaic left over from a narrower tile set is a VALID file covering the
    # wrong footprint. gdalbuildvrt and gdal_translate both overwrite, so the
    # rebuild needs no deletion.
    for (i in seq_along(WSF_YEARS)) {
      out <- band_paths[[i]]
      if (file.exists(out) && coverage_ok && grid_cache_ok) next
      vrt <- wsf_mosaic_vrt(WSF_YEARS[i])
      if (!file.exists(vrt) || !coverage_ok) {
        run_cmd("gdalbuildvrt", c(
          "-q", "-b", i, "-input_file_list", shQuote(lst),
          "-te", format(c(grid_xmin, grid_ymin, grid_xmax, grid_ymax),
                        scientific = FALSE, trim = TRUE),
          "-tr", format(c(grid_res, grid_res), scientific = FALSE, trim = TRUE),
          "-vrtnodata", "nan", shQuote(vrt)), basename(vrt))
      }
      tmp_out <- tempfile(pattern = paste0(".", basename(out), "."),
                          tmpdir = dirname(out), fileext = ".tif")
      run_cmd("gdal_translate", c(
        "-q", "-co", "COMPRESS=DEFLATE", "-co", "BIGTIFF=YES", "-co", "TILED=YES",
        shQuote(vrt), shQuote(tmp_out)), basename(out))
      assert_project_grid(rast(tmp_out), paste0(basename(out), " candidate"))
      atomic_rename(tmp_out, out)
    }

    missing_band <- band_paths[!file.exists(band_paths)]
    if (length(missing_band) > 0L) {
      stop("Mosaic produced no raster for: ",
           paste(names(missing_band), collapse = ", "))
    }

    # Record the coverage only now, for the same reason the tile manifest is
    # stamped only after every tile lands: a half-materialised set must not
    # claim to be complete on the next run.
    atomic_write_lines(coverage_tag, coverage_path)
    cat(sprintf("        %d VRTs built from %s tiles\n",
                length(band_paths), fmt_n(length(tif))))
  }

  g <- rast(band_paths[[1]])
  assert_project_grid(g, "settlement grid raster")
  cat(sprintf("  PASS: %d on-grid rasters, %d x %d\n",
              length(band_paths), nrow(g), ncol(g)))
  rm(g)
}

############################
### warp QC ################
############################
{
  cat("\n=== Warp QC against a materialised native-resolution mask ===\n")

  # WHY THIS EXISTS. gdalwarp can serve a strong downsample from the COG's
  # year-value overviews, which biases the settled share upward. Every other
  # check passes on such output: the shares are still on [0, 1] and still
  # monotone across years. Range and monotonicity cannot see this failure, so
  # it needs its own test.
  #
  # The test: rebuild one year's mask as a MATERIALISED 30 m GeoTIFF over a
  # small window. A materialised file has no overviews, so its warp cannot be
  # contaminated, which makes it a trustworthy reference. Warp it onto the
  # project grid and compare cell-for-cell with what the pipeline produced for
  # the same cells.
  qc_year <- 2015L
  qc_col  <- sprintf("settlement_%d", qc_year)

  # The QC window MUST be a tile the pipeline actually warped: a fixed
  # geographic box could fall outside the warped tiles, compare NaN against NaN
  # and silently test nothing. Pick the tile by FILE SIZE. It is a free proxy
  # for how much settlement a tile contains (an empty tile deflates to a few
  # KB, a dense one to hundreds of KB), and it guarantees the tile exists.
  qc_files <- list.files(tile_dir, TILE_RE, full.names = TRUE)
  if (length(qc_files) == 0L) stop("No warped tiles found in ", tile_dir)
  qc_pick <- qc_files[which.max(file.size(qc_files))]
  qc_tr   <- as.integer(sub("^tile_0*([0-9]+)_.*$", "\\1", basename(qc_pick)))
  qc_tc   <- as.integer(sub("^.*_0*([0-9]+)\\.tif$", "\\1", basename(qc_pick)))

  cat(sprintf("  QC tile %d_%d (%.0f KB, the most settled occupied tile)\n",
              qc_tr, qc_tc, file.size(qc_pick) / 1024))

  qc_c0 <- qc_tc * TILE; qc_c1 <- min((qc_tc + 1L) * TILE, grid_ncols)
  qc_r0 <- qc_tr * TILE; qc_r1 <- min((qc_tr + 1L) * TILE, grid_nrows)
  qc_te <- c(grid_xmin + qc_c0 * grid_res, grid_ymax - qc_r1 * grid_res,
             grid_xmin + qc_c1 * grid_res, grid_ymax - qc_r0 * grid_res)

  # The native-resolution cut has to be expressed in the SOURCE's lon/lat, so
  # transform the tile's corners and pad. gdaltransform rather than terra,
  # because CRS lookup by authority code is broken on this machine.
  qc_pts <- sprintf("%f %f", rep(qc_te[c(1, 3)], 2), rep(qc_te[c(2, 4)], each = 2))
  qc_ll  <- read.table(text = system2("gdaltransform", c(
    "-s_srs", shQuote("+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"),
    "-t_srs", "EPSG:4326"), input = qc_pts, stdout = TRUE))[, 1:2]
  qc_pad <- 0.05
  qc_win <- c(min(qc_ll[, 1]) - qc_pad, max(qc_ll[, 2]) + qc_pad,
              max(qc_ll[, 1]) + qc_pad, min(qc_ll[, 2]) - qc_pad)
  qc_native <- file.path(paths$tmp_dir,
                         sprintf("settlement.qc.native.%d_%d.tif", qc_tr, qc_tc))
  qc_ref    <- file.path(paths$tmp_dir,
                         sprintf("settlement.qc.reference.%d_%d.tif", qc_tr, qc_tc))

  if (!file.exists(wsf_binary_vrt(qc_year))) {
    write_binary_vrt(qc_year, read_gdal_info(paths$wsf_source),
                     paths$wsf_source, wsf_binary_vrt(qc_year))
  }
  if (!file.exists(qc_native)) {
    run_cmd("gdal_translate", c(
      "-projwin", format(qc_win, scientific = FALSE, trim = TRUE),
      "-co", "COMPRESS=DEFLATE",
      shQuote(wsf_binary_vrt(qc_year)), shQuote(qc_native)), "QC native mask")
  }
  if (!file.exists(qc_ref)) {
    run_cmd("gdalwarp", c(
      "--config", "GDAL_CACHEMAX", "4096", "-overwrite", "-q",
      "-t_srs", shQuote("+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"),
      "-te", format(qc_te, scientific = FALSE, trim = TRUE),
      "-ts", format(c((qc_te[3] - qc_te[1]) / grid_res,
                      (qc_te[4] - qc_te[2]) / grid_res),
                    scientific = FALSE, trim = TRUE),
      "-r", "average", "-ovr", "NONE",
      "-srcnodata", "None", "-dstnodata", "nan", "-ot", "Float32",
      shQuote(qc_native), shQuote(qc_ref)), "QC reference warp")
  }

  qc_a <- crop(rast(band_paths[[qc_col]]),
               ext(qc_te[1], qc_te[3], qc_te[2], qc_te[4]))
  qc_b <- rast(qc_ref)
  va <- as.numeric(values(qc_a))
  vb <- as.numeric(values(qc_b))
  ok <- !is.na(va) & !is.na(vb)

  # Never let an empty overlap read as a pass. NaN vs NaN is not agreement.
  if (sum(ok) < 100L) {
    stop(sprintf(
      "Warp QC has only %d comparable cells. The QC window does not overlap
  warped output, so this check tested nothing. Fix the window before trusting
  anything below it.", sum(ok)))
  }
  qc_cor  <- cor(va[ok], vb[ok])
  qc_bias <- (mean(va[ok]) - mean(vb[ok])) / mean(vb[ok])
  cat(sprintf("  %s over %s cells:  pipeline %.6f   reference %.6f\n",
              qc_col, fmt_n(sum(ok)), mean(va[ok]), mean(vb[ok])))
  cat(sprintf("  correlation %.4f, relative bias %+.2f%%\n", qc_cor, 100 * qc_bias))

  if (qc_cor < 0.99 || abs(qc_bias) > 0.02) {
    stop(sprintf(
      "Warped settlement disagrees with a materialised native-resolution
  reference (cor %.4f, bias %+.1f%%). The warp is reading decimated data
  somewhere -- check that -ovr NONE survived on the gdalwarp call. Do NOT
  trust the range or monotonicity PASSes above; they cannot see this.",
      qc_cor, 100 * qc_bias))
  }
  cat("  PASS: the warp reproduces a contamination-proof reference.\n")
  rm(qc_a, qc_b, va, vb, ok); invisible(gc())

  # Stamp the collection only after full geometry checks and the independent
  # warp QC pass. MD5 fingerprints permit a later mtime change to be resolved
  # by content rather than silently accepted or rejected on metadata alone.
  grid_manifest <- list(
    contract_version = "paurban_settlement_grids_v1",
    created = Sys.time(),
    producer = "code/paurban.data.settlement.R",
    source = wsf_fingerprint,
    land_mask = land_fingerprint,
    years = as.integer(WSF_YEARS),
    outputs = lapply(band_paths, file_fingerprint, algorithm = "md5"),
    coverage = coverage_tag,
    warp_qc = list(year = qc_year, correlation = qc_cor,
                   relative_bias = qc_bias)
  )
  atomic_save_rds(grid_manifest, paths$settlement_grids_manifest)
}

############################
### summary ################
############################
{
  cat("\n=== SETTLEMENT GRIDS SUMMARY ===\n")
  cat(sprintf("  Years:   %d (%d-%d), annual\n", length(WSF_YEARS),
              min(WSF_YEARS), max(WSF_YEARS)))
  cat(sprintf("  Grids:   %d on-grid rasters in %s\n", length(band_paths),
              paths$store_dir))
  cat("  Units:   settled share of each 1-km cell, on [0, 1] -- a STOCK, and\n")
  cat("           monotone non-decreasing by construction.\n")
  cat(sprintf("  Total:   %s\n", elapsed_min(t_start)))
  cat("\nDone.\n")
}
