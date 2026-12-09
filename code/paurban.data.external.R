##############################################################
### paurban.data.external.R ##################################
### Stage out-of-project inputs under an MD5 manifest #######
##############################################################
#
# Purpose: Bring paurban's out-of-project inputs into data/external/ as
#          frozen, fingerprinted copies:
#
#            1. the sister project's UNMATCHED sample -- the pixel universe of
#               protected and eligible unprotected land, and the
#               geometry/covariate input to padonors.R and papanel.R.
#            2. the Li et al. (2020) harmonized annual nightlight rasters,
#               1992-2018, from the shared research database.
#
#          Both are copied and their MD5, size, mtime and dimensions recorded,
#          so later drift in an upstream source is detected loudly rather than
#          silently changing paurban's inputs. The WSF Evolution raster is
#          fingerprinted in place.
#
# Input:   ../pathreat/data/store/pathreat.data.merge.unmatched.fst
#          ../pathreat/data/store/pathreat.data.matching.manifest.Rds  (read-only)
#          <database>/nightlight/Xuecao-Li/9828827/Harmonized_DN_NTL_*.tif
#          <database>/built-up/DLR-WSF/WSFevolution_cog.tif  (read in place)
#
# Output:  data/external/pathreat.data.merge.unmatched.fst   (physical copy)
#          data/store/paurban.data.unmatched.manifest.Rds
#          data/external/light/Harmonized_DN_NTL_{1992..2018}_*.tif
#          data/external/light/DN_NTL_2013_simVIIRS.tif    (seam diagnostic)
#          data/store/paurban.data.light.manifest.Rds
#


source("code/paurban.config.R")

t_start <- proc.time()

############################
### stage unmatched ########
############################
{
  cat("\n=== Staging pathreat unmatched sample (the matching universe) ===\n")

  un_src <- paths$pathreat_unmatched
  if (!file.exists(un_src)) {
    stop("pathreat unmatched file not found:\n  ", un_src,
         "\n  paurban depends on the sister project being present.")
  }

  un_src_info <- file.info(un_src)
  un_src_meta <- fst::metadata_fst(un_src)
  cat(sprintf("  Source: %s\n", un_src))
  cat(sprintf("  Size:   %.2f GB\n", un_src_info$size / 1024^3))
  cat(sprintf("  Mtime:  %s\n", format(un_src_info$mtime)))
  cat(sprintf("  Rows:   %s\n", fmt_n(un_src_meta$nrOfRows)))
  cat(sprintf("  Cols:   %d\n", length(un_src_meta$columnNames)))

  ## --- schema ---
  # See unmatched_required_cols in config.R.
  un_missing <- setdiff(unmatched_required_cols, un_src_meta$columnNames)
  if (length(un_missing) > 0L) {
    stop("Unmatched sample is missing expected columns:\n  ",
         paste(un_missing, collapse = ", "),
         "\n  Update unmatched_required_cols in paurban.config.R, or check ",
         "that pathreat has not changed its unmatched output.")
  }
  cat(sprintf("  All %d required columns present.\n",
              length(unmatched_required_cols)))

  ## --- fingerprint the source ---
  # Always computed: it is both the provenance anchor and the input to the
  # skip decision below. No free-space pre-flight -- truncation is caught
  # exactly by the source/copy MD5 comparison further down, which is a
  # measurement rather than a prediction.
  cat("\n  --- Fingerprinting source (MD5 over 20 GB, ~2-6 min) ---\n")
  t0 <- proc.time()
  un_src_md5 <- unname(tools::md5sum(un_src))
  cat(sprintf("  Source MD5: %s  (%s)\n", un_src_md5, elapsed_min(t0)))

  ## --- provenance cross-check ---
  # pathreat fingerprints its own matching input. If that fingerprint matches
  # what we just computed, pathreat's matching manifest, whose strata
  # padonors.R validates against, demonstrably describes THIS file.
  # A mismatch means it does not, which is a structural failure: stop().
  un_match_md5 <- NA_character_
  if (file.exists(paths$pathreat_matching_manifest)) {
    pm <- readRDS(paths$pathreat_matching_manifest)
    fp <- pm$input$fingerprint
    if (!identical(fp$algorithm, "md5") || !is.character(fp$value)) {
      cat("  NOTE: pathreat matching manifest carries no usable MD5;",
          "cross-check skipped.\n")
    } else if (!identical(fp$value, un_src_md5)) {
      stop("The unmatched file has changed since pathreat ran matching.\n",
           "  pathreat matching-input MD5: ", fp$value, "\n",
           "  unmatched source MD5:        ", un_src_md5, "\n",
           "  pathreat's matching manifest does NOT describe this file.\n",
           "  Re-run pathreat matching before staging this file.")
    } else {
      un_match_md5 <- fp$value
      cat("  PASS: MD5 matches pathreat's recorded matching-input fingerprint.\n")
    }
  } else {
    cat("  NOTE: pathreat matching manifest absent; provenance cross-check\n")
    cat("        skipped. The staged copy is still verified against its source.\n")
  }

  ## --- copy, skip if already current ---
  # The copy is skipped when current: re-pushing 20.3 GB through Box on every
  # re-run is not acceptable. Two tiers, cheapest first.
  #
  #   fast path  a prior manifest records this same source MD5 AND the staged
  #              file's size and mtime are unchanged since that manifest was
  #              written -> nothing has touched either side, skip the copy and
  #              the 20 GB destination hash too.
  #   slow path  hash the destination and skip only if it is byte-identical.
  #              Skip-if-identical, not skip-if-exists: a truncated or
  #              half-synced copy from an interrupted run must be replaced.
  un_dst_info <- if (file.exists(paths$unmatched)) {
    file.info(paths$unmatched)
  } else {
    NULL
  }

  un_current <- FALSE
  if (!is.null(un_dst_info) && file.exists(paths$unmatched_manifest)) {
    prior <- readRDS(paths$unmatched_manifest)
    un_current <- identical(prior$contract_version, "paurban_unmatched_v2") &&
      identical(prior$source_md5, un_src_md5) &&
      identical(prior$staged_fingerprint$value, un_src_md5) &&
      identical(prior$staged_size, un_dst_info$size) &&
      identical(format(prior$staged_mtime), format(un_dst_info$mtime))
  }

  if (un_current) {
    cat("  Staged copy is current (manifest, size and mtime all agree)",
        "— skipping copy and re-hash.\n")
    un_dst_md5 <- un_src_md5
  } else {
    if (!is.null(un_dst_info)) {
      cat("  --- Existing copy found; hashing to decide whether to replace ---\n")
      un_dst_md5 <- unname(tools::md5sum(paths$unmatched))
      cat(sprintf("  Copy MD5:   %s  (verified before atomic publish)\n",
                  un_dst_md5))
    } else {
      un_dst_md5 <- NA_character_
    }

    if (!identical(un_dst_md5, un_src_md5)) {
      cat("  --- Copying 20.3 GB into data/external/ (Box will sync it) ---\n")
      t0 <- proc.time()
      atomic_copy_file(un_src, paths$unmatched, expected_md5 = un_src_md5)
      cat(sprintf("  Copied to %s  (%s)\n", paths$unmatched, elapsed_min(t0)))

      t0 <- proc.time()
      un_dst_md5 <- unname(tools::md5sum(paths$unmatched))
      cat(sprintf("  Copy MD5:   %s  (%s)\n", un_dst_md5, elapsed_min(t0)))
    } else {
      cat("  Existing copy is byte-identical — skipping copy.\n")
    }

    ## --- verify the copy ---
    # This is the truncation guard. An out-of-space or interrupted copy fails
    # here, not three scripts later.
    if (is.na(un_dst_md5) || !identical(un_dst_md5, un_src_md5)) {
      stop("Copied file MD5 does not match the source. The copy is corrupt:\n  ",
           paths$unmatched)
    }
    un_dst_info <- file.info(paths$unmatched)
  }

  # Read-back through the published path, so an unreadable copy fails here too.
  un_dst_meta <- tryCatch(fst::metadata_fst(paths$unmatched), error = identity)
  if (inherits(un_dst_meta, "error")) {
    stop("Published unmatched copy is not readable: ",
         conditionMessage(un_dst_meta))
  }
  if (un_dst_meta$nrOfRows != un_src_meta$nrOfRows) {
    stop(sprintf("Copy row count %s does not match source %s.",
                 fmt_n(un_dst_meta$nrOfRows), fmt_n(un_src_meta$nrOfRows)))
  }
  cat("  PASS: copy is byte-identical, readable, and row counts agree.\n")

  ## --- manifest ---
  unmatched_manifest <- list(
    contract_version = "paurban_unmatched_v2",
    created          = Sys.time(),
    source_path      = un_src,
    source_md5       = un_src_md5,
    source_size      = un_src_info$size,
    source_mtime     = un_src_info$mtime,
    staged_path      = paths$unmatched,
    staged_mode      = "copy",
    staged_size      = un_dst_info$size,
    staged_mtime     = un_dst_info$mtime,
    source_fingerprint = fingerprint_from_digest(un_src, un_src_md5),
    staged_fingerprint = fingerprint_from_digest(paths$unmatched, un_dst_md5),
    n_rows           = un_src_meta$nrOfRows,
    n_cols           = length(un_src_meta$columnNames),
    column_names     = un_src_meta$columnNames,
    required_cols    = unmatched_required_cols,
    # NA when pathreat's manifest was absent or carried no usable MD5.
    matching_manifest_md5 = un_match_md5,
    role = paste(
      "The pixel universe pathreat matching drew from. Staged for diagnostics",
      "and the direct input to padonors.R and papanel.R. Pre-filter: see",
      "pathreat.data.matching.R load_matching_input() for the four further",
      "filters applied before matching."
    )
  )

  atomic_save_rds(unmatched_manifest, paths$unmatched_manifest)
  cat(sprintf("  Manifest: %s\n", paths$unmatched_manifest))
}

############################
### stage nightlights ######
############################
{
  cat("\n=== Staging harmonized nightlight rasters ===\n")

  src_dir <- paths$light_source_dir
  if (!dir.exists(src_dir)) {
    stop("Nightlight source directory not found:\n  ", src_dir,
         "\n  This is the shared research database, not part of either repo.")
  }

  # One raster per year, plus the 2013 overlap file the product ships so the
  # calDMSP/simVIIRS splice can be measured. Resolved through the same helper
  # light.R uses, so a naming change breaks here rather than three steps later.
  light_src <- vapply(LIGHT_YEARS, light_raster_path, character(1),
                      dir = src_dir)
  names(light_src) <- sprintf("light_%d", LIGHT_YEARS)

  seam_src <- light_seam_path(src_dir)
  if (file.exists(seam_src)) {
    light_src <- c(light_src, seam = seam_src)
  } else {
    cat("  NOTE: 2013 seam-overlap file absent at source; the calDMSP/simVIIRS\n")
    cat("        splice diagnostic in light.R will be skipped.\n")
  }

  missing_src <- light_src[is.na(light_src) | !file.exists(light_src)]
  if (length(missing_src) > 0L) {
    stop("Missing nightlight rasters at the source:\n  ",
         paste(names(missing_src), collapse = ", "),
         "\n  Looked in: ", src_dir)
  }
  cat(sprintf("  Source: %s\n", src_dir))
  cat(sprintf("  Found:  %d rasters (%.0f MB)\n", length(light_src),
              sum(file.size(light_src)) / 1024^2))

  dir.create(paths$light_dir, recursive = TRUE, showWarnings = FALSE)

  # Copy under the ORIGINAL filenames. The calDMSP / simVIIRS suffix is the
  # sensor-era provenance and marks the 2013/2014 seam -- renaming these to a
  # uniform Lights_<year>.tif would discard exactly the information needed to
  # interpret a break in the series.
  light_dst <- file.path(paths$light_dir, basename(light_src))
  names(light_dst) <- names(light_src)

  t0 <- proc.time()
  n_copied <- 0L
  n_skipped <- 0L
  src_md5 <- character(length(light_src))
  names(src_md5) <- names(light_src)

  for (nm in names(light_src)) {
    s <- light_src[[nm]]
    d <- light_dst[[nm]]
    src_md5[[nm]] <- unname(tools::md5sum(s))

    # Skip-if-identical, not skip-if-exists: a truncated or half-synced copy
    # from an interrupted run must be replaced, not trusted.
    if (file.exists(d) && unname(tools::md5sum(d)) == src_md5[[nm]]) {
      n_skipped <- n_skipped + 1L
      next
    }

    atomic_copy_file(s, d, expected_md5 = src_md5[[nm]])
    # The candidate was MD5-checked by atomic_copy_file() before publication.
    n_copied <- n_copied + 1L
  }

  cat(sprintf("  %d copied, %d already identical  (%s)\n",
              n_copied, n_skipped, elapsed_min(t0)))
  cat(sprintf("  PASS: all %d staged rasters are byte-identical to source.\n",
              length(light_dst)))

  # Geometry, recorded once here so light.R's warp step is not the first place
  # anyone learns what grid these arrived on.
  g <- rast(light_dst[[1]])
  cat(sprintf("  Geometry: %d x %d @ %g deg  (off the project grid; light.R warps)\n",
              nrow(g), ncol(g), res(g)[1]))
  light_geometry <- c(nrow = nrow(g), ncol = ncol(g), res = res(g)[1])
  rm(g)

  light_manifest <- list(
    contract_version = "paurban_light_v1",
    created          = Sys.time(),
    product          = paste("Li et al. (2020) harmonized global nighttime light",
                             "dataset 1992-2018, Sci Data 7:168"),
    doi              = "10.1038/s41597-020-0510-y",
    source_dir       = src_dir,
    years            = LIGHT_YEARS,
    files            = unname(basename(light_src)),
    source_md5       = src_md5,
    source_fingerprints = Map(fingerprint_from_digest,
                              as.list(light_src), as.list(src_md5)),
    staged_fingerprints = Map(fingerprint_from_digest,
                              as.list(light_dst), as.list(src_md5)),
    staged_dir       = paths$light_dir,
    source_geometry  = light_geometry,
    on_project_grid  = FALSE,
    note             = paste("Geographic (WGS84, 30 arc-sec). Support ends at",
                             "75N / 65S. Warped to the project grid by",
                             "the consuming data stages via ensure_on_grid().")
  )
  atomic_save_rds(light_manifest, paths$light_manifest)
  cat(sprintf("  Manifest: %s\n", paths$light_manifest))
}

############################
### fingerprint WSF ########
############################
{
  cat("\n=== Fingerprinting WSF Evolution (in place, not staged) ===\n")

  # DELIBERATELY NOT COPIED. Every other external input is staged into
  # data/external/ so the pipeline owns a frozen copy. This one is a single
  # 5.7 GB raster that is kept in one place rather than copied into project
  # trees.
  # settlement.R reads the database path directly and warps to data/tmp/, so
  # the source is never modified; this block records the fingerprint that makes
  # upstream drift fail loudly instead of silently changing the outcome.
  src <- paths$wsf_source
  if (!file.exists(src)) {
    stop("WSF Evolution raster not found:\n  ", src,
         "\n  This is the shared research database, not part of either repo.",
         "\n  See built-up/DLR-WSF/README.txt there for provenance.")
  }

  cat(sprintf("  Source: %s\n", src))
  cat(sprintf("  Size:   %.2f GB\n", file.size(src) / 1024^3))

  # The value recorded in the database's own ledger,
  # built-up/DLR-WSF/wsf_manifest.csv, which was itself verified against
  # agora/data/external/MANIFEST.yml at staging time. Checking against it here
  # proves the file has not drifted since, and that we are reading the artifact
  # that README.txt documents rather than something that replaced it.
  wsf_sha256_expected <-
    "ef15cf21bfc744d5acb8740d7eaf2a68ce49edc6006585ee269c2d0081854a3c"

  t0 <- proc.time()
  wsf_sha256 <- NA_character_
  if (nzchar(Sys.which("shasum"))) {
    out <- system2("shasum", c("-a", "256", shQuote(src)), stdout = TRUE)
    wsf_sha256 <- sub("\\s.*$", "", out[[1]])
    if (!identical(wsf_sha256, wsf_sha256_expected)) {
      stop("WSF Evolution raster does not match its recorded SHA256.\n",
           "  expected: ", wsf_sha256_expected, "\n",
           "  got:      ", wsf_sha256, "\n",
           "  The source has changed since it was staged into the database.",
           " Reconcile\n  built-up/DLR-WSF/wsf_manifest.csv before extracting",
           " anything from it.")
    }
    cat(sprintf("  SHA256: %s\n", wsf_sha256))
    cat(sprintf("  PASS: matches the database ledger  (%s)\n", elapsed_min(t0)))
  } else {
    cat("  NOTE: shasum not found; SHA256 cross-check against the database\n")
    cat("        ledger was SKIPPED. Recording MD5 only.\n")
  }
  wsf_md5 <- unname(tools::md5sum(src))

  # Geometry, recorded here so settlement.R's warp is not the first place anyone
  # learns what this arrived on. 30 m geographic, and 0 is a REAL value meaning
  # "never settled" despite being the file's declared NoData -- see the WSF block
  # in paurban.config.R.
  g <- rast(src)
  cat(sprintf("  Geometry: %d x %d @ %g deg  (off the project grid; settlement.R warps)\n",
              nrow(g), ncol(g), res(g)[1]))
  wsf_geometry <- c(nrow = nrow(g), ncol = ncol(g), res = res(g)[1])
  rm(g)

  wsf_manifest <- list(
    contract_version = "paurban_wsf_v1",
    created          = Sys.time(),
    product          = paste("World Settlement Footprint (WSF) Evolution,",
                             "DLR/EOC, released 2021-11-01. Annual global",
                             "settlement extent 1985-2015 at 30 m."),
    doi              = "10.1553/giscience2021_01_s33",
    licence          = "CC BY 4.0 (c) DLR",
    source_path      = src,
    source_md5       = wsf_md5,
    source_sha256    = wsf_sha256,
    source_size      = file.size(src),
    source_mtime     = file.info(src)$mtime,
    source_fingerprint = fingerprint_from_digest(src, wsf_md5),
    years            = WSF_YEARS,
    staged           = FALSE,
    source_geometry  = wsf_geometry,
    on_project_grid  = FALSE,
    note             = paste("Read in place from the shared research database;",
                             "NOT copied into data/external/. Pixel value is the",
                             "YEAR of first settlement detection, 0 = never",
                             "settled despite being the declared NoData.",
                             "Reclassified to a cumulative binary mask and warped",
                             "to the project grid by paurban.data.settlement.R.",
                             "Support 78N/60S. Value 1985 is the LEFT-CENSORED",
                             "baseline -- there was no Landsat coverage that",
                             "year, so it means 'already settled when the record",
                             "opens' and absorbs the whole pre-1985 stock. It is",
                             "NOT a copy of 1986: DLR's published '1985 set",
                             "equal to 1986' note describes their ADM0",
                             "country-statistics table, not this raster, where",
                             "the two years are measurably distinct.")
  )
  atomic_save_rds(wsf_manifest, paths$wsf_manifest)
  cat(sprintf("  Manifest: %s\n", paths$wsf_manifest))
}

############################
### summary ################
############################
{
  cat("\n=== EXTERNAL-INPUT SUMMARY ===\n")
  cat("  [1] pathreat unmatched sample (matching universe)\n")
  cat(sprintf("      Rows:    %s\n", fmt_n(unmatched_manifest$n_rows)))
  cat(sprintf("      Columns: %d (selected columns consumed by padonors and\n",
              unmatched_manifest$n_cols))
  cat("               papanel; the full copy also supports diagnostics)\n")
  cat(sprintf("      Size:    %.2f GB\n",
              unmatched_manifest$staged_size / 1024^3))
  cat(sprintf("      MD5:     %s\n", unmatched_manifest$source_md5))
  cat(sprintf("      Matching manifest describes this file: %s\n",
              if (is.na(unmatched_manifest$matching_manifest_md5)) {
                "UNVERIFIED (pathreat manifest absent)"
              } else {
                "verified against pathreat's matching manifest"
              }))
  cat("  [2] harmonized nightlights\n")
  cat(sprintf("      Rasters: %d (%d years %d-%d)\n", length(light_dst),
              length(LIGHT_YEARS), min(LIGHT_YEARS), max(LIGHT_YEARS)))
  cat(sprintf("      Size:    %.0f MB\n",
              sum(file.size(light_dst)) / 1024^2))
  cat(sprintf("      Grid:    %d x %d, NOT the project grid\n",
              light_geometry[["nrow"]], light_geometry[["ncol"]]))
  cat("  [3] WSF Evolution settlement extent\n")
  cat(sprintf("      Years:   %d (%d-%d), annual\n", length(WSF_YEARS),
              min(WSF_YEARS), max(WSF_YEARS)))
  cat(sprintf("      Size:    %.2f GB\n", wsf_manifest$source_size / 1024^3))
  cat(sprintf("      Grid:    %d x %d, NOT the project grid\n",
              wsf_geometry[["nrow"]], wsf_geometry[["ncol"]]))
  cat(sprintf("      Mode:    read in place from the database (not staged)\n"))
  cat(sprintf("      SHA256:  %s\n",
              if (is.na(wsf_manifest$source_sha256)) {
                "UNVERIFIED (shasum unavailable)"
              } else {
                "verified against the database ledger"
              }))
  cat(sprintf("  Total:       %s\n", elapsed_min(t_start)))
  cat("\nDone.\n")
}
