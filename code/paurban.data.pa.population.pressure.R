###############################################################
### paurban.data.pa.population.pressure.R #####################
### BASELINE POPULATION AROUND FOCAL PROTECTED AREAS ##########
###############################################################
#
# Purpose: Measure baseline human exposure immediately outside each focal PA.
#          The output is a PA-level, downstream covariate. It never enters the
#          donor pool, synthetic-control fit, or fitted-gap artifact.
#
#          Rings are defined on the 1-km equal-area project grid by cell-centre
#          distance from the exact eligible focal-PA cells. A ring includes
#          cells outside the focal PA whose centres are no more than 50 km from
#          a focal-PA cell. Land inside a neighbouring PA remains eligible:
#          this is surrounding population exposure, not an unprotected-land
#          counterfactual. GHS-POP 2000 supplies residential population and
#          its valid-data mask supplies population support. built_2000.tif is
#          read only as the authoritative project-grid geometry template. Its
#          support is not interchangeable with the GHS-POP coastal mask.
#
# Input:   data/store/paurban.data.padonors.rds + .manifest.Rds
#          data/external/GHS_POP/.../GHS_POP_E2000_...tif
#          data/external/built/built_2000.tif
#
# Output:  data/store/paurban.data.pa.population.pressure.fst
#          data/store/paurban.data.pa.population.pressure.fst.manifest.Rds

source("code/paurban.config.R")

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  RING_KM <- 50L
  POP_YEAR <- 2000L
  BATCH_SIZE <- strict_env_int(
    "PAURBAN_POP_PRESSURE_BATCH", default = 500L, min = 1L, max = 2000L)
  RING_DEFINITION <- paste0(
    "project-grid cells outside the focal PA with centre-to-centre distance ",
    "at most the stated radius from any eligible focal-PA cell; neighbouring ",
    "protected-area land retained")

  paths$pressure <- file.path(
    paths$store_dir, "paurban.data.pa.population.pressure.fst")
  paths$pressure_manifest <- artifact_manifest_path(paths$pressure)
  paths$padonors_manifest <- artifact_manifest_path(paths$padonors)
  paths$pop_2000 <- pop_layers$pop_2000
  paths$grid_template <- grid_template_path

}

#################################
### input contracts #############
#################################
{
  cat("=== Baseline population around focal protected areas ===\n")
  required <- c(paths$padonors, paths$padonors_manifest,
                paths$pop_2000, paths$grid_template)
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

  assert_project_grid(rast(paths$pop_2000), "GHS-POP 2000")
  assert_project_grid(rast(paths$grid_template), "project-grid template")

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
### exact rings + extraction ####
#################################
{
  cat("\n=== Building and extracting 50-km outside-PA rings ===\n")
  t_ring <- proc.time()

  # Only boundary cells can contribute new outside-PA cells. The four-neighbour
  # definition is exact on the project lattice and avoids polygon reconstruction.
  boundary_cells <- function(cells) {
    cells <- as.integer(cells)
    row <- (cells - 1L) %/% grid_ncols + 1L
    col <- (cells - 1L) %% grid_ncols + 1L
    up <- ifelse(row > 1L, cells - grid_ncols, NA_integer_)
    down <- ifelse(row < grid_nrows, cells + grid_ncols, NA_integer_)
    left <- ifelse(col > 1L, cells - 1L, NA_integer_)
    right <- ifelse(col < grid_ncols, cells + 1L, NA_integer_)
    inside <- !is.na(up) & up %in% cells &
      !is.na(down) & down %in% cells &
      !is.na(left) & left %in% cells &
      !is.na(right) & right %in% cells
    cells[!inside]
  }

  # A 50-km disk contains 7,844 offsets per boundary cell, so enumerating every
  # offset would be needlessly quadratic in perimeter. Instead, each row offset
  # contributes one horizontal interval per boundary cell. Intervals are merged
  # within destination rows before they are expanded to project-grid cell ids.
  dilate_outside <- function(cells, radius_km) {
    cells <- as.integer(cells)
    boundary <- boundary_cells(cells)
    b_row <- (boundary - 1L) %/% grid_ncols + 1L
    b_col <- (boundary - 1L) %% grid_ncols + 1L
    shift <- seq.int(-radius_km, radius_km)
    half_width <- floor(sqrt(radius_km^2 - shift^2) + 1e-10)

    target_row <- rep(b_row, times = length(shift)) +
      rep(shift, each = length(boundary))
    centre_col <- rep(b_col, times = length(shift))
    half <- rep(half_width, each = length(boundary))
    left <- pmax.int(1L, centre_col - half)
    right <- pmin.int(grid_ncols, centre_col + half)
    keep <- target_row >= 1L & target_row <= grid_nrows
    target_row <- target_row[keep]
    left <- left[keep]
    right <- right[keep]

    ord <- order(target_row, left, right)
    target_row <- target_row[ord]
    left <- left[ord]
    right <- right[ord]
    row_start <- c(1L, which(diff(target_row) != 0L) + 1L)
    row_end <- c(row_start[-1L] - 1L, length(target_row))
    expanded <- vector("list", length(row_start))

    for (g in seq_along(row_start)) {
      ii <- row_start[g]:row_end[g]
      lo <- left[ii]
      hi <- right[ii]
      merged_lo <- integer(length(ii))
      merged_hi <- integer(length(ii))
      m <- 1L
      merged_lo[m] <- lo[1L]
      merged_hi[m] <- hi[1L]
      if (length(ii) > 1L) {
        for (j in 2:length(ii)) {
          if (lo[j] <= merged_hi[m] + 1L) {
            if (hi[j] > merged_hi[m]) merged_hi[m] <- hi[j]
          } else {
            m <- m + 1L
            merged_lo[m] <- lo[j]
            merged_hi[m] <- hi[j]
          }
        }
      }
      merged_lo <- merged_lo[seq_len(m)]
      merged_hi <- merged_hi[seq_len(m)]
      cols <- unlist(Map(seq.int, merged_lo, merged_hi), use.names = FALSE)
      expanded[[g]] <- as.integer(
        (target_row[row_start[g]] - 1L) * grid_ncols + cols)
    }
    setdiff(unlist(expanded, use.names = FALSE), cells)
  }

  summarize_ring <- function(rings, pa_batch, radius_km, all_cells,
                             pop_unique) {
    flat <- unlist(rings, use.names = FALSE)
    group <- rep.int(seq_along(rings), lengths(rings))
    if (!length(flat) || anyNA(flat)) {
      stop("Ring construction returned an empty or missing cell ledger.")
    }
    idx <- match(flat, all_cells)
    if (anyNA(idx)) stop("A ring cell was lost from the extraction spine.")
    pop <- pop_unique[idx]
    pop_valid <- is.finite(pop) & pop >= 0
    if (any(is.finite(pop) & pop < 0)) {
      stop("GHS-POP contains a finite negative value on a ring cell.")
    }

    n_grid <- tabulate(group, nbins = nrow(pa_batch))
    n_pop <- tabulate(group[pop_valid], nbins = nrow(pa_batch))
    pop_total <- as.numeric(rowsum(
      ifelse(pop_valid, pop, 0), group, reorder = FALSE))
    if (length(pop_total) != nrow(pa_batch)) {
      stop("A PA disappeared while aggregating ring population.")
    }

    data.frame(
      pa_uid = pa_batch$pa_uid,
      wdpaid = pa_batch$wdpaid,
      gid_0 = pa_batch$gid_0,
      n_pa_cells = pa_batch$n_pixels_eligible,
      population_year = POP_YEAR,
      ring_inner_km = 0L,
      ring_outer_km = as.integer(radius_km),
      n_grid_cells = as.integer(n_grid),
      n_population_cells = as.integer(n_pop),
      population_grid_coverage = n_pop / n_grid,
      population_total = ifelse(n_pop > 0L, pop_total, NA_real_),
      population_density_km2 = ifelse(n_pop > 0L, pop_total / n_pop, NA_real_),
      ring_definition = RING_DEFINITION,
      stringsAsFactors = FALSE)
  }

  n_batches <- ceiling(nrow(pa) / BATCH_SIZE)
  out_parts <- vector("list", n_batches * length(RING_KM))
  membership_count <- setNames(numeric(length(RING_KM)), RING_KM)

  for (b in seq_len(n_batches)) {
    from <- (b - 1L) * BATCH_SIZE + 1L
    to <- min(b * BATCH_SIZE, nrow(pa))
    pa_index <- from:to
    pa_batch <- pa[pa_index, , drop = FALSE]
    rings <- lapply(RING_KM, function(radius_km) {
      lapply(pa_cells[pa_index], dilate_outside, radius_km = radius_km)
    })
    names(rings) <- as.character(RING_KM)
    all_cells <- sort(unique(unlist(rings, recursive = TRUE,
                                    use.names = FALSE)))
    pop_unique <- extract_at_cells(
      paths$pop_2000, all_cells,
      label = sprintf("GHS-POP 2000 ring cells, batch %d/%d", b, n_batches))

    for (j in seq_along(RING_KM)) {
      radius_km <- RING_KM[j]
      part_index <- (b - 1L) * length(RING_KM) + j
      out_parts[[part_index]] <- summarize_ring(
        rings[[as.character(radius_km)]], pa_batch, radius_km,
        all_cells, pop_unique)
      membership_count[as.character(radius_km)] <-
        membership_count[as.character(radius_km)] +
        sum(lengths(rings[[as.character(radius_km)]]))
    }
    rm(rings, all_cells, pop_unique)
    invisible(gc())
    cat(sprintf("  batch %d/%d: PAs %s--%s\n", b, n_batches,
                fmt_n(from), fmt_n(to)))
  }

  out <- bind_rows(out_parts) %>% arrange(pa_uid, ring_outer_km)
  rm(out_parts, pa_cells)
  invisible(gc())
  cat(sprintf("  %s 50-km memberships (%s)\n",
              fmt_n(membership_count["50"]), elapsed_min(t_ring)))
}

#################################
### output contract #############
#################################
{
  cat("\n=== Validating and writing PA-level pressure artifact ===\n")
  if (nrow(out) != nrow(pa) * length(RING_KM) ||
      anyDuplicated(out[c("pa_uid", "ring_outer_km")]) ||
      !identical(sort(unique(out$ring_outer_km)), RING_KM)) {
    stop("The pressure output is not one 50-km row per focal PA.")
  }
  if (any(out$n_population_cells > out$n_grid_cells) ||
      any(out$n_pa_cells <= 0L) ||
      any(out$population_grid_coverage < 0 |
          out$population_grid_coverage > 1) ||
      any(out$population_total < 0, na.rm = TRUE) ||
      any(out$population_density_km2 < 0, na.rm = TRUE)) {
    stop("The output violates ring support or non-negative-population bounds.")
  }

  zero_support <- out$n_population_cells == 0L
  if (any(zero_support & (!is.na(out$population_total) |
                          !is.na(out$population_density_km2)))) {
    stop("A zero-support ring carries a population value.")
  }

  atomic_write_fst(out, paths$pressure)
  write_artifact_manifest(
    paths$pressure,
    producer = "code/paurban.data.pa.population.pressure.R",
    inputs = list(
      padonors = padonors_manifest$output,
      pop_2000 = file_fingerprint(paths$pop_2000, "md5"),
      grid_template = file_fingerprint(paths$grid_template, "md5")),
    contract = list(
      n_pa = nrow(pa),
      n_rows = nrow(out),
      population_year = POP_YEAR,
      ring_outer_km = RING_KM,
      ring_definition = RING_DEFINITION,
      batch_size = BATCH_SIZE,
      cell_size_m = grid_res,
      equal_area_cell_km2 = dst_cell_area / 1e6,
      neighbouring_pa_land_retained = TRUE,
      population_support = "finite non-negative GHS-POP 2000 cells",
      zero_support_rows = sum(zero_support)))

  cat(sprintf("  wrote %s (%s rows)\n", paths$pressure, fmt_n(nrow(out))))
  cat(sprintf("  zero-support PA-rings: %s\n", fmt_n(sum(zero_support))))
}

cat(sprintf("\n=== PA population-pressure artifact complete (%s) ===\n",
            elapsed_min(t_start)))
cat("Artifact: ", paths$pressure, "\n", sep = "")
cat("Manifest: ", paths$pressure_manifest, "\n", sep = "")
