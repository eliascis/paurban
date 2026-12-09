####################################################################
### paurban.analysis.papanel.scm.settlement.growth.selection.fig.R #
### MAIN-SAMPLE PA SITE-SELECTION CHARACTERISTICS ###################
####################################################################
#
# Purpose: Compare area-weighted baseline characteristics of the protected
#          areas in the main settlement-growth sample, their ridge-SCM-weighted
#          pseudo-PAs, and the eligible unprotected surface in the same
#          countries. Each group mean is divided by the unprotected-surface SD
#          without mean-centering, so the untreated series retains its level.
#
#          THE SCM GROUP IS THE CONVEX SPATIAL WEIGHTING ONLY. Ridge augmentation
#          adjusts the fitted OUTCOME path and cannot be represented as weights
#          on donor geography or static characteristics.
#
#          THE UNTREATED REFERENCE USES COMMON SUPPORT. Every reference cell is
#          eligible under the donor-surface mask, belongs to one of the main
#          sample's countries, and is observed in all four displayed WSF years.
#          The 20 GB unmatched file is streamed and never held whole.
#
# Input:   results/paurban.analysis.papanel.scm.settlement.growth.gaps.fst
#          results/paurban.analysis.papanel.scm.settlement.growth.weights.fst
#          data/store/paurban.data.papanel.parquet
#          data/external/pathreat.data.merge.unmatched.fst
#          data/store/paurban.data.settlement.grid.{1985,1990,1995,2000}.tif
#
# Output:  results/paurban.analysis.papanel.scm.settlement.growth.selection.csv
#          pub/figures/fig.papanel.scm.settlement.growth.selection.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(ggplot2)
})

t_start <- proc.time()

#################################
### parameters and paths ########
#################################
{
  BASE_YEARS <- c(1985L, 1990L, 1995L, 2000L)
  CHUNK_ROWS <- 5000000L
  REQUIRE_PRE_VAR <- TRUE
  MAX_NRMSE <- 1

  # These counts are already stated throughout the active manuscript. They are
  # tripwires on sample drift, not alternative sample definitions.
  EXPECT_MAIN_PA <- 9341L
  EXPECT_MAIN_COUNTRIES <- 125L

  GROUP_LEVELS <- c(
    "Protected areas",
    "SCM-weighted pseudo-PAs",
    "Eligible unprotected surface"
  )
  GROUP_COLOURS <- c(
    "Protected areas" = "#000000",
    "SCM-weighted pseudo-PAs" = "#E66101",
    "Eligible unprotected surface" = "#5E3C99"
  )
  GROUP_SHAPES <- c(
    "Protected areas" = 16L,
    "SCM-weighted pseudo-PAs" = 17L,
    "Eligible unprotected surface" = 15L
  )

  settle_spec <- data.frame(
    variable = sprintf("settlement_%d", rev(BASE_YEARS)),
    characteristic = sprintf("Settlement extent %d", rev(BASE_YEARS)),
    block = "Baseline settlement stock",
    unit = "m2 per 1-km cell",
    stringsAsFactors = FALSE
  )
  match_spec <- data.frame(
    variable = cov_spec$cov,
    characteristic = cov_spec$label,
    block = "Original matching covariates",
    unit = cov_spec$unit,
    stringsAsFactors = FALSE
  )
  display_spec <- rbind(settle_spec, match_spec)
  display_vars <- display_spec$variable

  paths$pscmg_gaps <- file.path(
    paths$results_dir,
    "paurban.analysis.papanel.scm.settlement.growth.gaps.fst")
  paths$pscmg_weights <- file.path(
    paths$results_dir,
    "paurban.analysis.papanel.scm.settlement.growth.weights.fst")
  paths$selection_csv <- file.path(
    paths$results_dir,
    "paurban.analysis.papanel.scm.settlement.growth.selection.csv")
  paths$selection_fig <- file.path(
    paths$figures_dir,
    "fig.papanel.scm.settlement.growth.selection.pdf")

  dir.create(paths$figures_dir, recursive = TRUE, showWarnings = FALSE)
}

#################################
### validate fitted inputs ######
#################################
{
  cat("=== Main-sample PA site-selection characteristics ===\n")

  required <- c(paths$pscmg_gaps, paths$pscmg_weights, paths$papanel,
                paths$unmatched, paths$unmatched_manifest,
                paths$settlement_grids_manifest,
                artifact_manifest_path(paths$papanel))
  missing <- required[!file.exists(required)]
  if (length(missing) > 0L) {
    stop("Missing required input(s):\n  ", paste(missing, collapse = "\n  "))
  }

  papanel_manifest <- readRDS(artifact_manifest_path(paths$papanel))
  validate_file_fingerprint(paths$papanel, papanel_manifest$output,
                            "PA-level panel")
  unmatched_manifest <- readRDS(paths$unmatched_manifest)
  validate_manifest_file(
    paths$unmatched, unmatched_manifest,
    fingerprint_field = "staged_fingerprint",
    size_field = "staged_size", mtime_field = "staged_mtime",
    md5_field = "source_md5", label = "staged unmatched universe"
  )

  gaps <- read_fst(paths$pscmg_gaps)
  dg <- validate_papanel_scm_gap_artifact(gaps)
  gap_run <- unique(trimws(as.character(dg$run_id)))
  if (length(gap_run) != 1L || !nzchar(gap_run) || anyNA(dg$run_id)) {
    stop("The gap database does not identify one nonblank fit run.")
  }

  scr <- papanel_pre_fit_screen(
    dg, max_nrmse = MAX_NRMSE, require_pre_var = REQUIRE_PRE_VAR
  )
  main <- dg[scr$keep, , drop = FALSE]
  main_ids <- sort(as.integer(main$pa_uid))
  main_countries <- sort(unique(as.character(main$gid_0)))
  if (nrow(main) != EXPECT_MAIN_PA ||
      length(main_countries) != EXPECT_MAIN_COUNTRIES) {
    stop(sprintf(paste0(
      "Main-sample drift: found %s PAs in %s countries, expected %s and %s. ",
      "Update the manuscript and this tripwire only after reviewing the new fit."),
      fmt_n(nrow(main)), fmt_n(length(main_countries)),
      fmt_n(EXPECT_MAIN_PA), fmt_n(EXPECT_MAIN_COUNTRIES)))
  }

  weights <- read_fst(paths$pscmg_weights)
  weight_cols <- c("pa_uid", "run_id", "donor_unit_id", "donor_idx", "weight")
  missing <- setdiff(weight_cols, names(weights))
  if (length(missing) > 0L) {
    stop("The donor-weight ledger is missing: ", paste(missing, collapse = ", "))
  }
  weight_run <- unique(trimws(as.character(weights$run_id)))
  if (length(weight_run) != 1L || !identical(weight_run, gap_run) ||
      anyNA(weights$run_id)) {
    stop("The donor weights and gap database do not share one fit run_id.")
  }
  if (anyNA(weights[weight_cols]) || any(!is.finite(weights$weight)) ||
      any(weights$weight < 0) || any(weights$weight > 1 + 1e-12) ||
      anyDuplicated(weights[c("pa_uid", "donor_unit_id")]) ||
      any(weights$donor_unit_id != weights$pa_uid * 101L + weights$donor_idx)) {
    stop("The donor-weight ledger violates its key, range, or unit-ID contract.")
  }

  weights_main <- weights[weights$pa_uid %in% main_ids, weight_cols, drop = FALSE]
  weight_sum <- rowsum(weights_main$weight, weights_main$pa_uid)
  weight_sq <- rowsum(weights_main$weight^2, weights_main$pa_uid)
  weight_max <- tapply(weights_main$weight, weights_main$pa_uid, max)
  weight_n <- table(weights_main$pa_uid)
  key <- as.character(main_ids)
  main_key <- match(main_ids, main$pa_uid)
  if (anyNA(match(key, rownames(weight_sum))) ||
      max(abs(weight_sum[key, 1L] - 1)) > 1e-10 ||
      !identical(as.integer(weight_n[key]), as.integer(main$n_donors[main_key])) ||
      !isTRUE(all.equal(as.numeric(1 / weight_sq[key, 1L]),
                        main$eff_donors[main_key], tolerance = 1e-12,
                        check.attributes = FALSE)) ||
      !isTRUE(all.equal(as.numeric(weight_max[key]), main$w_max[main_key],
                        tolerance = 1e-12, check.attributes = FALSE))) {
    stop("Main-sample donor weights do not reconstruct the fit diagnostics.")
  }
  cat(sprintf("  fit: %s | %s PAs in %s countries | %s donor weights\n",
              gap_run, fmt_n(nrow(main)), fmt_n(length(main_countries)),
              fmt_n(nrow(weights_main))))
}

#################################
### PA and SCM characteristics ##
#################################
{
  cat("\n=== Reading PA and pseudo-PA characteristics ===\n")
  panel <- open_dataset(paths$papanel) %>%
    filter(pa_uid %in% main_ids, year %in% BASE_YEARS) %>%
    select(unit_id, year, pa_uid, arm, donor_idx, n, n_settlement,
           s_settlement, all_of(mlist)) %>%
    collect()
  panel <- panel[order(panel$pa_uid, panel$unit_id, panel$year), ]

  expected_units <- nrow(weights_main) + nrow(main)
  if (nrow(panel) != expected_units * length(BASE_YEARS) ||
      anyDuplicated(panel[c("unit_id", "year")]) ||
      !identical(sort(unique(panel$year)), BASE_YEARS) ||
      anyNA(panel[c("unit_id", "year", "pa_uid", "arm", "n",
                    "n_settlement", "s_settlement", mlist)]) ||
      any(!is.finite(panel$s_settlement)) || any(panel$s_settlement < 0) ||
      any(panel$n <= 0L) || any(panel$n_settlement != panel$n)) {
    stop("The main-sample PA-panel slice is incomplete, duplicated, or invalid.")
  }

  p2000 <- panel[panel$year == 2000L, , drop = FALSE]
  pa_static <- p2000[p2000$arm == 1L, , drop = FALSE]
  donor_static <- p2000[p2000$arm == 0L, , drop = FALSE]
  if (nrow(pa_static) != nrow(main) || anyDuplicated(pa_static$pa_uid) ||
      nrow(donor_static) != nrow(weights_main)) {
    stop("The year-2000 panel slice does not contain one PA and every fitted donor.")
  }

  w_join <- weights_main[, c("pa_uid", "donor_unit_id", "weight")]
  names(w_join)[names(w_join) == "donor_unit_id"] <- "unit_id"
  donor_static <- left_join(donor_static, w_join,
                            by = c("pa_uid", "unit_id"))
  if (anyNA(donor_static$weight) || nrow(donor_static) != nrow(weights_main)) {
    stop("The donor weights do not join one-to-one onto the PA panel.")
  }

  pa_area <- pa_static[, c("pa_uid", "n")]
  names(pa_area)[2L] <- "pa_area"
  donor_area <- left_join(
    donor_static[, c("pa_uid", "unit_id", "n")], pa_area, by = "pa_uid"
  )
  if (anyNA(donor_area$pa_area) || any(donor_area$n != donor_area$pa_area)) {
    stop("A fitted pseudo-PA does not reproduce its PA's cell area.")
  }

  scm_static <- donor_static %>%
    group_by(pa_uid) %>%
    summarise(across(all_of(mlist), ~ sum(.x * weight)), .groups = "drop")
  if (nrow(scm_static) != nrow(main) || anyNA(scm_static)) {
    stop("SCM-weighted matching covariates are incomplete.")
  }

  pa_settle <- panel[panel$arm == 1L,
                     c("pa_uid", "year", "s_settlement", "n_settlement")]
  pa_settle$value <- pa_settle$s_settlement / pa_settle$n_settlement
  donor_settle <- panel[panel$arm == 0L,
                        c("pa_uid", "unit_id", "year", "s_settlement",
                          "n_settlement")]
  donor_settle <- left_join(donor_settle, w_join,
                            by = c("pa_uid", "unit_id"))
  if (anyNA(donor_settle$weight)) {
    stop("Settlement stocks do not align with the donor weights.")
  }
  donor_settle$value <- donor_settle$s_settlement / donor_settle$n_settlement
  scm_settle <- donor_settle %>%
    group_by(pa_uid, year) %>%
    summarise(value = sum(value * weight), .groups = "drop")

  pa_area <- pa_area[match(main_ids, pa_area$pa_uid), ]
  if (anyNA(pa_area$pa_uid) || anyDuplicated(pa_area$pa_uid)) {
    stop("The treated-area weights do not align with the main sample.")
  }
  area_total <- sum(pa_area$pa_area)

  pa_raw <- setNames(numeric(length(display_vars)), display_vars)
  scm_raw <- setNames(numeric(length(display_vars)), display_vars)
  for (v in mlist) {
    p <- pa_static[match(main_ids, pa_static$pa_uid), ]
    s <- scm_static[match(main_ids, scm_static$pa_uid), ]
    pa_raw[v] <- weighted.mean(p[[v]], pa_area$pa_area)
    scm_raw[v] <- weighted.mean(s[[v]], pa_area$pa_area)
  }
  for (yr in BASE_YEARS) {
    v <- sprintf("settlement_%d", yr)
    p <- pa_settle[pa_settle$year == yr, ]
    s <- scm_settle[scm_settle$year == yr, ]
    p <- p[match(main_ids, p$pa_uid), ]
    s <- s[match(main_ids, s$pa_uid), ]
    if (anyNA(p$pa_uid) || anyNA(s$pa_uid)) {
      stop("A settlement year does not cover every main-sample PA.")
    }
    pa_raw[v] <- weighted.mean(p$value, pa_area$pa_area)
    scm_raw[v] <- weighted.mean(s$value, pa_area$pa_area)
  }

  if (any(diff(pa_raw[sprintf("settlement_%d", BASE_YEARS)]) < -1e-6) ||
      any(diff(scm_raw[sprintf("settlement_%d", BASE_YEARS)]) < -1e-6)) {
    stop("Area-weighted PA or SCM settlement stock decreases over time.")
  }
  cat(sprintf("  %s treated cells represented in each area-weighted group\n",
              fmt_n(area_total)))
}

#################################
### untreated reference surface #
#################################
{
  cat("\n=== Streaming the eligible unprotected reference surface ===\n")

  settlement_manifest <- readRDS(paths$settlement_grids_manifest)
  if (!identical(as.integer(settlement_manifest$years),
                 as.integer(sort(PAPANEL_WSF_YEARS))) ||
      is.null(settlement_manifest$outputs)) {
    stop("The settlement-grid manifest does not attest the current WSF series.")
  }
  settle_paths <- setNames(
    vapply(BASE_YEARS, settlement_grid_raster, character(1)),
    sprintf("settlement_%d", BASE_YEARS)
  )
  for (nm in names(settle_paths)) {
    if (!file.exists(settle_paths[[nm]]) ||
        is.null(settlement_manifest$outputs[[nm]])) {
      stop("Missing attested settlement grid: ", nm)
    }
    validate_file_fingerprint(settle_paths[[nm]],
                              settlement_manifest$outputs[[nm]], nm)
    assert_project_grid(rast(settle_paths[[nm]]), nm)
  }
  settle_stack <- rast(unname(settle_paths))
  names(settle_stack) <- names(settle_paths)

  stream_cols <- c(
    "x", "y", "treat", "ever_pa", "buffer_5km", "pa_year_designated",
    "admin1_id", "biome_raster", "country_rast", "gid_0", mlist
  )
  n_universe <- metadata_fst(paths$unmatched)$nrOfRows
  ref_n <- 0
  ref_sum <- setNames(numeric(length(display_vars)), display_vars)
  ref_sumsq <- setNames(numeric(length(display_vars)), display_vars)
  ref_countries <- character(0)
  chunk <- 0L
  t_scan <- proc.time()

  for (from in seq(1, n_universe, by = CHUNK_ROWS)) {
    to <- min(from + CHUNK_ROWS - 1, n_universe)
    chunk <- chunk + 1L
    d <- read_fst(paths$unmatched, columns = stream_cols, from = from, to = to)
    keep <- matching_keep_mask(d) & d$treat == 0L &
      ((d$ever_pa == 0L) %in% TRUE) &
      as.character(d$gid_0) %in% main_countries
    d <- d[keep, , drop = FALSE]
    rm(keep)

    if (nrow(d) > 0L) {
      cell_id <- ghsl_cell_from_corner(d$x, d$y)
      ord <- order(cell_id)
      d <- d[ord, , drop = FALSE]
      cell_id <- cell_id[ord]
      settle <- as.matrix(settle_stack[cell_id])
      if (nrow(settle) != nrow(d) || ncol(settle) != length(BASE_YEARS)) {
        stop("WSF extraction did not preserve the streamed cell rows.")
      }
      colnames(settle) <- sprintf("settlement_%d", BASE_YEARS)
      common <- stats::complete.cases(settle)
      d <- d[common, , drop = FALSE]
      settle <- settle[common, , drop = FALSE]

      if (nrow(d) > 0L) {
        if (any(settle < -1e-8) || any(settle > WSF_SHARE_MAX + 1e-8)) {
          stop("An untreated WSF value lies outside the settled-share bounds.")
        }
        settle[settle < 0] <- 0
        settle[settle > WSF_SHARE_MAX] <- WSF_SHARE_MAX
        if (any(settle[, -1L, drop = FALSE] <
                settle[, -ncol(settle), drop = FALSE] - 1e-8)) {
          stop("An untreated WSF settlement stock decreases over time.")
        }
        settle <- settle * dst_cell_area

        for (v in mlist) {
          ref_sum[v] <- ref_sum[v] + sum(d[[v]])
          ref_sumsq[v] <- ref_sumsq[v] + sum(d[[v]]^2)
        }
        for (v in colnames(settle)) {
          ref_sum[v] <- ref_sum[v] + sum(settle[, v])
          ref_sumsq[v] <- ref_sumsq[v] + sum(settle[, v]^2)
        }
        ref_n <- ref_n + nrow(d)
        ref_countries <- union(ref_countries, as.character(d$gid_0))
      }
      rm(cell_id, ord, settle, common)
    }
    rm(d)
    invisible(gc())
    cat(sprintf("  chunk %d/%d | %s rows scanned | %s reference cells | %.1f min\n",
                chunk, ceiling(n_universe / CHUNK_ROWS), fmt_n(to),
                fmt_n(ref_n), (proc.time() - t_scan)[3] / 60))
  }
  rm(settle_stack)
  invisible(gc())

  if (ref_n <= 1L ||
      !identical(sort(unique(ref_countries)), main_countries)) {
    stop("The common-support untreated surface is empty or misses a main country.")
  }
  ref_mean <- ref_sum / ref_n
  ref_var <- (ref_sumsq - ref_sum^2 / ref_n) / (ref_n - 1)
  ref_sd <- sqrt(ref_var)
  if (any(!is.finite(ref_mean)) || any(!is.finite(ref_sd)) || any(ref_sd <= 0)) {
    stop("An untreated reference mean or standard deviation is invalid.")
  }
  if (any(diff(ref_mean[sprintf("settlement_%d", BASE_YEARS)]) < -1e-6)) {
    stop("The untreated area-weighted settlement stock decreases over time.")
  }
  cat(sprintf("  common support: %s cells in all %s main-sample countries\n",
              fmt_n(ref_n), fmt_n(length(ref_countries))))
}

#################################
### scale and write #############
#################################
{
  cat("\n=== Scaling by untreated-cell SD and writing ===\n")
  group_raw <- list(
    "Protected areas" = pa_raw,
    "SCM-weighted pseudo-PAs" = scm_raw,
    "Eligible unprotected surface" = ref_mean
  )
  group_area <- c(
    "Protected areas" = area_total,
    "SCM-weighted pseudo-PAs" = area_total,
    "Eligible unprotected surface" = ref_n
  )

  out <- bind_rows(lapply(GROUP_LEVELS, function(g) {
    raw <- group_raw[[g]][display_vars]
    data.frame(
      display_spec,
      group = g,
      raw_mean = as.numeric(raw),
      untreated_mean = as.numeric(ref_mean[display_vars]),
      untreated_sd = as.numeric(ref_sd[display_vars]),
      sd_scaled_mean = as.numeric(raw / ref_sd[display_vars]),
      n_area_cells = as.numeric(group_area[g]),
      n_pa = if (g == "Eligible unprotected surface") NA_integer_ else nrow(main),
      n_countries = length(main_countries),
      reference_cells = ref_n,
      fit_run_id = gap_run,
      sample = paste0(unique(gaps$sample),
                      " | good pre-fit: sd_pre > 0 & nrmse_ascm <= ",
                      MAX_NRMSE),
      stringsAsFactors = FALSE
    )
  }))
  if (nrow(out) != nrow(display_spec) * length(GROUP_LEVELS) ||
      anyNA(out[c("variable", "group", "raw_mean", "untreated_mean",
                  "untreated_sd", "sd_scaled_mean")]) ||
      any(!is.finite(out$sd_scaled_mean)) ||
      !isTRUE(all.equal(
        out$sd_scaled_mean[out$group == "Eligible unprotected surface"],
        as.numeric(ref_mean[display_vars] / ref_sd[display_vars]),
        tolerance = 1e-12, check.attributes = FALSE
      ))) {
    stop("The selection-statistics output is incomplete or non-finite.")
  }

  out <- out[order(match(out$variable, display_vars),
                   match(out$group, GROUP_LEVELS)), ]
  row.names(out) <- NULL
  atomic_write_csv(out, paths$selection_csv)

  plot_data <- out
  plot_data$group <- factor(plot_data$group, levels = GROUP_LEVELS)
  plot_data$block <- factor(
    plot_data$block,
    levels = c("Baseline settlement stock", "Original matching covariates")
  )
  plot_data$characteristic <- factor(
    plot_data$characteristic,
    levels = rev(display_spec$characteristic)
  )
  x_range <- range(c(0, plot_data$sd_scaled_mean))

  p <- ggplot(
    plot_data,
    aes(x = sd_scaled_mean, y = characteristic,
        colour = group, shape = group)
  ) +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.45) +
    geom_point(position = position_dodge(width = 0.55), size = 2.5,
               stroke = 0.8) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y") +
    scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
    scale_shape_manual(values = GROUP_SHAPES, drop = FALSE) +
    scale_x_continuous(
      limits = x_range,
      breaks = scales::breaks_pretty(n = 6),
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    labs(
      x = "Area-weighted mean / eligible-unprotected SD",
      y = NULL,
      colour = NULL,
      shape = NULL
    ) +
    theme_minimal(base_size = 9) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.spacing.y = grid::unit(0.45, "lines"),
      strip.text = element_text(face = "bold", hjust = 0),
      strip.background = element_rect(fill = "grey96", colour = NA),
      legend.position = "top",
      legend.justification = "left",
      legend.box.just = "left",
      plot.margin = margin(4, 6, 4, 4)
    )

  ggsave(
    paths$selection_fig, plot = p, device = grDevices::cairo_pdf,
    units = "cm", width = 17, height = 14
  )

  cat(sprintf("  CSV:    %s (%s rows)\n", paths$selection_csv, fmt_n(nrow(out))))
  cat(sprintf("  Figure: %s\n", paths$selection_fig))
  cat("\n  Area-weighted settlement means (m2 per 1-km cell):\n")
  print(out[out$variable %in% sprintf("settlement_%d", rev(BASE_YEARS)),
            c("characteristic", "group", "raw_mean", "sd_scaled_mean")],
        row.names = FALSE)
}

cat(sprintf("\n=== Site-selection figure complete (%s) ===\n",
            elapsed_min(t_start)))
