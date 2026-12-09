#######################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.by-country.R #
### Country-wise summed-gap effects and percentage-change map ##########
#######################################################################
#
# Purpose: Report the shared summed-gap estimand (pascm_summed_gap() in the
#          config) separately by country on the good-pre-treatment-fit sample:
#          the country's summed post-designation gap as a percentage of its
#          summed post-designation augmented-synthetic outcome. Countries with
#          a non-positive summed counterfactual retain the summed gap in the
#          ledger but are not assigned a percentage. A matching-stratum block
#          bootstrap is recorded when a country contains at least two strata;
#          it does not determine the map shading.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#          <pathreat>/data/store/pathreat.data.countries.gpkg
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.by-country.csv
#          pub/figures/fig.scm.effect.by.country.png

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(fixest)
  library(ggplot2)
  library(sf)
})

#################################
### parameters and paths ########
#################################
{
  N_THREADS       <- 10L
  Z_95            <- qnorm(0.975)
  SEED            <- 20260728L
  BOOT            <- 1000L
  MAX_NRMSE       <- 1
  MAP_LIMIT_PCT   <- 100
  MAP_SIMPLIFY_M  <- 1000

  paths$pascmg_panel <- file.path(
    paths$store_dir,
    "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  paths$pascmg_country <- file.path(
    paths$results_dir,
    "paurban.analysis.pascm.pseudopanel.settlement.growth.by-country.csv")
  paths$pascmg_country_fig <- file.path(
    paths$figures_dir, "fig.scm.effect.by.country.png")
  paths$country_vec <- file.path(
    pathreat_root, "data/store/pathreat.data.countries.gpkg")
  paths$biome_vec <- file.path(
    pathreat_root, "data/external/Biomes/biome_moll.shp")

  needed <- c(paths$pascmg_panel, paths$country_vec, paths$biome_vec)
  missing <- needed[!file.exists(needed)]
  if (length(missing)) {
    stop("Country-level SCM inputs are missing: ",
         paste(missing, collapse = ", "), ".")
  }
  if (!is.finite(MAP_LIMIT_PCT) || MAP_LIMIT_PCT <= 0 ||
      !is.finite(MAP_SIMPLIFY_M) || MAP_SIMPLIFY_M < 0) {
    stop("The country-map display parameters are invalid.")
  }

  setFixest_nthreads(N_THREADS)
  dir.create(paths$results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(paths$figures_dir, recursive = TRUE, showWarnings = FALSE)

  cat("=== Country-wise summed-gap effects and percentage map ===\n")
  cat(sprintf("  map color scale saturates at +/- %d%%\n", MAP_LIMIT_PCT))
}

#################################
### PA gap panel and main sample #
#################################
{
  cat("\n=== PA gap panel and good-pre-fit sample ===\n")
  pan <- read_fst(
    paths$pascmg_panel,
    columns = pascm_optional_ownership_cols(paths$pascmg_panel, c(
      "unit_id", "arm", "pair_id", "year", "k", "treat_post", "y",
      "gid_0", "stratum_id", "own_type", "own_type_lookup_md5",
      "flat_pre", "sd_pre", "nrmse_ascm", "gap_ascm", "gap_scm",
      "n_cells", "no_growth", "fit_run_id", "sample", "spec", "pair_spec",
      countryvar_interface_names
    ))
  )
  invisible(pascm_settlement_growth_pa_arm(pan))

  provenance_fields <- c("fit_run_id", "sample", "spec", "pair_spec")
  provenance_n <- vapply(pan[provenance_fields], function(z) {
    length(unique(z))
  }, integer(1))
  if (any(provenance_n != 1L)) {
    stop("The pair panel carries more than one value for: ",
         paste(provenance_fields[provenance_n != 1L], collapse = ", "), ".")
  }
  FIT_RUN_ID <- unique(trimws(as.character(pan$fit_run_id)))
  SAMPLE_LABEL <- unique(as.character(pan$sample))
  SPEC_LABEL <- unique(as.character(pan$spec))
  PAIR_LABEL <- unique(as.character(pan$pair_spec))
  if (length(FIT_RUN_ID) != 1L || is.na(FIT_RUN_ID) || !nzchar(FIT_RUN_ID)) {
    stop("The pair panel does not identify exactly one nonblank fit_run_id.")
  }

  required_complete <- c(
    "unit_id", "arm", "pair_id", "year", "k", "treat_post", "y",
    "gid_0", "stratum_id", "flat_pre", "sd_pre", "gap_ascm")
  if (anyNA(pan[required_complete]) ||
      any(!is.finite(pan$y)) || any(!is.finite(pan$gap_ascm)) ||
      anyDuplicated(pan[c("pair_id", "arm", "year")])) {
    stop("The pair panel is incomplete, non-finite, or not unique by pair/arm/year.")
  }
  if (any(pan$treat_post != as.integer(pan$arm == 1L & pan$k >= 0L))) {
    stop("treat_post disagrees with arm and event time.")
  }

  u <- pan[!duplicated(pan$pair_id),
           c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm", "gid_0",
             "stratum_id")]
  pair_i <- match(pan$pair_id, u$pair_id)
  if (any(as.character(pan$gid_0) != as.character(u$gid_0[pair_i])) ||
      any(as.character(pan$stratum_id) !=
          as.character(u$stratum_id[pair_i]))) {
    stop("Country or matching stratum varies within pair_id.")
  }

  screen <- papanel_pre_fit_screen(
    u, max_nrmse = MAX_NRMSE, require_pre_var = TRUE)
  if (!identical(screen$flat, u$flat_pre == 1L)) {
    stop("The pre-fit helper and stored flat_pre indicator disagree.")
  }
  keep <- u$pair_id[screen$keep]
  main <- pan[pan$pair_id %in% keep & pan$arm == 1L, ]
  main_syn <- pan[pan$pair_id %in% keep & pan$arm == 0L, ]

  n_year <- length(unique(main$year))
  n_pa <- length(unique(main$pair_id))
  if (nrow(main) != n_pa * n_year || nrow(main_syn) != nrow(main) ||
      anyDuplicated(main[c("pair_id", "year")]) ||
      anyDuplicated(main_syn[c("pair_id", "year")])) {
    stop("The screened PA and synthetic arms are not rectangular pair-year panels.")
  }
  syn_i <- match(paste(main$pair_id, main$year),
                 paste(main_syn$pair_id, main_syn$year))
  if (anyNA(syn_i) ||
      any(abs(main$y - main$gap_ascm - main_syn$y[syn_i]) > 1e-8)) {
    stop("The synthetic arm does not reconstruct the PA-arm augmented-SCM gap.")
  }
  cat(sprintf(paste0("  main sample: %s PAs x %d years = %s PA-year rows, ",
                     "%s countries\n"),
              fmt_n(n_pa), n_year, fmt_n(nrow(main)),
              fmt_n(length(unique(main$gid_0)))))
}

#################################
### country-wise regressions ####
#################################
{
  cat("\n=== Summed-gap effects within countries ===\n")
  country_codes <- sort(unique(as.character(main$gid_0)))

  # One call for all countries; each country's interval resamples its own strata.
  set.seed(SEED)
  sg_all <- pascm_summed_gap(main$gap_ascm, main$y - main$gap_ascm, main$k >= 0L,
                             main$stratum_id,
                             group = factor(as.character(main$gid_0), levels = country_codes),
                             boot = BOOT, z = Z_95)
  if (!identical(sg_all$group, country_codes)) {
    stop("The summed-gap estimand did not return one row per country.")
  }

  fit_country <- function(gid) {
    d <- main[as.character(main$gid_0) == gid, ]
    d_syn <- main_syn[as.character(main_syn$gid_0) == gid, ]
    n_pa_i <- length(unique(d$pair_id))
    n_strata_i <- length(unique(d$stratum_id))
    if (n_pa_i == 0L || nrow(d) != n_pa_i * n_year ||
        nrow(d_syn) != nrow(d) ||
        !setequal(unique(d$treat_post), c(0L, 1L))) {
      stop(gid, " has no PAs, lacks pre/post support, or is not rectangular.")
    }

    sg <- sg_all[match(gid, sg_all$group), ]
    mean_pre  <- mean(d$gap_ascm[d$treat_post == 0L])
    mean_post <- mean(d$gap_ascm[d$treat_post == 1L])
    normalizable <- is.finite(sg$cf_total_m2) && sg$cf_total_m2 > 0
    inference_available <- n_strata_i >= 2L
    if (inference_available != is.finite(sg$total_se_m2)) {
      stop(gid, ": bootstrap availability disagrees with its stratum count.")
    }
    estimate  <- if (normalizable) sg$share_pct else NA_real_
    std_error <- if (normalizable && inference_available) sg$share_se_pct else NA_real_
    statistic <- estimate / std_error
    p_value <- 2 * pnorm(-abs(statistic))

    data.frame(
      gid_0 = gid,
      estimate = estimate,
      std_error = std_error,
      statistic = statistic,
      p_value = p_value,
      ci_low = estimate - Z_95 * std_error,
      ci_high = estimate + Z_95 * std_error,
      estimate_raw_m2 = sg$total_m2,
      std_error_raw_m2 = sg$total_se_m2,
      ci_low_raw_m2 = sg$total_ci_low_m2,
      ci_high_raw_m2 = sg$total_ci_high_m2,
      counterfactual_post_total_m2 = sg$cf_total_m2,
      pre_designation_share_pct = sg$pre_share_pct,
      mean_pre_gap = mean_pre,
      mean_post_gap = mean_post,
      n_obs = nrow(d),
      n_pre_obs = sum(d$treat_post == 0L),
      n_post_obs = sum(d$treat_post == 1L),
      n_pa = n_pa_i,
      n_strata = n_strata_i,
      few_strata = n_strata_i < 30L,
      normalization_available = normalizable,
      normalization_status = if (normalizable) {
        "positive summed post-designation augmented-synthetic outcome"
      } else {
        "not normalized: non-positive summed post-designation augmented-synthetic outcome"
      },
      inference_available = inference_available,
      inference_status = if (inference_available) {
        "matching-stratum block bootstrap, normal interval"
      } else {
        "not available: country contains one matching stratum"
      },
      sample = SAMPLE_LABEL,
      outcome = "raw annual observed-minus-augmented-synthetic settlement-growth gap",
      unit = "percent of the country's summed post-designation augmented-synthetic outcome",
      raw_unit = "m2, summed over the country's post-designation PA-years",
      normalization = paste0(
        "100 * summed post-designation gap / summed post-designation ",
        "augmented-synthetic settlement growth"),
      specification = "pascm_summed_gap(); no regression",
      estimand = "summed post-designation gap as a share of the summed counterfactual",
      uncertainty = paste0(
        "matching-stratum block bootstrap (", BOOT, " replicates, seed ", SEED,
        ") when >=2 strata; symmetric normal 95% CI; fitted SCM weights treated as fixed"),
      scm_spec = SPEC_LABEL,
      pair_spec = PAIR_LABEL,
      fit_run_id = FIT_RUN_ID,
      stringsAsFactors = FALSE
    )
  }

  country <- bind_rows(lapply(country_codes, fit_country))
  has_inference <- country$inference_available
  has_pct <- country$normalization_available
  if (nrow(country) != length(country_codes) ||
      anyDuplicated(country$gid_0) ||
      sum(country$n_pa) != n_pa || sum(country$n_obs) != nrow(main) ||
      any(!is.finite(country$estimate_raw_m2)) ||
      any(!is.finite(country$counterfactual_post_total_m2)) ||
      any(!is.finite(country$estimate[has_pct])) ||
      any(!is.na(country$estimate[!has_pct])) ||
      any(!is.finite(country$std_error[has_inference & has_pct])) ||
      any(country$std_error[has_inference & has_pct] <= 0) ||
      any(!is.na(country$std_error[!has_inference]))) {
    stop("Country estimates failed their coverage, value, or inference contract.")
  }
  if (any(abs(
    country$estimate[has_pct] -
      100 * country$estimate_raw_m2[has_pct] /
      country$counterfactual_post_total_m2[has_pct]
  ) > 1e-8)) {
    stop("At least one displayed country estimate violates its normalization identity.")
  }

  cat(sprintf(paste0("  %s country estimates; %s have positive denominators; ",
                     "%s have >=2 matching strata\n"),
              fmt_n(nrow(country)), fmt_n(sum(has_pct)),
              fmt_n(sum(has_inference))))
  cat(sprintf("  valid percentages: %s negative / %s positive\n",
              fmt_n(sum(country$estimate < 0, na.rm = TRUE)),
              fmt_n(sum(country$estimate > 0, na.rm = TRUE))))
  if (any(!has_pct)) {
    cat("  not mapped because the summed post-designation counterfactual is non-positive: ",
        paste(country$gid_0[!has_pct], collapse = ", "), "\n", sep = "")
  }
}

#################################
### map join and outputs ########
#################################
{
  cat("\n=== Country map and ledger ===\n")
  world <- st_read(
    paths$country_vec,
    query = paste0("SELECT gid_0, country, geom FROM ",
                   "\"pathreat.data.countries\""),
    quiet = TRUE)
  biome <- st_read(paths$biome_vec, quiet = TRUE)
  if (!inherits(world, "sf") || nrow(world) == 0L ||
      !all(c("gid_0", "country") %in% names(world))) {
    stop("The project country boundary did not return the expected sf layer.")
  }
  if (is.na(st_crs(world))) st_crs(world) <- st_crs(biome)
  if (is.na(st_crs(world)) || st_crs(world) != st_crs(biome)) {
    stop("The country and project-biome layers do not share one declared CRS.")
  }
  absent <- setdiff(country$gid_0, as.character(world$gid_0))
  if (length(absent)) {
    stop("Preferred-sample countries are absent from the map: ",
         paste(absent, collapse = ", "), ".")
  }

  map_i <- match(as.character(world$gid_0), country$gid_0)
  result_fields <- setdiff(names(country), "gid_0")
  for (v in result_fields) world[[v]] <- country[[v]][map_i]
  world$map_status <- ifelse(
    is.na(map_i), "Not in main sample",
    ifelse(!world$normalization_available,
           "Not normalized: non-positive synthetic mean",
           "Percentage mapped"))
  world$map_direction <- ifelse(
    is.finite(world$estimate),
    ifelse(world$estimate < 0, "Decrease", "Increase"), NA_character_)
  world$map_color_saturated <- is.finite(world$estimate) &
    abs(world$estimate) > MAP_LIMIT_PCT
  world$map_scale_limit_pct <- MAP_LIMIT_PCT
  world$assessment_reason <- ifelse(
    is.na(map_i), "No PA in the good-pre-treatment-fit sample",
    ifelse(!world$normalization_available,
           "Raw coefficient retained; percentage undefined because the post synthetic mean is non-positive",
           ifelse(world$inference_available,
                  "Percentage mapped; matching-stratum bootstrap inference available in ledger",
                  "Percentage mapped; bootstrap inference unavailable because country has one stratum")))
  # Stamp provenance and display metadata on every boundary row, including
  # countries outside the analytical sample, so a standalone ledger identifies
  # exactly which fitted artifact and scale generated the map.
  world$fit_run_id <- FIT_RUN_ID
  world$sample <- SAMPLE_LABEL
  world$scm_spec <- SPEC_LABEL
  world$pair_spec <- PAIR_LABEL

  out <- st_drop_geometry(world)
  out <- out[order(out$gid_0), , drop = FALSE]
  atomic_write_csv(out, paths$pascmg_country)

  world_plot <- suppressWarnings(
    st_simplify(st_make_valid(world), dTolerance = MAP_SIMPLIFY_M,
                preserveTopology = TRUE))
  world_mapped <- world_plot[is.finite(world_plot$estimate), ]
  map_breaks <- c(-MAP_LIMIT_PCT, -MAP_LIMIT_PCT / 2, 0,
                  MAP_LIMIT_PCT / 2, MAP_LIMIT_PCT)
  map_labels <- c(
    paste0("\u2264 -", MAP_LIMIT_PCT, "%"),
    paste0("-", MAP_LIMIT_PCT / 2, "%"),
    "0%",
    paste0(MAP_LIMIT_PCT / 2, "%"),
    paste0("\u2265 ", MAP_LIMIT_PCT, "%"))

  fig <- ggplot() +
    geom_sf(data = world_plot, fill = "#D9D9D9", color = "white",
            linewidth = 0.08) +
    geom_sf(data = world_mapped, aes(fill = estimate), color = "white",
            linewidth = 0.08) +
    scale_fill_gradient2(
      low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0,
      limits = c(-MAP_LIMIT_PCT, MAP_LIMIT_PCT), oob = scales::squish,
      breaks = map_breaks, labels = map_labels,
      name = "Change in settlement growth\nafter designation (%)"
    ) +
    coord_sf(datum = NA, expand = FALSE) +
    guides(fill = guide_colorbar(
      title.position = "top", title.hjust = 0.5,
      barwidth = grid::unit(10, "lines"),
      barheight = grid::unit(0.75, "lines"))) +
    theme_void(base_size = 10) +
    theme(
      legend.position = "bottom",
      legend.justification = "center",
      legend.title = element_text(size = 8.5, hjust = 0.5),
      legend.text = element_text(size = 8),
      plot.margin = margin(2, 2, 2, 2))

  figure_tmp <- tempfile(
    pattern = paste0(".", basename(paths$pascmg_country_fig), "."),
    tmpdir = dirname(paths$pascmg_country_fig), fileext = ".png")
  on.exit(unlink(figure_tmp), add = TRUE)
  ggsave(figure_tmp, fig, width = 17, height = 9.5, units = "cm",
         dpi = 600, bg = "white")
  if (!file.exists(figure_tmp) || file.size(figure_tmp) < 10000) {
    stop("The candidate country map is missing or implausibly small.")
  }
  atomic_rename(figure_tmp, paths$pascmg_country_fig)

  cat(sprintf("  Wrote %s (%s map features)\n",
              paths$pascmg_country, fmt_n(nrow(out))))
  cat(sprintf("  Wrote %s\n", paths$pascmg_country_fig))
}

cat("\n=== Country-wise aSCM gap analysis complete ===\n")
