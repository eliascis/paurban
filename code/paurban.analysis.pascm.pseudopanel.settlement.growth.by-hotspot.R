#########################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.by-hotspot.R ###
### Figure 2-style gap regressions and map by biodiversity hotspot     ###
#########################################################################
#
# Purpose: Assign every main-sample PA to each biodiversity hotspot
#          intersected by at least one eligible PA cell. Within every hotspot
#          containing at least one main-sample PA, report the shared summed-gap
#          estimand (pascm_summed_gap() in the config): the hotspot's summed
#          post-designation gap as a percentage of its summed post-designation
#          augmented-synthetic outcome. Figure 6 maps that point estimate on
#          Figure 2's continuous diverging scale and does not encode statistical
#          significance. Figure 5 remains the inferential display: it retains
#          only hotspots with at least 10 PAs and two matching strata, with a
#          matching-stratum block bootstrap of the ratio. Both figures use the
#          same written result ledger.
#
#          The hotspots are also pooled into five ecosystem
#          groups, each hotspot going to the group of the most common WWF biome
#          among its PAs, and the PAs that touch no hotspot are estimated as a
#          sixth group. A PA that touches hotspots of two groups belongs to the
#          group holding more of its cells, so the six groups partition the main
#          sample. The six estimates are the hotspot panel of the main-text
#          figure that the ownership-hotspots figure script draws. The coefficient
#          plot of the single hotspots is a supplementary figure and carries the
#          row for PAs outside hotspots, which is part of its adjustment.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#          data/store/paurban.data.padonors.rds + manifest
#          <pathreat>/data/store/pathreat.data.hotspots.raster.tif
#          <pathreat>/data/external/hotspots_wgs84.gpkg
#          <pathreat>/data/store/pathreat.data.countries.gpkg
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.by-hotspot.csv
#          results/paurban.analysis.pascm.pseudopanel.settlement.growth.by-hotspot.groups.csv
#          pub/tables/tab.pascm.pseudopanel.settlement.growth.by-hotspot.groups.tex
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.by-hotspot.pdf
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.by-hotspot.map.png

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(fixest)
  library(ggplot2)
  library(sf)
})

t_start <- proc.time()

#################################
### parameters and paths ########
#################################
{
  N_THREADS       <- 10L
  Z_95            <- qnorm(0.975)
  SEED <- 20260728L
  BOOT <- 1000L
  REQUIRE_PRE_VAR <- TRUE
  MAX_NRMSE       <- 1
  MIN_N_PA_GROUP  <- 10L
  MIN_N_STRATA_GROUP <- 2L
  MAP_LIMIT_PCT   <- 100

  CATEGORY_LEVELS <- c(
    "Decrease", "Increase", "Inconclusive", "Not assessed")
  SIGNIFICANCE_LEVELS <- c("p >= 0.10", "p < 0.10", "p < 0.05")

  paths$pascmg_panel <- file.path(
    paths$store_dir,
    "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  paths$pascmg_hotspot <- file.path(
    paths$results_dir,
    "paurban.analysis.pascm.pseudopanel.settlement.growth.by-hotspot.csv")
  paths$pascmg_hotspot_groups <- file.path(
    paths$results_dir,
    "paurban.analysis.pascm.pseudopanel.settlement.growth.by-hotspot.groups.csv")
  paths$pascmg_hotspot_groups_tab <- file.path(
    paths$tables_dir,
    "tab.pascm.pseudopanel.settlement.growth.by-hotspot.groups.tex")
  paths$pascmg_hotspot_fig <- file.path(
    paths$figures_dir,
    "fig.pascm.pseudopanel.settlement.growth.by-hotspot.pdf")

  # WWF biome code -> ecosystem group. A hotspot goes to the group of the most
  # common biome among its main-sample PAs; a most common biome that is not
  # listed here (boreal forest, tundra, rock and ice) stops the script.
  BIOME_GROUP <- c(
    `12` = "Mediterranean-type",
    `4` = "Temperate forests", `5` = "Temperate forests",
    `1` = "Tropical moist forests", `14` = "Tropical moist forests",
    `2` = "Tropical dry and conifer forests", `3` = "Tropical dry and conifer forests",
    `7` = "Grasslands, savannas and drylands", `8` = "Grasslands, savannas and drylands",
    `9` = "Grasslands, savannas and drylands", `10` = "Grasslands, savannas and drylands",
    `13` = "Grasslands, savannas and drylands")
  BIOME_NAME <- c(
    `1` = "Tropical and subtropical moist broadleaf forests",
    `2` = "Tropical and subtropical dry broadleaf forests",
    `3` = "Tropical and subtropical coniferous forests",
    `4` = "Temperate broadleaf and mixed forests",
    `5` = "Temperate conifer forests",
    `7` = "Tropical and subtropical grasslands, savannas and shrublands",
    `8` = "Temperate grasslands, savannas and shrublands",
    `9` = "Flooded grasslands and savannas",
    `10` = "Montane grasslands and shrublands",
    `12` = "Mediterranean forests, woodlands and scrub",
    `13` = "Deserts and xeric shrublands",
    `14` = "Mangroves")
  ECOSYSTEM_GROUPS <- unique(unname(BIOME_GROUP))
  OUTSIDE_LABEL <- "Outside hotspots"
  paths$pascmg_hotspot_map <- file.path(
    paths$figures_dir,
    "fig.pascm.pseudopanel.settlement.growth.by-hotspot.map.png")
  paths$hotspot_raster <- file.path(
    pathreat_root, "data/store/pathreat.data.hotspots.raster.tif")
  paths$hotspot_vec <- file.path(
    pathreat_root, "data/external/hotspots_wgs84.gpkg")
  paths$country_vec <- file.path(
    pathreat_root, "data/store/pathreat.data.countries.gpkg")
  paths$padonors_manifest <- artifact_manifest_path(paths$padonors)

  needed <- c(
    paths$pascmg_panel, paths$padonors, paths$padonors_manifest,
    paths$hotspot_raster, paths$hotspot_vec, paths$country_vec)
  missing <- needed[!file.exists(needed)]
  if (length(missing)) {
    stop("Hotspot-analysis inputs are missing: ",
         paste(missing, collapse = ", "), ".")
  }
  if (MIN_N_PA_GROUP < 2L || MIN_N_STRATA_GROUP < 2L ||
      !is.finite(MAX_NRMSE) || MAX_NRMSE <= 0 ||
      !is.finite(MAP_LIMIT_PCT) || MAP_LIMIT_PCT <= 0) {
    stop("The hotspot analysis parameters are invalid.")
  }

  setFixest_nthreads(N_THREADS)
  dir.create(paths$results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(paths$figures_dir, recursive = TRUE, showWarnings = FALSE)

  cat("=== Summed-gap effects by biodiversity hotspot ===\n")
  cat(sprintf(
    paste0("  good pre-fit sample | map point estimates for every represented ",
           "hotspot | Figure 5 inference requires >= %d PAs and >= %d ",
           "matching strata\n"), MIN_N_PA_GROUP, MIN_N_STRATA_GROUP))
  cat(sprintf("  map color scale saturates at +/- %d%%\n", MAP_LIMIT_PCT))
}

#################################
### PA gap panel and main sample
#################################
{
  cat("\n=== PA gap panel and main sample ===\n")
  t1 <- proc.time()

  pan <- read_fst(
    paths$pascmg_panel,
    columns = pascm_optional_ownership_cols(paths$pascmg_panel, c(
      "unit_id", "arm", "pair_id", "wdpaid", "year", "k",
      "treat_post", "y", "gid_0", "stratum_id", "flat_pre", "sd_pre",
      "nrmse_ascm", "gap_ascm", "gap_scm", "n_cells", "no_growth",
      "fit_run_id", "sample", "spec", "pair_spec", "own_type",
      "own_type_lookup_md5", "biome_raster", countryvar_interface_names
    ))
  )
  pa_contract <- pascm_settlement_growth_pa_arm(pan)
  if (any(pa_contract$pa_uid != pa_contract$pair_id)) {
    stop("The PA-arm helper does not map pa_uid identically to pair_id.")
  }
  pan$pa_uid <- pan$pair_id
  rm(pa_contract)

  provenance_fields <- c("fit_run_id", "sample", "spec", "pair_spec")
  provenance_n <- vapply(pan[provenance_fields], function(z) {
    length(unique(z))
  }, integer(1))
  if (any(provenance_n != 1L)) {
    stop("The pair panel carries more than one value for: ",
         paste(provenance_fields[provenance_n != 1L], collapse = ", "), ".")
  }
  FIT_RUN_ID <- unique(pan$fit_run_id)
  SAMPLE_LABEL <- unique(pan$sample)
  SPEC_LABEL <- unique(pan$spec)
  PAIR_LABEL <- unique(pan$pair_spec)

  required_complete <- c(
    "unit_id", "arm", "pair_id", "wdpaid", "year", "k",
    "treat_post", "y", "gid_0", "stratum_id", "flat_pre", "sd_pre",
    "n_cells")
  if (anyNA(pan[required_complete])) {
    stop("The pair panel carries NA in a key, outcome, diagnostic, or stratum field.")
  }
  if (anyDuplicated(pan[c("pair_id", "arm", "year")])) {
    stop("The pair panel is not unique on (pair_id, arm, year).")
  }
  if (any(pan$treat_post != as.integer(pan$arm == 1L & pan$k >= 0L))) {
    stop("treat_post disagrees with arm and event time.")
  }
  if (any(!is.finite(pan$n_cells)) || any(pan$n_cells <= 0) ||
      any(abs(pan$n_cells - round(pan$n_cells)) > 1e-8)) {
    stop("n_cells must be positive, finite, and integer-valued.")
  }

  u <- pan[!duplicated(pan$pair_id),
           c("pair_id", "pa_uid", "wdpaid", "gid_0", "stratum_id",
             "flat_pre", "sd_pre", "nrmse_ascm", "n_cells")]
  if (anyDuplicated(u$pa_uid) || anyDuplicated(u$wdpaid)) {
    stop("The pair registry is not unique by PA identity.")
  }
  pair_i <- match(pan$pair_id, u$pair_id)
  constant_fields <- c(
    "pa_uid", "wdpaid", "gid_0", "stratum_id", "flat_pre", "sd_pre",
    "n_cells")
  bad_constant <- vapply(constant_fields, function(v) {
    any(pan[[v]] != u[[v]][pair_i])
  }, logical(1))
  if (any(bad_constant)) {
    stop("A hotspot-analysis field varies within pair_id: ",
         paste(names(bad_constant)[bad_constant], collapse = ", "), ".")
  }

  scr <- papanel_pre_fit_screen(
    u, max_nrmse = MAX_NRMSE, require_pre_var = REQUIRE_PRE_VAR)
  if (!identical(scr$flat, u$flat_pre == 1L)) {
    stop("The pre-fit helper and stored flat_pre indicator disagree.")
  }
  keep <- u$pair_id[scr$keep]
  main <- pan[pan$pair_id %in% keep & pan$arm == 1L, ]
  main_syn <- pan[pan$pair_id %in% keep & pan$arm == 0L, ]
  if (any(!is.finite(main$gap_ascm))) {
    stop("The raw augmented-SCM hotspot gap is not finite.")
  }

  n_year <- length(unique(main$year))
  n_pa <- length(unique(main$pair_id))
  if (nrow(main) != n_pa * n_year || nrow(main_syn) != nrow(main) ||
      anyDuplicated(main[c("pair_id", "year")]) ||
      anyDuplicated(main_syn[c("pair_id", "year")])) {
    stop("The screened PA-arm sample is not a rectangular PA-year panel.")
  }
  syn_i <- match(paste(main$pair_id, main$year),
                 paste(main_syn$pair_id, main_syn$year))
  if (anyNA(syn_i) ||
      any(abs(main$y - main$gap_ascm - main_syn$y[syn_i]) > 1e-8)) {
    stop("The synthetic arm does not reconstruct the PA-arm augmented-SCM gap.")
  }
  pa_main <- main[!duplicated(main$pair_id),
                  c("pair_id", "pa_uid", "wdpaid", "gid_0", "stratum_id",
                    "n_cells", "biome_raster")]
  if (anyNA(pa_main$biome_raster)) stop("A main-sample PA has no biome.")
  row.names(pa_main) <- NULL

  cat(sprintf(
    "  main sample: %s PAs x %d years = %s PA-year rows, %s countries (%s)\n",
    fmt_n(n_pa), n_year, fmt_n(nrow(main)),
    fmt_n(length(unique(main$gid_0))), elapsed_min(t1)))
}

#################################
### hotspot lookup and membership
#################################
{
  cat("\n=== Exact PA-to-hotspot membership ===\n")
  hotspot_sf <- st_read(
    paths$hotspot_vec, layer = "hotspots", quiet = TRUE)
  if (!inherits(hotspot_sf, "sf") || nrow(hotspot_sf) == 0L ||
      !all(c("NAME", "Type") %in% names(hotspot_sf)) ||
      is.na(st_crs(hotspot_sf))) {
    stop("The canonical hotspot polygon layer is missing fields or CRS.")
  }
  hotspot_lookup <- data.frame(
    hotspot_id = seq_len(nrow(hotspot_sf)),
    hotspot_name = trimws(as.character(hotspot_sf$NAME)),
    stringsAsFactors = FALSE)
  if (nrow(hotspot_lookup) != 36L ||
      any(!nzchar(hotspot_lookup$hotspot_name)) ||
      anyDuplicated(hotspot_lookup$hotspot_id) ||
      anyDuplicated(hotspot_lookup$hotspot_name)) {
    stop("The canonical hotspot lookup is not 36 unique ordered names.")
  }

  hotspot_raster <- rast(paths$hotspot_raster)
  hotspot_minmax <- minmax(hotspot_raster)
  if (nlyr(hotspot_raster) != 1L ||
      !identical(as.integer(hotspot_minmax[, 1L]), c(1L, 36L))) {
    stop("The hotspot raster does not carry the expected ID range 1--36.")
  }

  padonors_manifest <- readRDS(paths$padonors_manifest)
  if (!identical(padonors_manifest$producer, "code/paurban.data.padonors.R") ||
      is.null(padonors_manifest$output)) {
    stop("The PA-donor manifest has no recognized producer/output contract.")
  }
  validate_file_fingerprint(
    paths$padonors, padonors_manifest$output, "PA donor-pool artifact")
  pad <- readRDS(paths$padonors)
  pad_req <- c("pa_uid", "wdpaid", "n_pixels_eligible")
  pad_missing <- setdiff(pad_req, names(pad$pa))
  if (length(pad_missing) || is.null(pad$pa_cells) ||
      length(pad$pa_cells) != nrow(pad$pa) ||
      is.null(names(pad$pa_cells)) || anyDuplicated(names(pad$pa_cells))) {
    stop("The PA-donor artifact lacks its PA registry or named PA cell lists.")
  }

  registry_i <- match(pa_main$pa_uid, pad$pa$pa_uid)
  if (anyNA(registry_i) ||
      any(pad$pa$wdpaid[registry_i] != pa_main$wdpaid) ||
      any(pad$pa$n_pixels_eligible[registry_i] != pa_main$n_cells)) {
    stop("The pseudopanel and PA-donor registry disagree on PA identity or size.")
  }
  main_cells <- pad$pa_cells[as.character(pa_main$wdpaid)]
  if (length(main_cells) != nrow(pa_main) ||
      any(lengths(main_cells) != pa_main$n_cells) ||
      any(vapply(main_cells, anyNA, logical(1)))) {
    stop("The preferred sample does not map exactly to eligible PA cell lists.")
  }
  pad <- NULL
  invisible(gc())

  pa_cell_n <- lengths(main_cells)
  all_cells <- unlist(main_cells, use.names = FALSE)
  pa_row <- rep.int(seq_len(nrow(pa_main)), pa_cell_n)
  project_grid <- ghsl_grid()
  pa_xy <- xyFromCell(project_grid, all_cells)
  if (anyNA(pa_xy) || anyNA(cellFromXY(hotspot_raster, pa_xy))) {
    stop("At least one eligible PA cell falls outside the hotspot-raster extent.")
  }
  hotspot_id <- terra::extract(hotspot_raster, pa_xy)[[1L]]
  hotspot_id <- as.integer(hotspot_id)
  if (any(!is.na(hotspot_id) &
          !hotspot_id %in% hotspot_lookup$hotspot_id)) {
    stop("The hotspot raster returned an ID absent from the polygon lookup.")
  }

  cell_membership <- data.frame(
    pa_uid = pa_main$pa_uid[pa_row],
    hotspot_id = hotspot_id)
  membership <- cell_membership %>%
    filter(!is.na(hotspot_id)) %>%
    count(pa_uid, hotspot_id, name = "n_hotspot_cells") %>%
    left_join(pa_main, by = "pa_uid") %>%
    left_join(hotspot_lookup, by = "hotspot_id")
  membership_count <- membership %>%
    count(pa_uid, name = "n_hotspots_pa")
  membership <- membership %>%
    left_join(membership_count, by = "pa_uid") %>%
    mutate(overlap_share = n_hotspot_cells / n_cells) %>%
    arrange(hotspot_id, pa_uid)

  if (nrow(membership) == 0L ||
      anyNA(membership[c("pa_uid", "pair_id", "hotspot_id", "hotspot_name",
                         "n_hotspot_cells", "n_cells", "n_hotspots_pa",
                         "overlap_share", "gid_0", "stratum_id")]) ||
      anyDuplicated(membership[c("pa_uid", "hotspot_id")]) ||
      any(membership$n_hotspot_cells <= 0L) ||
      any(membership$n_hotspot_cells > membership$n_cells) ||
      any(membership$overlap_share <= 0 | membership$overlap_share > 1)) {
    stop("The PA-hotspot membership table violates its key or share contract.")
  }
  share_sum <- membership %>%
    group_by(pa_uid) %>%
    summarise(share = sum(overlap_share), .groups = "drop")
  if (any(share_sum$share > 1 + 100 * .Machine$double.eps)) {
    stop("A PA's rasterized hotspot shares sum to more than one.")
  }

  cat(sprintf(
    paste0("  %s PA-hotspot memberships from %s unique PAs; ",
           "%s PAs intersect multiple hotspots\n"),
    fmt_n(nrow(membership)), fmt_n(n_distinct(membership$pa_uid)),
    fmt_n(sum(membership_count$n_hotspots_pa > 1L))))
  cat(sprintf("  %s of 36 hotspots contain at least one main-sample PA\n",
              fmt_n(n_distinct(membership$hotspot_id))))

  rm(main_cells, all_cells, pa_row, pa_xy, hotspot_id, cell_membership,
     share_sum, project_grid)
  invisible(gc())
}

#################################
### ecosystem groups ############
#################################
{
  cat("\n=== Hotspots pooled by ecosystem type ===\n")
  hotspot_groups <- bind_rows(lapply(sort(unique(membership$hotspot_id)), function(h) {
    tb  <- sort(table(membership$biome_raster[membership$hotspot_id == h]),
                decreasing = TRUE)
    top <- names(tb)[tb == max(tb)]
    if (length(top) != 1L) stop("Tie for the most common biome in hotspot ", h, ".")
    if (!top %in% names(BIOME_GROUP)) {
      stop("Hotspot ", h, " has most common biome ", top, ", which has no ecosystem group.")
    }
    data.frame(
      hotspot_id = h, ecosystem_group = unname(BIOME_GROUP[top]),
      most_common_biome = as.integer(top),
      most_common_biome_name = unname(BIOME_NAME[top]),
      share_most_common_biome = as.numeric(max(tb)) / sum(tb),
      pa_by_biome = paste(sprintf("%s:%d", names(tb), as.integer(tb)), collapse = " "),
      stringsAsFactors = FALSE)
  }))

  # PA -> one group: the group holding most of the PA's cells inside hotspots.
  # An exact tie goes to the group of the hotspot with the lower id. PAs that
  # touch no hotspot form the sixth group.
  membership$ecosystem_group <- hotspot_groups$ecosystem_group[
    match(membership$hotspot_id, hotspot_groups$hotspot_id)]
  pa_group <- membership %>%
    group_by(pa_uid, ecosystem_group) %>%
    summarise(n_group_cells = sum(n_hotspot_cells), first_id = min(hotspot_id),
              .groups = "drop") %>%
    group_by(pa_uid) %>%
    mutate(n_groups_pa = n(),
           tie = sum(n_group_cells == max(n_group_cells)) > 1L) %>%
    arrange(desc(n_group_cells), first_id, .by_group = TRUE) %>%
    slice(1L) %>%
    ungroup()
  pa_main$ecosystem_category <- OUTSIDE_LABEL
  pa_main$ecosystem_category[match(pa_group$pa_uid, pa_main$pa_uid)] <-
    pa_group$ecosystem_group
  in_hotspot <- pa_main$pa_uid %in% membership$pa_uid
  if (anyNA(pa_main$ecosystem_category) ||
      !all(pa_main$ecosystem_category %in% c(ECOSYSTEM_GROUPS, OUTSIDE_LABEL)) ||
      any((pa_main$ecosystem_category == OUTSIDE_LABEL) == in_hotspot)) {
    stop("The ecosystem groups and the PAs outside hotspots do not partition the main sample.")
  }
  cat(sprintf(paste0("  %s PAs in hotspots, %s outside; %s touch hotspots of two groups ",
                     "and go to the larger share (%s exact ties)\n"),
              fmt_n(sum(in_hotspot)), fmt_n(sum(!in_hotspot)),
              fmt_n(sum(pa_group$n_groups_pa > 1L)), fmt_n(sum(pa_group$tie))))
  rm(pa_group, in_hotspot)
}

#################################
### hotspot gap regressions ######
#################################
{
  cat("\n=== Hotspot-specific summed-gap effects ===\n")
  t2 <- proc.time()

  support_values <- function(d) {
    if (!nrow(d)) {
      return(list(
        n_pa_main = 0L, n_countries_main = 0L, n_strata_main = 0L,
        n_multi_hotspot_pa = 0L, n_pa_cells = 0,
        n_hotspot_cells = 0, overlap_share_min = NA_real_,
        overlap_share_median = NA_real_, overlap_share_max = NA_real_))
    }
    list(
      n_pa_main = nrow(d),
      n_countries_main = n_distinct(d$gid_0),
      n_strata_main = n_distinct(d$stratum_id),
      n_multi_hotspot_pa = sum(d$n_hotspots_pa > 1L),
      n_pa_cells = sum(d$n_cells),
      n_hotspot_cells = sum(d$n_hotspot_cells),
      overlap_share_min = min(d$overlap_share),
      overlap_share_median = stats::median(d$overlap_share),
      overlap_share_max = max(d$overlap_share))
  }

  hotspot_one <- function(hotspot_id) {
    lookup <- hotspot_lookup[
      hotspot_lookup$hotspot_id == hotspot_id, , drop = FALSE]
    d <- membership[membership$hotspot_id == hotspot_id, , drop = FALSE]
    support <- support_values(d)
    common <- list(
      hotspot_id = as.integer(hotspot_id),
      hotspot_name = lookup$hotspot_name,
      minimum_pa_support = MIN_N_PA_GROUP,
      minimum_stratum_support = MIN_N_STRATA_GROUP,
      maximum_pre_fit_nrmse = MAX_NRMSE,
      fit_run_id = FIT_RUN_ID,
      sample = SAMPLE_LABEL,
      scm_spec = SPEC_LABEL,
      pair_spec = PAIR_LABEL,
      outcome = "raw annual observed-minus-augmented-synthetic settlement-growth gap",
      unit = "percent of the hotspot's summed post-designation augmented-synthetic outcome",
      raw_unit = "m2, summed over the hotspot's post-designation PA-years",
      normalization = paste0(
        "100 * summed post-designation gap / summed post-designation ",
        "augmented-synthetic settlement growth"),
      specification = "pascm_summed_gap(); no regression",
      estimand = "summed post-designation gap as a share of the summed counterfactual",
      uncertainty = paste0(
        "matching-stratum block bootstrap (", BOOT, " replicates, seed ", SEED,
        ") of the ratio; symmetric normal 95% CI; stratum is country x biome ",
        "with large-country administrative subdivision; fitted SCM weights ",
        "treated as fixed"),
      membership_rule = paste0(
        "full PA membership in every hotspot intersected by at least one ",
        "eligible PA cell; no overlap-share weighting"),
      includes_wsf_2013_2015 = 1L)

    if (!nrow(d)) {
      return(as.data.frame(c(common, list(
        estimate = NA_real_, std_error = NA_real_, statistic = NA_real_,
        p_value = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
        estimate_raw_m2 = NA_real_, std_error_raw_m2 = NA_real_,
        ci_low_raw_m2 = NA_real_, ci_high_raw_m2 = NA_real_,
        counterfactual_post_total_m2 = NA_real_,
        pre_designation_share_pct = NA_real_,
        mean_pre_gap = NA_real_, mean_post_gap = NA_real_,
        category = "Not assessed", significance_level = NA_character_,
        normalization_available = FALSE,
        normalization_status = "not normalized: no main-sample PA",
        inference_available = FALSE, map_estimation_available = FALSE,
        figure5_assessed = FALSE,
        assessment_reason = "No PA in the good-pre-treatment-fit sample",
        n_obs = 0L, n_pre_obs = 0L,
        n_post_obs = 0L, n_pa_estimation = 0L,
        n_strata_estimation = 0L, few_strata = NA), support),
        stringsAsFactors = FALSE))
    }

    pairs <- d$pair_id
    g <- main[main$pair_id %in% pairs, , drop = FALSE]
    g_syn <- main_syn[main_syn$pair_id %in% pairs, , drop = FALSE]
    n_pa_i <- length(unique(g$pair_id))
    n_strata_i <- length(unique(g$stratum_id))
    if (n_pa_i != nrow(d) || nrow(g) != n_pa_i * n_year ||
        nrow(g_syn) != nrow(g) ||
        !setequal(unique(g$treat_post), c(0L, 1L))) {
      stop(lookup$hotspot_name,
           " is not rectangular or lacks pre/post observations.")
    }
    cat(sprintf("  %-40s %5s PAs | %4s strata\n",
                lookup$hotspot_name, fmt_n(n_pa_i), fmt_n(n_strata_i)))

    inference_available <- n_strata_i >= MIN_N_STRATA_GROUP
    sg <- pascm_summed_gap(g$gap_ascm, g$y - g$gap_ascm, g$k >= 0L,
                           g$stratum_id, boot = BOOT, z = Z_95)
    mean_pre  <- mean(g$gap_ascm[g$treat_post == 0L])
    mean_post <- mean(g$gap_ascm[g$treat_post == 1L])
    normalization_available <- is.finite(sg$cf_total_m2) && sg$cf_total_m2 > 0
    estimate  <- if (normalization_available) sg$share_pct else NA_real_
    std_error <- if (normalization_available && inference_available) {
      sg$share_se_pct
    } else {
      NA_real_
    }
    statistic <- estimate / std_error
    p_value <- 2 * pnorm(-abs(statistic))
    ci_low <- estimate - Z_95 * std_error
    ci_high <- estimate + Z_95 * std_error
    figure5_assessed <- n_pa_i >= MIN_N_PA_GROUP &&
      inference_available && normalization_available
    significance_level <- if (!figure5_assessed) {
      NA_character_
    } else if (p_value < 0.05) {
      "p < 0.05"
    } else if (p_value < 0.10) {
      "p < 0.10"
    } else {
      "p >= 0.10"
    }
    category <- if (!figure5_assessed) {
      "Not assessed"
    } else if (p_value < 0.05 && estimate < 0) {
      "Decrease"
    } else if (p_value < 0.05 && estimate > 0) {
      "Increase"
    } else {
      "Inconclusive"
    }

    as.data.frame(c(common, list(
      estimate = estimate,
      std_error = std_error,
      statistic = statistic,
      p_value = p_value,
      ci_low = ci_low,
      ci_high = ci_high,
      estimate_raw_m2 = sg$total_m2,
      std_error_raw_m2 = if (inference_available) sg$total_se_m2 else NA_real_,
      ci_low_raw_m2 = if (inference_available) sg$total_ci_low_m2 else NA_real_,
      ci_high_raw_m2 = if (inference_available) sg$total_ci_high_m2 else NA_real_,
      counterfactual_post_total_m2 = sg$cf_total_m2,
      pre_designation_share_pct = sg$pre_share_pct,
      mean_pre_gap = mean_pre,
      mean_post_gap = mean_post,
      category = category,
      significance_level = significance_level,
      normalization_available = normalization_available,
      normalization_status = if (normalization_available) {
        "positive summed post-designation augmented-synthetic outcome"
      } else {
        "not normalized: non-positive summed post-designation augmented-synthetic outcome"
      },
      inference_available = inference_available,
      map_estimation_available = normalization_available,
      figure5_assessed = figure5_assessed,
      assessment_reason = if (figure5_assessed) {
        "Estimated with Figure 5 support, normalization, and bootstrap inference"
      } else if (n_pa_i < MIN_N_PA_GROUP) {
        paste0("Map point estimate available; Figure 5 requires at least ",
               MIN_N_PA_GROUP, " PAs")
      } else if (!inference_available) {
        paste0("Map point estimate available; Figure 5 requires at least ",
               MIN_N_STRATA_GROUP, " matching strata")
      } else {
        "Summed gap retained; percentage normalization unavailable"
      },
      n_obs = nrow(g),
      n_pre_obs = sum(g$treat_post == 0L),
      n_post_obs = sum(g$treat_post == 1L),
      n_pa_estimation = n_pa_i,
      n_strata_estimation = n_strata_i,
      few_strata = n_strata_i < 30L), support),
      stringsAsFactors = FALSE)
  }

  set.seed(SEED)
  hotspot_result <- bind_rows(lapply(
    hotspot_lookup$hotspot_id, hotspot_one)) %>%
    select(
      hotspot_id, hotspot_name, estimate, std_error, statistic, p_value,
      ci_low, ci_high, estimate_raw_m2, std_error_raw_m2,
      ci_low_raw_m2, ci_high_raw_m2, counterfactual_post_total_m2,
      pre_designation_share_pct,
      mean_pre_gap, mean_post_gap, category, significance_level,
      normalization_available, normalization_status, inference_available,
      map_estimation_available, figure5_assessed, assessment_reason,
      n_obs, n_pre_obs, n_post_obs, n_pa_main,
      n_pa_estimation, n_countries_main, n_strata_main,
      n_strata_estimation, few_strata, n_multi_hotspot_pa, n_pa_cells,
      n_hotspot_cells, overlap_share_min, overlap_share_median,
      overlap_share_max, minimum_pa_support, minimum_stratum_support,
      maximum_pre_fit_nrmse,
      fit_run_id, sample, outcome, unit, raw_unit, normalization,
      specification, estimand, uncertainty, scm_spec, pair_spec,
      membership_rule, includes_wsf_2013_2015) %>%
    arrange(hotspot_id)

  # The PAs outside hotspots and the five ecosystem groups, on the same estimand.
  # They follow the single hotspots on the same random-number stream, so the
  # hotspot estimates above do not depend on them.
  group_one <- function(label) {
    p <- pa_main[pa_main$ecosystem_category == label, , drop = FALSE]
    g <- main[main$pair_id %in% p$pair_id, , drop = FALSE]
    if (nrow(p) < MIN_N_PA_GROUP ||
        length(unique(p$stratum_id)) < MIN_N_STRATA_GROUP ||
        nrow(g) != nrow(p) * n_year) {
      stop(label, " lacks PA or stratum support or is not rectangular.")
    }
    sg <- pascm_summed_gap(g$gap_ascm, g$y - g$gap_ascm, g$k >= 0L,
                           g$stratum_id, boot = BOOT, z = Z_95)
    if (!is.finite(sg$cf_total_m2) || sg$cf_total_m2 <= 0 ||
        !is.finite(sg$share_se_pct) || sg$share_se_pct <= 0) {
      stop(label, " has no positive counterfactual total or no standard error.")
    }
    data.frame(
      group = label,
      estimate = sg$share_pct, std_error = sg$share_se_pct,
      statistic = sg$share_pct / sg$share_se_pct,
      p_value = 2 * pnorm(-abs(sg$share_pct / sg$share_se_pct)),
      ci_low = sg$share_pct - Z_95 * sg$share_se_pct,
      ci_high = sg$share_pct + Z_95 * sg$share_se_pct,
      estimate_raw_m2 = sg$total_m2, std_error_raw_m2 = sg$total_se_m2,
      counterfactual_post_total_m2 = sg$cf_total_m2,
      pre_designation_share_pct = sg$pre_share_pct,
      n_pa = nrow(p), n_countries = n_distinct(p$gid_0),
      n_strata = n_distinct(p$stratum_id),
      stringsAsFactors = FALSE)
  }
  outside_result <- group_one(OUTSIDE_LABEL)
  group_result <- bind_rows(lapply(ECOSYSTEM_GROUPS, group_one))

  # The assessed hotspots are many, so their significance is judged on
  # p-values adjusted for their number (Benjamini-Hochberg). The unadjusted
  # p-value and the normal interval stay in the ledger; the significance level
  # of Figure 5 and the Decrease / Increase categories follow the adjusted one.
  # The PAs outside hotspots are drawn in the same plot and belong to the family.
  as_ <- hotspot_result$figure5_assessed
  p_family <- stats::p.adjust(
    c(hotspot_result$p_value[as_], outside_result$p_value), method = "BH")
  hotspot_result$p_value_bh <- NA_real_
  hotspot_result$p_value_bh[as_] <- p_family[seq_len(sum(as_))]
  outside_result$p_value_bh_hotspot_plot <- p_family[length(p_family)]
  hotspot_result$n_hotspots_adjusted <- sum(as_)
  hotspot_result$n_comparisons_adjusted <- length(p_family)
  pb <- hotspot_result$p_value_bh
  hotspot_result$significance_level <- ifelse(
    !as_, NA_character_, ifelse(pb < 0.05, "p < 0.05", ifelse(pb < 0.10, "p < 0.10", "p >= 0.10")))
  hotspot_result$category <- ifelse(
    !as_, "Not assessed",
    ifelse(pb < 0.05 & hotspot_result$estimate < 0, "Decrease",
           ifelse(pb < 0.05 & hotspot_result$estimate > 0, "Increase", "Inconclusive")))
  hotspot_result$significance_basis <- paste0(
    "Benjamini-Hochberg adjustment over the assessed hotspots and the ",
    "protected areas outside hotspots")
  # Intervals adjusted the same way (Benjamini and Yekutieli 2005): level
  # 1 - R q / m, with m assessed hotspots and R of them significant after the
  # adjustment at q = 0.05. They exclude zero for exactly those R hotspots.
  n_sig <- sum(p_family < 0.05)
  adj_level <- 1 - max(n_sig, 1L) * 0.05 / length(p_family)
  z_adj <- stats::qnorm(1 - (1 - adj_level) / 2)
  outside_result$ci_low_adjusted_hotspot_plot <-
    outside_result$estimate - z_adj * outside_result$std_error
  outside_result$ci_high_adjusted_hotspot_plot <-
    outside_result$estimate + z_adj * outside_result$std_error
  hotspot_result$ci_low_adjusted <- NA_real_
  hotspot_result$ci_high_adjusted <- NA_real_
  hotspot_result$ci_low_adjusted[as_] <- hotspot_result$estimate[as_] - z_adj * hotspot_result$std_error[as_]
  hotspot_result$ci_high_adjusted[as_] <- hotspot_result$estimate[as_] + z_adj * hotspot_result$std_error[as_]
  hotspot_result$adjusted_ci_level <- adj_level
  excl <- hotspot_result$ci_low_adjusted[as_] > 0 | hotspot_result$ci_high_adjusted[as_] < 0
  if (!identical(excl, pb[as_] < 0.05)) {
    stop("The adjusted hotspot intervals and the adjusted p-values disagree.")
  }
  cat(sprintf("  adjusted hotspot intervals: level %.4f (z = %.3f); %d of %d significant after adjustment\n",
              adj_level, z_adj, n_sig, length(p_family)))
  rm(as_, pb, excl, p_family)

  # Ecosystem group of each hotspot, on the canonical ledger.
  group_i <- match(hotspot_result$hotspot_id, hotspot_groups$hotspot_id)
  for (v in c("ecosystem_group", "most_common_biome", "most_common_biome_name",
              "share_most_common_biome", "pa_by_biome")) {
    hotspot_result[[v]] <- hotspot_groups[[v]][group_i]
  }
  if (any(is.na(group_i) != (hotspot_result$n_pa_main == 0L))) {
    stop("A hotspot with main-sample PAs has no ecosystem group.")
  }

  # Ledger of the six groups: the five ecosystem groups and the PAs outside
  # hotspots, adjusted as one family (the hotspot panel of the main-text figure).
  groups_out <- bind_rows(group_result, outside_result)
  groups_out <- cbind(
    groups_out,
    pascm_bh_family(groups_out$estimate, groups_out$std_error, groups_out$p_value))
  groups_out$n_hotspots <- as.integer(table(factor(
    hotspot_groups$ecosystem_group, levels = groups_out$group)))
  groups_out$group_rule <- paste0(
    "hotspot assigned to the group of the most common WWF biome among its ",
    "main-sample PAs; a PA touching two groups belongs to the group holding ",
    "more of its cells; PAs touching no hotspot form the last group")
  groups_out$uncertainty <- paste0(
    "matching-stratum block bootstrap (", BOOT, " replicates, seed ", SEED,
    ") of the ratio; symmetric normal 95% CI; fitted SCM weights treated as fixed")
  groups_out$fit_run_id <- FIT_RUN_ID
  groups_out$sample <- SAMPLE_LABEL
  if (nrow(groups_out) != 6L || sum(groups_out$n_pa) != nrow(pa_main) ||
      sum(groups_out$n_hotspots) != nrow(hotspot_groups)) {
    stop("The six ecosystem groups do not cover the main sample and its hotspots.")
  }

  represented <- hotspot_result$n_pa_main > 0L
  map_available <- hotspot_result$map_estimation_available
  assessed <- hotspot_result$figure5_assessed
  expected_assessed <- hotspot_result$n_pa_main >= MIN_N_PA_GROUP &
    hotspot_result$n_strata_main >= MIN_N_STRATA_GROUP &
    hotspot_result$normalization_available
  numeric_fields <- c(
    "estimate", "std_error", "statistic", "p_value", "ci_low", "ci_high",
    "estimate_raw_m2", "std_error_raw_m2", "ci_low_raw_m2",
    "ci_high_raw_m2", "counterfactual_post_total_m2",
    "mean_pre_gap", "mean_post_gap")
  if (nrow(hotspot_result) != 36L ||
      !identical(hotspot_result$hotspot_id, hotspot_lookup$hotspot_id) ||
      !identical(hotspot_result$hotspot_name, hotspot_lookup$hotspot_name) ||
      anyDuplicated(hotspot_result$hotspot_id) ||
      any(!hotspot_result$category %in% CATEGORY_LEVELS) ||
      anyNA(hotspot_result$category) ||
      !identical(assessed, expected_assessed) ||
      !identical(map_available,
                 represented & hotspot_result$normalization_available) ||
      any(!is.finite(unlist(hotspot_result[assessed, numeric_fields]))) ||
      any(hotspot_result$std_error[assessed] <= 0) ||
      any(hotspot_result$p_value[assessed] < 0 |
          hotspot_result$p_value[assessed] > 1) ||
      any(abs((hotspot_result$estimate[assessed] -
               hotspot_result$ci_low[assessed]) -
              (hotspot_result$ci_high[assessed] -
               hotspot_result$estimate[assessed])) > 1e-8) ||
      any(hotspot_result$n_pa_estimation[assessed] !=
          hotspot_result$n_pa_main[assessed]) ||
      any(hotspot_result$n_pa_estimation[represented] !=
          hotspot_result$n_pa_main[represented]) ||
      any(hotspot_result$n_pa_estimation[!represented] != 0L) ||
      any(!is.finite(hotspot_result$estimate[map_available])) ||
      any(!is.na(hotspot_result$estimate[!map_available])) ||
      any(hotspot_result$category[!assessed] != "Not assessed")) {
    stop("The canonical hotspot results violate their estimate or support contract.")
  }
  zero_in_interval <- hotspot_result$ci_low[assessed] <= 0 &
    hotspot_result$ci_high[assessed] >= 0
  if (!identical(zero_in_interval,
                 hotspot_result$p_value[assessed] >= 0.05)) {
    stop("The normal intervals and two-sided classifications disagree.")
  }

  atomic_write_csv(hotspot_result, paths$pascmg_hotspot)
  rm(hotspot_result)
  hotspot_result <- read.csv(
    paths$pascmg_hotspot, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(hotspot_result) != 36L ||
      !identical(as.integer(hotspot_result$hotspot_id),
                 hotspot_lookup$hotspot_id) ||
      !identical(as.character(hotspot_result$hotspot_name),
                 hotspot_lookup$hotspot_name)) {
    stop("The canonical hotspot CSV failed its post-write identity check.")
  }

  atomic_write_csv(groups_out, paths$pascmg_hotspot_groups)
  cat(sprintf("  Wrote %s (%d groups, %s PAs)\n", paths$pascmg_hotspot_groups,
              nrow(groups_out), fmt_n(sum(groups_out$n_pa))))
  for (i in seq_len(nrow(groups_out))) {
    cat(sprintf("    %-36s %6s PAs | %7.2f%% (se %5.2f), adjusted p %.3f\n",
                groups_out$group[i], fmt_n(groups_out$n_pa[i]), groups_out$estimate[i],
                groups_out$std_error[i], groups_out$p_value_bh[i]))
  }

  # Table fragment: which hotspots form each group.
  int <- function(x) formatC(x, format = "d", big.mark = ",")
  group_rows <- vapply(ECOSYSTEM_GROUPS, function(gr) {
    h <- hotspot_result[!is.na(hotspot_result$ecosystem_group) &
                          hotspot_result$ecosystem_group == gr, ]
    h <- h[order(-h$n_pa_main), ]
    # the group name sits in a paragraph column of the manuscript table: set it ragged
    sprintf("\\raggedright %s & %s & %s \\\\", gr, int(groups_out$n_pa[groups_out$group == gr]),
            paste(sprintf("%s (%s)", h$hotspot_name, int(h$n_pa_main)), collapse = ", "))
  }, character(1))
  writeLines(c(
    paste0("{\\shortstack{(1)\\\\Ecosystem group}} & {\\shortstack{(2)\\\\Protected\\\\areas}}",
           " & {\\shortstack{(3)\\\\Hotspots (protected areas)}} \\\\"),
    "\\midrule", group_rows,
    sprintf("\\raggedright %s & %s & Protected areas that touch no hotspot", OUTSIDE_LABEL,
            int(groups_out$n_pa[groups_out$group == OUTSIDE_LABEL]))),
    paths$pascmg_hotspot_groups_tab)
  cat(sprintf("  Wrote %s\n", paths$pascmg_hotspot_groups_tab))

  cat("  Canonical category counts:\n")
  print(table(factor(hotspot_result$category, levels = CATEGORY_LEVELS)))
  cat(sprintf("  Wrote %s (%s hotspot rows; %s)\n",
              paths$pascmg_hotspot, fmt_n(nrow(hotspot_result)),
              elapsed_min(t2)))
}

#################################
### shared display contract #####
#################################
{
  save_atomic_plot <- function(plot, output_path, width, height,
                               device, minimum_bytes) {
    ext <- tools::file_ext(output_path)
    temporary_path <- tempfile(
      pattern = paste0(".", basename(output_path), "."),
      tmpdir = dirname(output_path), fileext = paste0(".", ext))
    on.exit(unlink(temporary_path), add = TRUE)
    ggsave(
      temporary_path, plot, width = width, height = height, units = "cm",
      device = device, dpi = if (identical(ext, "png")) 600 else 300,
      bg = "white")
    if (!file.exists(temporary_path) ||
        file.size(temporary_path) < minimum_bytes) {
      stop("The candidate figure is missing or implausibly small: ",
           output_path)
    }
    atomic_rename(temporary_path, output_path)
  }
}

#################################
### Figure 5: coefficient plot ##
#################################
{
  cat("\n=== Figure 5: hotspot coefficients ===\n")
  forest_data <- hotspot_result[
    hotspot_result$figure5_assessed, , drop = FALSE]
  forest_data <- forest_data[order(forest_data$estimate), , drop = FALSE]
  forest_data$axis_label <- sprintf(
    "%s  (%s PAs)", forest_data$hotspot_name,
    format(forest_data$n_pa_main, big.mark = ",", scientific = FALSE,
           trim = TRUE))
  forest_data$axis_label <- factor(
    forest_data$axis_label, levels = rev(forest_data$axis_label))
  forest_data$significance_level <- factor(
    forest_data$significance_level, levels = SIGNIFICANCE_LEVELS)

  if (nrow(forest_data) == 0L ||
      any(!is.finite(forest_data$estimate)) ||
      any(!is.finite(forest_data$ci_low)) ||
      any(!is.finite(forest_data$ci_high))) {
    stop("Figure 5 has no complete assessed hotspot results to plot.")
  }

  # The PAs outside hotspots close the plot, below a separating line.
  plot_cols <- c("estimate", "ci_low", "ci_high", "ci_low_adjusted", "ci_high_adjusted")
  outside_plot <- outside_result
  outside_plot$ci_low_adjusted <- outside_plot$ci_low_adjusted_hotspot_plot
  outside_plot$ci_high_adjusted <- outside_plot$ci_high_adjusted_hotspot_plot
  plot_data <- rbind(
    cbind(label = as.character(forest_data$axis_label), forest_data[plot_cols]),
    cbind(label = sprintf("%s  (%s PAs)", OUTSIDE_LABEL,
                          format(outside_plot$n_pa, big.mark = ",", trim = TRUE)),
          outside_plot[plot_cols]))
  plot_data$axis_label <- factor(plot_data$label, levels = rev(plot_data$label))
  if (any(!is.finite(unlist(plot_data[plot_cols])))) {
    stop("The hotspot coefficient plot has an incomplete row.")
  }

  forest_plot <- ggplot(
    plot_data, aes(x = estimate, y = axis_label)) +
    geom_hline(yintercept = 1.5, colour = "grey78", linewidth = 0.35) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45",
               linewidth = 0.45) +
    # thin: interval adjusted for the number of hotspots; thick: 95% interval
    # Significance is read off the two intervals; points carry no shading.
    geom_segment(
      aes(x = ci_low_adjusted, xend = ci_high_adjusted, yend = axis_label,
          linewidth = "Adjusted for multiple comparisons", colour = "Adjusted for multiple comparisons")) +
    geom_segment(
      aes(x = ci_low, xend = ci_high, yend = axis_label,
          linewidth = "95% confidence interval", colour = "95% confidence interval")) +
    geom_point(fill = "black", colour = "black", size = 2.3, shape = 21L) +
    scale_linewidth_manual(values = c("95% confidence interval" = 0.85, "Adjusted for multiple comparisons" = 0.3)) +
    scale_colour_manual(values = c("95% confidence interval" = "grey20", "Adjusted for multiple comparisons" = "grey50")) +
    scale_x_continuous(
      labels = function(x) paste0(
        format(x, big.mark = ",", scientific = FALSE, trim = TRUE), "%"),
      expand = expansion(mult = c(0.05, 0.04))) +
    labs(
      x = "Change in settlement growth after designation (%)",
      y = NULL,
      linewidth = NULL, colour = NULL) +
    guides(
      linewidth = guide_legend(direction = "horizontal"),
      colour = guide_legend(direction = "horizontal")) +
    theme_minimal(base_size = 9.5) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.35),
      axis.text.y = element_text(size = 7.2, colour = "black", hjust = 1),
      axis.text.x = element_text(colour = "black"),
      axis.title.x = element_text(margin = margin(t = 8)),
      legend.position = "bottom",
      legend.justification = "center",
      legend.box.just = "center",
      legend.title = element_text(size = 8.5),
      legend.text = element_text(size = 8.5),
      legend.margin = margin(0, 0, 2, 0),
      plot.margin = margin(5.5, 8, 5.5, 5.5))

  save_atomic_plot(
    forest_plot, paths$pascmg_hotspot_fig,
    width = FIG_WIDTH_CM, height = 15.5,
    device = FIG_DEVICE, minimum_bytes = 10000)
  cat(sprintf("  Wrote %s (%s assessed hotspots and the PAs outside hotspots)\n",
              paths$pascmg_hotspot_fig, fmt_n(nrow(forest_data))))
}

#################################
### Figure 6: same-result map ###
#################################
{
  cat("\n=== Figure 6: map of the same hotspot results ===\n")
  map_i <- match(
    hotspot_lookup$hotspot_id, as.integer(hotspot_result$hotspot_id))
  if (anyNA(map_i)) {
    stop("A canonical hotspot polygon has no results row.")
  }
  map_result_fields <- setdiff(names(hotspot_result),
                               c("hotspot_id", "hotspot_name"))
  hotspot_map <- hotspot_sf
  hotspot_map$hotspot_id <- hotspot_lookup$hotspot_id
  hotspot_map$hotspot_name <- hotspot_lookup$hotspot_name
  for (v in map_result_fields) {
    hotspot_map[[v]] <- hotspot_result[[v]][map_i]
  }

  # The map may not recompute an estimate from the canonical hotspot ledger.
  map_contract <- st_drop_geometry(hotspot_map)[
    order(hotspot_map$hotspot_id),
    c("hotspot_id", "hotspot_name", "estimate", "map_estimation_available",
      "figure5_assessed")]
  result_contract <- hotspot_result[
    order(hotspot_result$hotspot_id),
    c("hotspot_id", "hotspot_name", "estimate", "map_estimation_available",
      "figure5_assessed")]
  same_estimate <- (is.na(map_contract$estimate) &
                    is.na(result_contract$estimate)) |
    (!is.na(map_contract$estimate) & !is.na(result_contract$estimate) &
       map_contract$estimate == result_contract$estimate)
  if (!identical(as.integer(map_contract$hotspot_id),
                 as.integer(result_contract$hotspot_id)) ||
      !identical(as.character(map_contract$hotspot_name),
                 as.character(result_contract$hotspot_name)) ||
      !all(same_estimate) ||
      !identical(map_contract$map_estimation_available,
                 result_contract$map_estimation_available) ||
      !identical(map_contract$figure5_assessed,
                 result_contract$figure5_assessed)) {
    stop("Figure 5 and Figure 6 do not share the canonical result contract.")
  }
  assessed_ids <- as.integer(hotspot_result$hotspot_id[
    hotspot_result$figure5_assessed])
  forest_ids <- as.integer(forest_data$hotspot_id)
  if (!setequal(assessed_ids, forest_ids)) {
    stop("Figure 5 and the map ledger disagree on assessed hotspot IDs.")
  }

  world <- st_read(
    paths$country_vec, layer = "pathreat.data.countries", quiet = TRUE)
  if (!inherits(world, "sf") || nrow(world) == 0L || is.na(st_crs(world))) {
    stop("The project country boundary did not return a valid sf layer.")
  }
  hotspot_map <- st_wrap_dateline(
    st_make_valid(hotspot_map),
    options = c("WRAPDATELINE=YES", "DATELINEOFFSET=180"))
  hotspot_map <- st_transform(hotspot_map, st_crs(world))
  if (any(st_is_empty(hotspot_map)) || st_crs(hotspot_map) != st_crs(world)) {
    stop("Hotspot polygons failed transformation to the project map CRS.")
  }
  hotspot_mapped <- hotspot_map[is.finite(hotspot_map$estimate), ]
  if (nrow(hotspot_mapped) != sum(hotspot_result$map_estimation_available)) {
    stop("The hotspot map does not contain every available point estimate.")
  }
  map_breaks <- c(-MAP_LIMIT_PCT, -MAP_LIMIT_PCT / 2, 0,
                  MAP_LIMIT_PCT / 2, MAP_LIMIT_PCT)
  map_labels <- c(
    paste0("\u2264 -", MAP_LIMIT_PCT, "%"),
    paste0("-", MAP_LIMIT_PCT / 2, "%"),
    "0%",
    paste0(MAP_LIMIT_PCT / 2, "%"),
    paste0("\u2265 ", MAP_LIMIT_PCT, "%"))

  map_plot <- ggplot() +
    geom_sf(
      data = world, fill = "#D9D9D9", color = "white", linewidth = 0.08) +
    geom_sf(
      data = hotspot_mapped, aes(fill = estimate),
      color = "white", linewidth = 0.08) +
    scale_fill_gradient2(
      low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0,
      limits = c(-MAP_LIMIT_PCT, MAP_LIMIT_PCT), oob = scales::squish,
      breaks = map_breaks, labels = map_labels,
      name = "Change in settlement growth\nafter designation (%)") +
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

  save_atomic_plot(
    map_plot, paths$pascmg_hotspot_map,
    width = FIG_WIDTH_CM, height = 9.5,
    device = "png", minimum_bytes = 30000)
  cat(sprintf("  Wrote %s (%s mapped of %s hotspot polygons)\n",
              paths$pascmg_hotspot_map, fmt_n(nrow(hotspot_mapped)),
              fmt_n(nrow(hotspot_map))))
}

cat(sprintf(
  "\n=== Shared hotspot analysis for Figures 5 and 6 complete (%s) ===\n",
  elapsed_min(t_start)))
