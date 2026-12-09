##############################################################
### paurban.data.pascm.pseudopanel.settlement.growth.R #######
### PA / SYNTHETIC-CONTROL PAIR PANEL: settlement flow #######
##############################################################
#
# Purpose: Rebuild what the synthetic-control estimator threw away: a TWO-ARM
#          PAIR PANEL carrying each protected area beside its own fitted
#          synthetic control, so the SCM output can be read by a conventional
#          panel estimator, split on a PA attribute, or clustered on one.
#
#          THE GAP DATABASE IS A POST-ESTIMATION ARTIFACT AND HAS NO CONTROL
#          UNITS. paurban.analysis.papanel.scm.settlement.growth.R builds the
#          ~100-donor matrix as a local, collapses it into one synthetic path
#          through the QP, and returns only y - counterfactual; every row it
#          writes is a treated PA. This script inverts that: the counterfactual
#          is recovered as y - gap_ascm, which is exact rather than approximate
#          because the gap was formed by the same subtraction, and is VERIFIED
#          against the estimator's own cf_negative / cf_worst_neg columns.
#
#          ATTRIBUTES COME FROM THE PA AND RIDE ON BOTH ARMS. This includes the
#          canonical 17-field country interface. The synthetic control is the
#          PA's counterfactual, so gid_0, country fields, biome_raster and the
#          rest describe the PAIR. This also sidesteps the donor pool's own
#          heterogeneity -- donors are matched on stratum and area only, and
#          stratum-matched at the centre, so a donor need not carry a single
#          gid_0 or biome_raster at all.
#
#          THE PRE-TREATMENT MATCH STATISTICS RIDE ALONG TOO, inherited from the
#          enriched gap database, so every fitted-outcome consumer can reproduce
#          the credibility screen off this artifact alone. sd_pre and
#          rmspe_pre_ascm are properties of the fit and cannot be recomputed.
#
#          A data stage that reads results/, which inverts the usual pipeline
#          direction. That is inherent: the synthetic control is an estimated
#          object.
#
# Input:   data/store/paurban.data.papanel.parquet   (via load_papanel_sample())
#          results/paurban.analysis.papanel.scm.settlement.growth.gaps.fst
#          pathreat/data/store/pathreat.data.wdpa.union.poly.gpkg
#
# Output:  data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(sf)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  # Match the baseline-settled fitting population; reporting restrictions are
  # not baked into this data artifact.
  MIN_PA_CELLS <- NA_integer_
  MIN_DONORS   <- NA_integer_

  ACCESS_Q  <- NA_integer_
  ACCESS_NQ <- 3L

  YEAR_MIN <- NULL
  YEAR_END <- NULL

  REF <- -1L

  # PA attributes to pull off the panel beyond load_papanel_sample()'s own
  # base_cols. The canonical country interface is added to this request below.
  # n_donors and eff_donors are renamed on arrival -- the diagnostics carry
  # columns of those names meaning something else entirely.
  PA_ATTR <- c("wdpaid", "country_rast", "biome_raster", "iucn_class",
               "size", "size_class", "access", "n_strata", "n_countries",
               "share_in_home_stratum", "n_donors", "eff_donors")

  paths$pscmg_gaps <- file.path(
    paths$results_dir,
    "paurban.analysis.papanel.scm.settlement.growth.gaps.fst")
  paths$pascm_g <- file.path(
    paths$store_dir,
    "paurban.data.pascm.pseudopanel.settlement.growth.fst")
}

#################################
### sample and flow #############
#################################
{
  cat("=== PA / synthetic-control pair panel: settlement flow ===\n")
  t1 <- proc.time()

  # COPIED from paurban.analysis.papanel.scm.settlement.growth.R rather than
  # extracted into a shared helper. The gap database's correctness rests on this
  # block; putting it behind a function shared with this script would put this
  # script in its path for nothing.
  baseline <- papanel_settlement_growth_baseline_sample()
  fit_pa_ids <- baseline$pa_uid[baseline$baseline_settled]
  d <- load_papanel_sample(
    "settlement",
    year_min     = YEAR_MIN,
    year_end     = YEAR_END,
    min_pa_cells = MIN_PA_CELLS,
    min_donors   = MIN_DONORS,
    access_q     = ACCESS_Q,
    access_nq    = ACCESS_NQ,
    pa_ids       = fit_pa_ids,
    pa_ids_label = PA_SETTLEMENT_BASELINE_LABEL,
    ref          = REF,
    columns      = c(PA_ATTR, countryvar_interface_names)
  )
  RS <- attr(d, "restrictions")   # `[` drops attributes, so read it here

  d <- d[order(d$pa_uid, d$unit_id, d$year), ]

  # A fixed, strictly pre-treatment settlement-stock attribute used by the
  # downstream TWFE sensitivity. Capture it before differencing turns `y` into
  # the annual flow. One row per treated PA is required; pair_id is pa_uid.
  BASE_YEAR <- 2000L
  pa_base <- d[d$arm == 1L & d$year == BASE_YEAR,
               c("pa_uid", "pa_year_designated", "y")]
  names(pa_base)[names(pa_base) == "y"] <- "settlement_2000"
  if (anyDuplicated(pa_base$pa_uid) ||
      length(unique(d$pa_uid[d$arm == 1L])) != nrow(pa_base)) {
    stop("The treated arm does not carry exactly one settlement baseline row ",
         "per PA in 2000.")
  }
  if (anyNA(pa_base$settlement_2000) ||
      any(!is.finite(pa_base$settlement_2000)) ||
      any(pa_base$settlement_2000 < 0)) {
    stop("Settlement stock in 2000 is missing, non-finite or negative.")
  }
  if (any(pa_base$settlement_2000 <= 0)) {
    stop("A fitted PA violates the upstream positive-settlement rule in 2000.")
  }
  if (any(pa_base$pa_year_designated <= BASE_YEAR)) {
    stop("Settlement stock in 2000 is not strictly pre-treatment for every PA.")
  }

  ### the flow ###
  #
  # RECTANGULARITY FIRST. The differencing below is a matrix operation that
  # assumes every unit contributes the same year vector in the same order; on a
  # ragged frame it would silently difference one unit's last year against the
  # next unit's first.
  yrs <- sort(unique(d$year))
  ny  <- length(yrs)
  if (nrow(d) %% ny != 0L ||
      !identical(d$year, rep(yrs, times = nrow(d) %/% ny))) {
    stop("The settlement sample is not rectangular in (unit, year); the flow ",
         "cannot be differenced as a matrix.")
  }
  nu <- nrow(d) %/% ny

  # n_obs MUST BE TIME-INVARIANT WITHIN A UNIT. The outcome is the unit TOTAL, so
  # differencing y is exact whatever n_obs does -- but n_cells rides onto the
  # pair panel as a UNIT ATTRIBUTE, single-valued per unit, and the TWFE consumer
  # re-derives the structural cuts from it.
  if (!identical(d$n_obs, rep(d$n_obs[seq(1L, nrow(d), by = ny)], each = ny))) {
    stop("n_obs is time-varying within a unit, so n_cells is not a well-defined ",
         "unit attribute for the pair panel.")
  }

  # THE FLOW. Column-major fill puts one unit per column, years ascending, so a
  # row-wise diff() is the within-unit year-on-year change and nothing crosses a
  # unit boundary.
  y_flow <- rbind(NA_real_, diff(matrix(d$y, nrow = ny, ncol = nu)))
  s_flow <- rbind(NA_real_, diff(matrix(d$s, nrow = ny, ncol = nu)))
  d$y <- as.vector(y_flow)
  d$s <- as.vector(s_flow)

  # The dropped rows are exactly the panel's opening year and nothing else.
  drop <- is.na(d$y)
  if (!all(d$year[drop] == yrs[1L]) || sum(drop) != nu) {
    stop("The flow is undefined somewhere other than the opening year.")
  }
  d <- d[!drop, ]

  # NON-NEGATIVE BY CONSTRUCTION. The stock is a one-way ratchet -- the source
  # encodes the year of FIRST detection -- so a negative flow means the layers
  # behind it are a single-year flow rather than a cumulative stock.
  if (any(d$s < -1e-6)) {
    stop(sprintf(paste0("%s unit-years carry a NEGATIVE settlement flow. The ",
                        "stock is monotone by construction, so the panel's ",
                        "s_settlement is not cumulative."),
                 fmt_n(sum(d$s < -1e-6))))
  }
  cat(sprintf("  flow derived: %d-%d, %s rows over %s units, all non-negative\n",
              min(d$year), max(d$year), fmt_n(nrow(d)), fmt_n(nu)))

  SAMPLE_LABEL <- sprintf("%s | FLOW derived by differencing s_settlement, %d-%d",
                          RS$label, min(d$year), max(d$year))

  ### the PA arm ###
  #
  # The donors have already done their work upstream -- they are inside the gap
  # this script joins on -- so only the treated rows are needed here, and the
  # attributes read off them are unambiguously the PA's.
  pa <- d[d$arm %in% 1L, ]
  rm(d, y_flow, s_flow); invisible(gc())

  # Dictionary columns arrive as factors carrying every global level; the reader
  # converts gid_0 and stratum_id itself and leaves the rest.
  pa$iucn_class <- as.character(pa$iucn_class)
  pa$size_class <- as.character(pa$size_class)

  # COUNTRY / PA CONSISTENCY AT THE SOURCE. Every field must be time-invariant
  # within a treated PA and single-valued within gid_0. Missing source values
  # are allowed and compared as values, so their existing NA pattern is kept
  # rather than filled or converted into a join failure.
  pa_ref <- pa[!duplicated(pa$pa_uid),
               c("pa_uid", "gid_0", countryvar_interface_names), drop = FALSE]
  pa_i <- match(pa$pa_uid, pa_ref$pa_uid)
  pa_fields <- c("gid_0", countryvar_interface_names)
  bad_pa <- vapply(pa_fields, function(v) {
    any(!countryvar_same_or_na(pa[[v]], pa_ref[[v]][pa_i]))
  }, logical(1))
  if (any(bad_pa)) {
    stop("Treated-PA country fields vary within pa_uid: ",
         paste(pa_fields[bad_pa], collapse = ", "), ".")
  }
  pa_ref$gid_0 <- as.character(pa_ref$gid_0)
  country_ref <- pa_ref[!duplicated(pa_ref$gid_0), , drop = FALSE]
  country_i <- match(pa_ref$gid_0, country_ref$gid_0)
  bad_country <- vapply(countryvar_interface_names, function(v) {
    any(!countryvar_same_or_na(pa_ref[[v]], country_ref[[v]][country_i]))
  }, logical(1))
  if (any(bad_country)) {
    stop("Treated-PA country fields are not single-valued within gid_0: ",
         paste(countryvar_interface_names[bad_country], collapse = ", "), ".")
  }
  cv_na <- vapply(countryvar_interface_names,
                  function(v) sum(is.na(pa_ref[[v]])), integer(1))
  cat(sprintf("  country interface: 17 fields are PA- and country-consistent; %s PA-level NA values retained\n",
              fmt_n(sum(cv_na))))

  # The panel's donor-pool columns, renamed before the diagnostics' identically
  # named fit columns arrive. n_donors there is the donors that entered the fit
  # and eff_donors is a property of the solved weight vector; merging either
  # pair under one name would silently overwrite one with the other and nothing
  # downstream would notice.
  names(pa)[names(pa) == "n_donors"]   <- "n_donors_pool"
  names(pa)[names(pa) == "eff_donors"] <- "eff_donors_pool"

  cat(sprintf("  PA arm: %s rows over %s PAs, %s countries (%s)\n",
              fmt_n(nrow(pa)), fmt_n(length(unique(pa$pa_uid))),
              fmt_n(length(unique(pa$gid_0))), elapsed_min(t1)))
}

#################################
### the gap database ############
#################################
{
  cat("\n=== Gap database and diagnostics ===\n")
  t2 <- proc.time()

  if (!file.exists(paths$pscmg_gaps)) {
    stop("Gap database not found: ", paths$pscmg_gaps,
         "\n  Run code/paurban.analysis.papanel.scm.settlement.growth.R first.")
  }
  gaps <- read_fst(paths$pscmg_gaps)
  dg   <- validate_papanel_scm_gap_artifact(gaps)

  # The provenance rides on every row rather than in a sidecar, so a database
  # concatenated from two runs cannot be reported under whichever label landed
  # first.
  GAP_SAMPLE <- unique(gaps$sample)
  GAP_SPEC   <- unique(gaps$spec)
  if (length(GAP_SAMPLE) != 1L || length(GAP_SPEC) != 1L) {
    stop("The gap database carries more than one sample or spec label, so it ",
         "is not one run's output. Rebuild it.")
  }
  if (!setequal(unique(gaps$pa_uid), dg$pa_uid)) {
    stop("Embedded diagnostics do not cover the gap database's fitted PA set.")
  }

  # THE POPULATION TRIPWIRE. The cuts above were retyped from the fitting
  # script; this is what catches a retyping error. The gap database is a subset
  # of the loaded sample -- MIN_T0 can drop a PA the reader kept -- so the
  # containment is one-directional and the label check is what pins the rest.
  if (!all(gaps$pa_uid %in% pa$pa_uid)) {
    stop(sprintf(paste0("%s PAs in the gap database are absent from the loaded ",
                        "sample, so the sample cuts here do not match the ones ",
                        "the gaps were fitted under."),
                 fmt_n(length(setdiff(unique(gaps$pa_uid), pa$pa_uid)))))
  }
  if (!identical(SAMPLE_LABEL, GAP_SAMPLE)) {
    stop("The sample label built here does not match the gap database's:\n",
         "  here: ", SAMPLE_LABEL, "\n  gaps: ", GAP_SAMPLE)
  }

  n_pa <- length(unique(gaps$pa_uid))
  cat(sprintf("  %s rows, %s fitted PAs, k %d..%d as written\n",
              fmt_n(nrow(gaps)), fmt_n(n_pa), min(gaps$k), max(gaps$k)))
  cat(sprintf("  sample: %s\n", GAP_SAMPLE))
  cat(sprintf("  spec:   %s (%s)\n", GAP_SPEC, elapsed_min(t2)))
}

#################################
### join and reconstruct ########
#################################
{
  cat("\n=== Reconstructing the counterfactual ===\n")
  t3 <- proc.time()

  # Restrict the PA arm to the fitted PAs, then align row for row. merge() would
  # reorder and hide a mismatch; match() on a composite key makes the alignment
  # explicit and lets every agreement below be asserted rather than assumed.
  pa <- pa[pa$pa_uid %in% gaps$pa_uid, ]

  ### WDPA ownership ###
  #
  # The PA panel predates this manuscript heterogeneity analysis and does not
  # carry own_type. Read the compact attribute columns from Pathreat's owning
  # WDPA registry instead of rebuilding the 118M-row panel or refitting an SCM.
  # Every technically fitted PA must map uniquely. A future source conflict is
  # structural and halts rather than being resolved by feature order.
  if (!file.exists(paths$pathreat_wdpa_union)) {
    stop("Pathreat WDPA registry not found: ", paths$pathreat_wdpa_union)
  }
  own_map <- st_read(
    paths$pathreat_wdpa_union,
    query = paste0(
      "SELECT fid, SITE_ID AS wdpaid, OWN_TYPE AS own_type ",
      "FROM [pathreat.data.wdpa.union.poly] ORDER BY fid"
    ),
    quiet = TRUE
  )
  own_map <- as.data.frame(own_map)[, c("wdpaid", "own_type"), drop = FALSE]
  own_map$own_type <- as.character(own_map$own_type)
  fit_wdpaid <- unique(pa$wdpaid)
  own_map <- own_map[own_map$wdpaid %in% fit_wdpaid, , drop = FALSE]
  own_map <- unique(own_map)
  own_n <- table(own_map$wdpaid)
  missing_own <- setdiff(fit_wdpaid, own_map$wdpaid)
  ambiguous_own <- names(own_n)[own_n != 1L]
  if (length(missing_own) || length(ambiguous_own)) {
    stop(sprintf(paste0("WDPA ownership does not map uniquely for the fitted ",
                        "PA universe: %s missing and %s ambiguous wdpaid."),
                 fmt_n(length(missing_own)), fmt_n(length(ambiguous_own))))
  }
  own_map <- own_map[order(own_map$wdpaid), , drop = FALSE]
  row.names(own_map) <- NULL
  if (anyNA(own_map$own_type) || any(!nzchar(trimws(own_map$own_type))) ||
      !setequal(unique(own_map$own_type), wdpa_ownership_levels)) {
    stop("Fitted-PA ownership values differ from the complete eight-category ",
         "WDPA contract.")
  }
  OWN_TYPE_LOOKUP_MD5 <- digest::digest(
    own_map, algo = "md5", serialize = TRUE)
  pa$own_type <- own_map$own_type[match(pa$wdpaid, own_map$wdpaid)]
  if (anyNA(pa$own_type)) {
    stop("At least one treated PA has no ownership value after the WDPA join.")
  }
  cat(sprintf("  WDPA ownership: %s fitted PAs, 8 categories, lookup %s\n",
              fmt_n(length(fit_wdpaid)), OWN_TYPE_LOOKUP_MD5))
  rm(own_map, own_n, missing_own, ambiguous_own, fit_wdpaid)

  pa <- pa[order(pa$pa_uid, pa$year), ]
  gaps <- gaps[order(gaps$pa_uid, gaps$year), ]

  if (nrow(pa) != nrow(gaps)) {
    stop(sprintf(paste0("The PA arm has %s rows and the gap database %s over ",
                        "the same PAs; the frames differ."),
                 fmt_n(nrow(pa)), fmt_n(nrow(gaps))))
  }
  if (!identical(pa$pa_uid, gaps$pa_uid) || !identical(pa$year, gaps$year)) {
    stop("The PA arm and the gap database do not align on (pa_uid, year) ",
         "after ordering; the join is not 1:1.")
  }
  if (!identical(pa$k, gaps$k)) {
    stop("Event time disagrees between the PA arm and the gap database, so the ",
         "two carry different designation years.")
  }
  if (!identical(as.integer(pa$n_obs), as.integer(gaps$n_cells))) {
    stop("The cell count disagrees between the PA arm and the gap database.")
  }
  if (!identical(as.character(pa$gid_0), as.character(gaps$gid_0))) {
    stop("gid_0 disagrees between the PA arm and the gap database.")
  }
  if (!identical(as.integer(pa$pa_year_designated), as.integer(gaps$cohort))) {
    stop("The designation year disagrees between the PA arm and the gap ",
         "database.")
  }
  if (anyNA(pa$y) || anyNA(gaps$gap_ascm) || anyNA(gaps$gap_scm)) {
    stop("The outcome or a gap column carries NA after the join.")
  }

  # THE RECONSTRUCTION. gap_asc was formed as y - cf_asc inside the fit, so this
  # inverts the same subtraction and recovers the estimator's own augmented
  # counterfactual. Verified below rather than asserted here.
  cf_ascm <- pa$y - gaps$gap_ascm

  ### the diagnostics ###
  dg <- dg[match(unique(pa$pa_uid), dg$pa_uid), ]
  names(dg)[names(dg) == "n_donors"]   <- "n_donors_fit"
  names(dg)[names(dg) == "eff_donors"] <- "eff_donors_fit"
  # Columns the panel or the gap database already carries, dropped rather than
  # suffixed: they are the same quantity reached by another path.
  dg <- dg[, setdiff(names(dg), c("gid_0", "cohort", "n_cells", "n_pre",
                                  "no_growth"))]
  di <- dg[match(pa$pa_uid, dg$pa_uid), ]
  if (anyNA(di$pa_uid)) stop("A fitted PA has no diagnostics row.")

  if (any(pa$n_donors_pool < di$n_donors_fit)) {
    stop("A PA's fitted donor count exceeds its donor pool, so the two ",
         "n_donors columns have been crossed.")
  }

  cat(sprintf("  %s PA-years reconstructed (%s)\n",
              fmt_n(nrow(pa)), elapsed_min(t3)))
}

#################################
### the pair panel ##############
#################################
{
  cat("\n=== Assembling the pair panel ===\n")
  t4 <- proc.time()

  PAIR_SPEC <- paste0(
    "PA / synthetic-control PAIR PANEL on the settlement FLOW, m2 of newly ",
    "settled area per year, summed over the PA. arm 1 is the protected ",
    "area's observed path; arm 0 is its RIDGE-AUGMENTED synthetic control, ",
    "reconstructed as y - gap_ascm and verified against the estimator's own ",
    "cf_negative / cf_worst_neg. The plain-SCM counterfactual is y_pa - ",
    "gap_scm, carried but not stacked. Every PA attribute and every fit ",
    "diagnostic, WDPA ownership type and all 17 country fields are constant ",
    "within pair_id and ride on BOTH arms.")

  # The shared half: everything that describes the pair rather than the arm.
  shared <- data.frame(
    pair_id = pa$pa_uid,
    year    = pa$year,
    k       = pa$k,
    cohort  = pa$pa_year_designated,
    post    = as.integer(pa$k >= 0L),

    # The pair's series, so a robustness swap onto the unaugmented weights needs
    # no rebuild.
    y_pa     = pa$y,
    gap_ascm = gaps$gap_ascm,
    gap_scm  = gaps$gap_scm,
    fit_run_id = gaps$run_id,

    # PA attributes.
    wdpaid                = pa$wdpaid,
    gid_0                 = pa$gid_0,
    country_rast          = pa$country_rast,
    biome_raster          = pa$biome_raster,
    stratum_id            = pa$stratum_id,
    iucn_class            = pa$iucn_class,
    own_type              = pa$own_type,
    own_type_lookup_md5   = OWN_TYPE_LOOKUP_MD5,
    size                  = pa$size,
    size_class            = pa$size_class,
    access                = pa$access,
    n_cells               = pa$n_obs,
    n_strata              = pa$n_strata,
    n_countries           = pa$n_countries,
    share_in_home_stratum = pa$share_in_home_stratum,
    n_donors_pool         = pa$n_donors_pool,
    eff_donors_pool       = pa$eff_donors_pool,
    settlement_2000       = pa_base$settlement_2000[
                              match(pa$pa_uid, pa_base$pa_uid)],

    stringsAsFactors = FALSE
  )

  # Country fields come from the treated PA row, not donor rows, and describe
  # the pair. Assigning them to `shared` before stacking guarantees identical
  # values and NA patterns on the PA and synthetic-control arms.
  for (v in countryvar_interface_names) shared[[v]] <- pa[[v]]

  # THE PRE-TREATMENT MATCH STATISTICS, kept as their own block. sd_pre and
  # rmspe_pre_ascm are properties of the fit and CANNOT be recomputed from this
  # artifact or any other -- carrying them is what lets a consumer reproduce the
  # .fig sibling's credibility screen without reading the diagnostics CSV:
  #
  #   flat   <- !is.finite(sd_pre) | sd_pre <= 0
  #   misfit <- !flat & is.finite(nrmse_ascm) & nrmse_ascm > MAX_NRMSE
  #
  # MAX_NRMSE and REQUIRE_PRE_VAR are NOT baked in here on purpose. A threshold
  # is a reporting choice, which is exactly why the gap database is written
  # unscreened; freezing one into a data artifact would put it beyond the reach
  # of the script whose job it is to choose it.
  shared$n_pre          <- gaps$n_pre
  shared$n_donors_fit   <- di$n_donors_fit
  shared$no_growth      <- gaps$no_growth
  shared$pre_level      <- di$pre_level
  shared$sd_pre         <- di$sd_pre
  shared$rmspe_pre_scm  <- di$rmspe_pre_scm
  shared$rmspe_pre_ascm <- di$rmspe_pre_ascm
  shared$nrmse_ascm     <- di$nrmse_ascm
  shared$donors_static  <- di$donors_static
  shared$n_donor_below  <- di$n_donor_below
  base_cols <- intersect(c("base_1985_per_cell", "base_1985"), names(di))
  if (length(base_cols) != 1L) {
    stop("Diagnostics must carry exactly one of base_1985_per_cell or the ",
         "legacy base_1985 column.")
  }
  base_col <- base_cols
  shared$base_1985_per_cell <- di[[base_col]]

  # THRESHOLD-FREE, so it belongs in the data. A flat pre-treatment path is a
  # structural fact about the PA -- every weight vector fits it equally well and
  # nrmse is undefined there rather than merely large.
  shared$flat_pre <- as.integer(!is.finite(shared$sd_pre) | shared$sd_pre <= 0)

  # The remaining fit diagnostics, in the embedded diagnostic block's order.
  # Country fields belong to the PA-panel route above. Explicit exclusion keeps
  # legacy diagnostics from silently reintroducing duplicate copies.
  rest <- setdiff(names(di), c("pa_uid", "run_id", "base_1985",
                               countryvar_interface_names, names(shared)))
  shared <- cbind(shared, di[, rest, drop = FALSE])

  pan <- rbind(
    cbind(data.frame(unit_id   = paste0(pa$pa_uid, ".pa"),
                     arm       = 1L,
                     arm_label = "PA",
                     y         = pa$y,
                     stringsAsFactors = FALSE), shared),
    cbind(data.frame(unit_id   = paste0(pa$pa_uid, ".syn"),
                     arm       = 0L,
                     arm_label = "Synthetic control",
                     y         = cf_ascm,
                     stringsAsFactors = FALSE), shared)
  )

  # Same construction as paurban.config.R's, on the same axis.
  pan$treat_post <- as.integer(pan$arm %in% 1L & pan$k >= 0L)

  pan$sample    <- SAMPLE_LABEL
  pan$spec      <- GAP_SPEC
  pan$pair_spec <- PAIR_SPEC

  pan <- pan[order(pan$pair_id, -pan$arm, pan$year), ]
  row.names(pan) <- NULL

  ### shape ###
  n_pair <- length(unique(pan$pair_id))
  n_yr   <- length(unique(pan$year))
  if (nrow(pan) != 2L * n_pair * n_yr) {
    stop(sprintf(paste0("The pair panel is not rectangular: %s rows against ",
                        "%s pairs x 2 arms x %d years."),
                 fmt_n(nrow(pan)), fmt_n(n_pair), n_yr))
  }
  if (sum(pan$arm == 1L) != sum(pan$arm == 0L)) {
    stop("The two arms are not of equal height.")
  }
  if (any(pan$treat_post == 1L & pan$arm == 0L)) {
    stop("treat_post is set on a synthetic-control row.")
  }
  if (length(unique(pan$unit_id)) != 2L * n_pair) {
    stop("unit_id does not identify 2 units per pair.")
  }

  cat(sprintf("  %s rows = %s pairs x 2 arms x %d years, %s columns (%s)\n",
              fmt_n(nrow(pan)), fmt_n(n_pair),
              length(unique(pan$year)), ncol(pan), elapsed_min(t4)))
}

#################################
### verification ################
#################################
{
  cat("\n=== Verifying the reconstruction ===\n")
  t5 <- proc.time()

  # Full stored-artifact contract, including the required 17 country fields,
  # balanced arms, within-pair identity, and country consistency.
  invisible(pascm_settlement_growth_pa_arm(pan))

  syn <- pan[pan$arm == 0L, ]
  syn <- syn[order(syn$pair_id, syn$year), ]
  gf  <- factor(syn$pair_id, levels = sort(unique(syn$pair_id)))
  ids <- as.integer(levels(gf))

  # THE CROSS-CHECK THAT PROVES THE RECONSTRUCTION. cf_negative and
  # cf_worst_neg were computed inside the fit, off the counterfactual this
  # script never saw. If the join, the arm assignment or the year ordering were
  # wrong these would not agree for any PA, and nothing else in this script
  # compares the two.
  #
  # y - (y - cf) is not bit-identical to cf in floating point, so the count is
  # allowed one PA of slack at the -1e-6 boundary the estimator used, and the
  # magnitude is compared RELATIVELY and only where both sides agree a violation
  # exists -- the estimator reports 0 rather than the minimum when it does not.
  cf_neg_here <- as.vector(tapply(syn$y, gf, function(z) sum(z < -1e-6)))
  cf_min_here <- as.vector(tapply(syn$y, gf, min))
  cf_wst_here <- ifelse(cf_neg_here > 0, -cf_min_here, 0)

  ref <- dg[match(ids, dg$pa_uid), ]
  if (anyNA(ref$pa_uid)) stop("A pair has no diagnostics row at verification.")

  d_cnt <- abs(cf_neg_here - ref$cf_negative)
  both  <- cf_neg_here > 0 & ref$cf_negative > 0
  rel   <- abs(cf_wst_here[both] - ref$cf_worst_neg[both]) /
           pmax(abs(ref$cf_worst_neg[both]), 1e-12)

  bad_cnt <- sum(d_cnt > 1)
  bad_mag <- sum(rel > 1e-6)
  if (bad_cnt > 0L || bad_mag > 0L) {
    stop(sprintf(paste0("The reconstructed counterfactual does not reproduce ",
                        "the estimator's own: %s PAs disagree on cf_negative, ",
                        "%s on cf_worst_neg (worst relative %.3g). The join or ",
                        "the arm assignment is wrong."),
                 fmt_n(bad_cnt), fmt_n(bad_mag), max(c(0, rel))))
  }
  cat(sprintf(paste0("  cf_negative and cf_worst_neg reproduced on all %s ",
                     "pairs (worst relative %.3g, %s off by one at the ",
                     "boundary)\n"),
              fmt_n(nrow(ref)), max(c(0, rel)), fmt_n(sum(d_cnt == 1))))

  # The gap identity, on every row rather than a spot check.
  wide_gap <- pan$y[pan$arm == 1L] - pan$y[pan$arm == 0L]
  if (max(abs(wide_gap - pan$gap_ascm[pan$arm == 1L])) > 1e-8) {
    stop("PA minus synthetic control does not equal gap_ascm.")
  }

  # Every PA attribute constant within pair.
  ATTR <- c("wdpaid", "gid_0", "biome_raster", "stratum_id", "iucn_class",
            "own_type", "own_type_lookup_md5", "size_class", "n_cells",
            "n_donors_fit", "cohort", "sd_pre", "nrmse_ascm", "no_growth",
            "flat_pre", "settlement_2000")
  for (a in ATTR) {
    nd <- tapply(pan[[a]], pan$pair_id, function(z) length(unique(z)))
    if (any(nd != 1L)) {
      stop(sprintf("%s is not constant within pair_id (%s pairs vary).",
                   a, fmt_n(sum(nd != 1L))))
    }
  }
  if (anyNA(pan$y) || anyNA(pan$k) || anyNA(pan$treat_post) ||
      anyNA(pan$gid_0) || anyNA(pan$biome_raster) || anyNA(pan$own_type) ||
      anyNA(pan$own_type_lookup_md5)) {
    stop("The pair panel carries NA in an outcome, an axis or a key attribute.")
  }

  ### the .fig sibling's screen, reproduced off this artifact ###
  #
  # Logged, never asserted: a legitimate refit moves these counts, and the
  # thresholds belong to the script that reports, not to this one.
  u   <- pan[!duplicated(pan$pair_id), ]
  scr <- papanel_pre_fit_screen(u, max_nrmse = 1, require_pre_var = TRUE)
  if (!identical(scr$flat, u$flat_pre == 1L)) {
    stop("The helper's flat_pre disagrees with the flat_pre column derived ",
         "here; the two are not the same rule.")
  }
  cat(sprintf("  (reproduced off this artifact, %s)\n", elapsed_min(t5)))
}

#################################
### write #######################
#################################
{
  cat("\n=== Writing ===\n")
  t6 <- proc.time()

  atomic_write_fst(pan, paths$pascm_g)

  cat(sprintf("  %s rows x %s columns -> %s (%s)\n",
              fmt_n(nrow(pan)), fmt_n(ncol(pan)), paths$pascm_g,
              elapsed_min(t6)))
  cat(sprintf("\n=== Done in %s ===\n", elapsed_min(t_start)))
}
