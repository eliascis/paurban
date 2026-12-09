##############################################################
### paurban.data.padonors.R ##################################
### PA-level donor pool: 100 synthetic PAs per protected area #
##############################################################
#
# Purpose: Build the PA-level unit of analysis and its counterfactual pool. For
#          every eligible protected area, grow 100 "pseudo-PAs" of EXACTLY the
#          same pixel count on land that is not and never becomes protected,
#          drawn from the PA's own stratum. Pure geometry: no rasters are opened
#          and nothing is estimated.
#
# Input:   data/external/pathreat.data.merge.unmatched.fst   (127,314,386 x 70)
#          pathreat's matching manifest (per-stratum validation)
#
# Output:  data/store/paurban.data.padonors.rds        ONE uncompressed RDS
#          results/paurban.data.padonors.feasibility.csv
#


source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(parallel)
})

t_start <- proc.time()

# Leave two cores. Each forked child's first gc() copies ~1.7 GB of the parent
# (R's mark phase writes into every inherited SEXP header), so the ceiling here
# is memory, not CPU.
#
# PADONORS_CORES overrides it. Output must NOT depend on this value -- the seed is
# set per chunk inside the worker, so the count and the dispatch order cannot
# reach the result -- and running the build at two different core counts and
# comparing is how that gets checked.
n_detected <- suppressWarnings(detectCores())
if (!is.finite(n_detected) || n_detected < 1L) {
  # detectCores() can return NA in restricted macOS sessions even though the
  # POSIX processor count remains available. Keep the fallback bounded and
  # numeric; a failed getconf still degrades safely to one worker.
  getconf_cores <- tryCatch(
    suppressWarnings(as.integer(system2(
      "getconf", "_NPROCESSORS_ONLN", stdout = TRUE, stderr = FALSE
    )[1])),
    error = function(e) NA_integer_
  )
  n_detected <- if (is.finite(getconf_cores) && getconf_cores >= 1L) {
    getconf_cores
  } else {
    1L
  }
}
default_cores <- max(1L, min(10L, n_detected - 2L))
CORES <- strict_env_int("PADONORS_CORES", default = default_cores,
                        min = 1L, max = n_detected)
cat(sprintf("Cores: %d\n", CORES))

# Number of elements two SORTED integer vectors share. Used for donor overlap.
# findInterval and not intersect()/%in%: both of those hash, and hashing the
# larger side per call is the trap this script is built to avoid.
n_inter_sorted <- function(a, b) {
  if (!length(a) || !length(b)) return(0L)
  bb <- as.double(b)
  j <- findInterval(as.double(a), bb, checkSorted = FALSE, checkNA = FALSE)
  sum(j >= 1L & bb[pmax(j, 1L)] == a)
}

############################
### inputs #################
############################
{
  cat("=== Checking inputs ===\n")

  if (!file.exists(paths$unmatched)) {
    stop("Unmatched universe not found. Run code/paurban.data.external.R first.")
  }
  if (!file.exists(paths$pathreat_matching_manifest)) {
    stop("pathreat matching manifest not found: ",
         paths$pathreat_matching_manifest)
  }

  unmatched_manifest <- readRDS(paths$unmatched_manifest)
  unmatched_fingerprint <- validate_manifest_file(
    paths$unmatched,
    unmatched_manifest,
    fingerprint_field = "staged_fingerprint",
    size_field = "staged_size",
    mtime_field = "staged_mtime",
    md5_field = "source_md5",
    label = "staged unmatched universe"
  )
  matching_manifest <- readRDS(paths$pathreat_matching_manifest)
  if (!isTRUE(matching_manifest$complete) || length(matching_manifest$errors)) {
    stop("pathreat matching manifest is not complete and error-free.")
  }
  matched_source_md5 <- matching_manifest$input$fingerprint$value
  if (is.null(matched_source_md5) ||
      !identical(as.character(matched_source_md5),
                 as.character(unmatched_manifest$source_md5))) {
    stop("The staged unmatched universe and pathreat's matching manifest do ",
         "not attest the same source MD5.")
  }
  cat("  PASS: staged universe matches its manifest and pathreat's input MD5.\n")

  n_universe <- metadata_fst(paths$unmatched)$nrOfRows
  cat(sprintf("  Unmatched universe: %s rows (%.1f GB)\n", fmt_n(n_universe),
              file.size(paths$unmatched) / 1024^3))

  # Numeric columns only. Reading the character columns (gid_0, iucn_class,
  # size_class) across 127M rows is not slow, it is pathological -- a prototype
  # that did it had to be killed twice. They are picked up in a chunked pass
  # below that keeps only the treated rows.
  read_cols <- c(
    "x", "y", "treat", "ever_pa", "buffer_5km", "country_rast", "biome_raster",
    "admin1_id", "wdpaid", "WDPAID", "pa_year_designated", "size", mlist
  )
  missing <- setdiff(read_cols, metadata_fst(paths$unmatched)$columnNames)
  if (length(missing) > 0L) {
    stop("Unmatched file lacks column(s): ", paste(missing, collapse = ", "))
  }
}

############################
### load + mask ############
############################
{
  cat("\n=== Loading and masking the universe ===\n")

  t0 <- proc.time()
  d <- read_fst(paths$unmatched, columns = read_cols)
  cat(sprintf("  Read %s x %d in %s\n", fmt_n(nrow(d)), ncol(d),
              elapsed_min(t0)))

  assert_binary(d$treat, "treat in the unmatched universe")
  keep <- matching_keep_mask(d)
  cat(sprintf("  Eligible after mask: %s of %s (%.2f%%)\n",
              fmt_n(sum(keep)), fmt_n(nrow(d)), 100 * mean(keep)))

  # Row ids in the ORIGINAL file, kept aligned with d after subsetting. The
  # character columns are read later in chunks and matched back on these.
  orig_row <- which(keep)
  d <- d[keep, ]
  rm(keep); invisible(gc())

  d$skey <- stratum_key(d$country_rast, d$biome_raster, d$admin1_id)
  d$cell <- ghsl_cell_from_corner(d$x, d$y)
  d$x <- NULL; d$y <- NULL; invisible(gc())

  # The cell index must be unique across the eligible surface. A collision means
  # two pixels resolved to one grid cell and every donor set is wrong.
  if (anyDuplicated(d$cell)) {
    stop(sprintf("cell index is not unique: %s duplicates.",
                 fmt_n(sum(duplicated(d$cell)))))
  }
  cat("  PASS: cell index unique on the eligible surface.\n")

  is_tr <- d$treat == 1L
  is_el <- d$treat == 0L & d$ever_pa == 0L & d$buffer_5km == 0L

  cat(sprintf("  Eligible treated pixels: %s in %s PAs, %s strata\n",
              fmt_n(sum(is_tr)), fmt_n(n_distinct(d$wdpaid[is_tr])),
              fmt_n(n_distinct(d$skey[is_tr]))))
  cat(sprintf("  Eligible donor surface:  %s cells\n", fmt_n(sum(is_el))))
  if (anyNA(d$wdpaid[is_tr])) {
    stop("Eligible treated pixels contain missing wdpaid keys.")
  }
  if (anyNA(d$pa_year_designated[is_tr])) {
    stop("Eligible treated pixels contain missing designation years.")
  }

  # ever_pa == 0 is NOT quite "never protected": the lowercase wdpaid key is
  # built only from REALM == 'Terrestrial' & STATUS == 'Designated' polygons, so
  # marine-realm and non-designated PAs pass this predicate. Reported, not
  # silently absorbed -- see the CSV header.
  wdpaid_leak <- mean(!is.na(d$WDPAID[is_el]))
  cat(sprintf("  Donor cells carrying an uppercase WDPAID: %s (%.2f%%)\n",
              fmt_n(sum(!is.na(d$WDPAID[is_el]))), 100 * wdpaid_leak))
}

############################
### validate vs manifest ###
############################
{
  cat("\n=== Validating strata against pathreat's manifest ===\n")

  man <- matching_manifest
  ms <- man$strata[, c("stratum_id", "source_treated", "source_controls_stratum")]
  parts <- strsplit(ms$stratum_id, ".", fixed = TRUE)
  ms$skey <- (as.integer(vapply(parts, `[`, character(1), 1L)) * 100L +
              as.integer(vapply(parts, `[`, character(1), 2L))) * 10000L +
             as.integer(vapply(parts, `[`, character(1), 3L))

  # The manifest counts the FULL eligible pool per stratum, both arms, before
  # pathreat's country balance screen. Reproduce exactly that.
  mine <- data.frame(skey = d$skey, treat = d$treat) %>%
    count(skey, treat, name = "n") %>%
    tidyr::pivot_wider(names_from = treat, values_from = n,
                       values_fill = 0, names_prefix = "t")
  cmp <- merge(ms, mine, by = "skey", all.x = TRUE)
  cmp$t1[is.na(cmp$t1)] <- 0L
  cmp$t0[is.na(cmp$t0)] <- 0L

  dt <- max(abs(cmp$source_treated - cmp$t1))
  dc <- max(abs(cmp$source_controls_stratum - cmp$t0))
  cat(sprintf("  Manifest strata: %s | max |treated diff| %s | max |control diff| %s\n",
              fmt_n(nrow(ms)), fmt_n(dt), fmt_n(dc)))
  if (dt != 0L || dc != 0L) {
    stop("Stratum reconstruction disagrees with pathreat's manifest. ",
         "matching_keep_mask() no longer reproduces load_matching_input().")
  }
  cat("  PASS: exact agreement on both arms.\n")

  # Our build set is 670 strata, the manifest's is 668. The difference must be
  # EXACTLY the two control-starved strata pathreat's country screen dropped
  # (pathreat.data.matching.R:458) -- asserted, not assumed, because any other
  # extra stratum would mean the mask has drifted.
  extra <- setdiff(unique(d$skey[is_tr]), ms$skey)
  expected_extra <- c(stratum_key(6L, 4L, 0L), stratum_key(126L, 4L, 0L))
  cat(sprintf("  Strata with treated pixels not in the manifest: %d\n",
              length(extra)))
  if (!setequal(extra, expected_extra)) {
    stop("Unexpected extra strata: ", paste(extra, collapse = ", "),
         " -- expected exactly 6.4.0 and 126.4.0.")
  }
  cat("  PASS: the only extras are the two documented control-starved strata.\n")

  rm(man, ms, parts, mine, cmp); invisible(gc())
}

############################
### PA registry ############
############################
{
  cat("\n=== Building the PA registry ===\n")

  tr <- d[is_tr, ]

  stable_num <- tr %>%
    group_by(wdpaid) %>%
    summarise(
      n_designation = n_distinct(pa_year_designated, na.rm = FALSE),
      n_size = n_distinct(size, na.rm = FALSE),
      .groups = "drop"
    )
  if (any(stable_num$n_designation != 1L) || any(stable_num$n_size != 1L)) {
    stop("pa_year_designated and size must each be invariant within wdpaid.")
  }
  rm(stable_num)

  # Per (PA x stratum) first, because that is what decides the home stratum and
  # the stratified centre draw for a multi-stratum PA.
  frag <- tr %>%
    count(wdpaid, skey, name = "n_frag") %>%
    arrange(wdpaid, desc(n_frag), skey)

  pa <- tr %>%
    group_by(wdpaid) %>%
    summarise(
      pa_year_designated = first(pa_year_designated),
      n_pixels_eligible  = n(),
      size               = first(size),
      n_strata           = n_distinct(skey),
      n_countries        = n_distinct(country_rast),
      biome_raster       = first(biome_raster),
      across(all_of(mlist), ~ mean(.x)),
      .groups = "drop"
    ) %>%
    arrange(wdpaid)

  home <- frag[!duplicated(frag$wdpaid), c("wdpaid", "skey", "n_frag")]
  names(home) <- c("wdpaid", "stratum_id", "n_home")
  pa <- merge(pa, home, by = "wdpaid", sort = TRUE)
  pa$biome_raster <- as.integer((pa$stratum_id %/% 10000L) %% 100L)
  pa$share_in_home_stratum <- pa$n_home / pa$n_pixels_eligible
  pa$n_home <- NULL
  pa$pa_uid <- seq_len(nrow(pa))

  cat(sprintf("  PAs: %s | eligible treated px: %s | (PA x stratum) fragments: %s\n",
              fmt_n(nrow(pa)), fmt_n(sum(pa$n_pixels_eligible)), fmt_n(nrow(frag))))
  cat(sprintf("  Multi-stratum PAs: %s (%.1f%% of PAs, %.1f%% of px) | multi-country: %s\n",
              fmt_n(sum(pa$n_strata > 1L)), 100 * mean(pa$n_strata > 1L),
              100 * sum(pa$n_pixels_eligible[pa$n_strata > 1L]) /
                sum(pa$n_pixels_eligible),
              fmt_n(sum(pa$n_countries > 1L))))

  # THE assertion this script exists to make: a
  # zero-pixel PA yields 100 empty donors that satisfy every other invariant.
  if (any(pa$n_pixels_eligible == 0L)) {
    stop(sprintf("%s registry PAs have zero eligible pixels.",
                 fmt_n(sum(pa$n_pixels_eligible == 0L))))
  }
  cat("  PASS: no PA has zero eligible pixels.\n")

  # Outcome coverage, from the designation year and each product's own window.
  # Carried so a later stage is not sized as if every PA x outcome were live:
  # settlement ends 2015 and light 2018, while designations run to 2020.
  outcome_years <- list(
    built = sort(PAPANEL_EPOCHS),
    light = sort(PAPANEL_LIGHT_YEARS),
    settlement = sort(PAPANEL_WSF_YEARS),
    # Growth is the first difference of the stock. The 1985 stock anchors the
    # 1986 flow but is not itself a flow observation.
    settlement_growth = sort(PAPANEL_WSF_YEARS[PAPANEL_WSF_YEARS > WSF_BASE_YEAR])
  )
  for (oc in names(outcome_years)) {
    yy <- outcome_years[[oc]]
    pa[[paste0("n_pre_", oc)]] <- vapply(
      pa$pa_year_designated, function(g) sum(yy < g), integer(1)
    )
    pa[[paste0("n_post_", oc)]] <- vapply(
      pa$pa_year_designated, function(g) sum(yy >= g), integer(1)
    )
  }
  for (oc in c("built", "light", "settlement", "settlement_growth")) {
    pa[[paste0("usable_", oc)]] <-
      pa[[paste0("n_pre_", oc)]] >= 2L & pa[[paste0("n_post_", oc)]] >= 1L
  }
  cat("  Outcome usability (n_pre >= 2 & n_post >= 1):\n")
  for (oc in c("built", "light", "settlement", "settlement_growth")) {
    u <- pa[[paste0("usable_", oc)]]
    cat(sprintf("    %-18s %6s PAs (%5.1f%%)  %5.1f%% of px\n", oc, fmt_n(sum(u)),
                100 * mean(u),
                100 * sum(pa$n_pixels_eligible[u]) / sum(pa$n_pixels_eligible)))
  }
}

############################
### character columns ######
############################
{
  cat("\n=== Streaming character columns for treated rows ===\n")

  # gid_0 / iucn_class / size_class in chunks, keeping only treated-eligible
  # rows. Chunked because the global string cache dedupes the few distinct
  # values, so the only real cost is the per-chunk pointer array.
  char_cols <- c("gid_0", "iucn_class", "size_class")
  tr_row <- which(is_tr)
  want   <- orig_row[tr_row]          # original-file rows of treated pixels
  want_w <- d$wdpaid[tr_row]

  CH <- 20000000L
  got <- vector("list", ceiling(n_universe / CH))
  k <- 0L
  t0 <- proc.time()
  for (from in seq(1, n_universe, by = CH)) {
    to <- min(from + CH - 1L, n_universe)
    k <- k + 1L
    pick <- which(want >= from & want <= to)
    if (length(pick) == 0L) next
    ch <- read_fst(paths$unmatched, columns = char_cols, from = from, to = to)
    got[[k]] <- cbind(data.frame(wdpaid = want_w[pick]),
                      ch[want[pick] - from + 1L, , drop = FALSE])
    rm(ch); invisible(gc())
  }
  chr <- bind_rows(got); rm(got); invisible(gc())
  cat(sprintf("  Collected %s treated rows in %s\n", fmt_n(nrow(chr)),
              elapsed_min(t0)))
  if (nrow(chr) != length(want)) {
    stop(sprintf("chunked character pass collected %s rows, expected %s.",
                 fmt_n(nrow(chr)), fmt_n(length(want))))
  }
  chr$country_rast <- d$country_rast[tr_row]

  stable_chr <- chr %>%
    group_by(wdpaid) %>%
    summarise(
      n_iucn = n_distinct(iucn_class, na.rm = FALSE),
      n_size = n_distinct(size_class, na.rm = FALSE),
      .groups = "drop"
    )
  if (any(stable_chr$n_iucn != 1L) || any(stable_chr$n_size != 1L)) {
    stop("iucn_class and size_class must each be invariant within wdpaid.")
  }
  rm(stable_chr)

  # gid_0 follows the HOME stratum, not the first stored pixel. This matters for
  # the 295 PAs spanning two countries and keeps the registry/report consistent
  # with papanel.R's centre-derived country assignment.
  country_gid <- unique(chr[, c("country_rast", "gid_0")])
  country_gid <- country_gid[!is.na(country_gid$country_rast) &
                             !is.na(country_gid$gid_0), ]
  if (anyDuplicated(country_gid$country_rast)) {
    stop("country_rast does not map to one gid_0 in treated pixels.")
  }
  home_country <- as.integer(pa$stratum_id %/% 1000000L)
  pa$gid_0 <- country_gid$gid_0[match(home_country, country_gid$country_rast)]
  if (anyNA(pa$gid_0)) stop("Some PA home countries have no gid_0 crosswalk.")

  first_by <- chr[!duplicated(chr$wdpaid), ]
  pa <- merge(pa, first_by[, c("wdpaid", "iucn_class", "size_class")],
              by = "wdpaid", all.x = TRUE)
  pa <- pa[order(pa$pa_uid), ]
  rm(chr, first_by, country_gid, home_country, want, want_w); invisible(gc())
  cat(sprintf("  gid_0 on registry: %s distinct, %s NA\n",
              fmt_n(n_distinct(pa$gid_0)), fmt_n(sum(is.na(pa$gid_0)))))
}

############################
### surfaces for the walk ##
############################
{
  cat("\n=== Building the eligible surface and candidate index ===\n")

  # DOUBLE, not integer. findInterval()'s body is
  #   .Internal(findInterval(as.double(vec), as.double(x), ...))
  # so an int32 vec is re-coerced on EVERY call: measured 0.154 s per call at
  # this size, i.e. ~125 core-hours over the build, independent of how many
  # points are looked up. Stored as double and called with checkSorted = FALSE
  # it is 0.0004 s. This is the single most important line in the file.
  ecell <- sort(as.double(d$cell[is_el]))
  if (is.unsorted(ecell) || anyNA(ecell)) stop("eligible surface not sorted/clean.")
  cat(sprintf("  Eligible surface: %s cells, %.0f MB, sorted double\n",
              fmt_n(length(ecell)), as.numeric(object.size(ecell)) / 1024^2))

  # Candidate centres per stratum. Integer here: these are only sampled from,
  # never passed to findInterval.
  cand <- split(as.integer(d$cell[is_el]), d$skey[is_el])
  # country x biome for each candidate stratum, precomputed once: tier 2 keeps
  # biome and drops only bigregion, so it needs this key per stratum and must not
  # re-parse the names on every draw.
  cand_cb <- as.numeric(names(cand)) %/% 10000L
  cat(sprintf("  Candidate index: %s strata, %.0f MB\n", fmt_n(length(cand)),
              as.numeric(object.size(cand)) / 1024^2))

  # Each PA's own cells, and its per-stratum pixel shares for the draw.
  pa_cells <- split(as.integer(d$cell[is_tr]), d$wdpaid[is_tr])
  pa_cells <- lapply(pa_cells[as.character(pa$wdpaid)], sort)
  if (!all(lengths(pa_cells) == pa$n_pixels_eligible)) {
    stop("pa_cells lengths disagree with the registry.")
  }
  frag_by_pa <- split(frag[, c("skey", "n_frag")], frag$wdpaid)
  frag_by_pa <- frag_by_pa[as.character(pa$wdpaid)]
  if (anyNA(names(frag_by_pa)) || length(frag_by_pa) != nrow(pa)) {
    stop("frag_by_pa does not align with the registry.")
  }

  rm(d, is_tr, is_el, tr, orig_row, tr_row); invisible(gc())
  cat(sprintf("  Parent RSS after dropping the universe: %.1f GB\n",
              as.numeric(system(sprintf("ps -o rss= -p %d", Sys.getpid()),
                                intern = TRUE)) / 1024^2))
}

############################
### the walk #############
############################
{
  cat("\n=== Growing donors ===\n")

  # Offset tables memoized by ceiling(R_MAX). Sorted by (distance, dr, dc): a
  # TOTAL order, because distance alone leaves ties -- (0,5) and (3,4) are both
  # at 5 -- and a partial order makes the collected set depend on the sort
  # implementation. Because dd is ascending, a tighter radius is a PREFIX of a
  # wider one, so one table serves every N with the same ceiling.
  OFF_CACHE <- new.env(parent = emptyenv())
  offset_table <- function(rc) {
    k <- as.character(rc)
    if (!is.null(OFF_CACHE[[k]])) return(OFF_CACHE[[k]])
    g <- expand.grid(dr = -rc:rc, dc = -rc:rc)
    g$dd <- sqrt(g$dr^2 + g$dc^2)
    g <- g[g$dd <= rc, ]
    g <- g[order(g$dd, g$dr, g$dc), ]
    tab <- list(
      off = as.integer(g$dr * grid_ncols + g$dc),
      dr = as.integer(g$dr),
      dc = as.integer(g$dc),
      dd = g$dd
    )
    if (is.unsorted(tab$dd)) stop("offset table not distance-ordered.")
    OFF_CACHE[[k]] <- tab
    tab
  }

  grow_one_pa <- function(i) {
    N  <- pa$n_pixels_eligible[i]
    r0 <- sqrt(N / pi)
    Rmax <- DONOR_RMAX_MULT * r0
    tab <- offset_table(max(1L, ceiling(Rmax)))
    # Exact-radius cap, not a ceiling()ed one: rounding makes the realised
    # multiplier drift from 1.50 to 2.51 across the size range.
    nk <- sum(tab$dd <= Rmax)
    offs <- tab$off[seq_len(nk)]
    drs  <- tab$dr[seq_len(nk)]
    dcs  <- tab$dc[seq_len(nk)]
    dds  <- tab$dd[seq_len(nk)]

    fr <- frag_by_pa[[i]]
    pool_acc <- vector("list", DONOR_N)
    rows <- vector("list", DONOR_N)
    got <- 0L; drawn <- 0L; acc_c <- integer(0)
    tier_used <- integer(0)

    for (tier in 1:2) {
      if (got >= DONOR_N) break
      if (tier == 2L && got >= DONOR_FLOOR) break
      # Tier 1: centres from the PA's own strata, allocated in proportion to its
      # pixels. Tier 2: any bigregion in the same country and biome -- dropping
      # bigregion only and KEEPING biome, which is pathreat's own escalation
      # (effective_stratum_rows(), pathreat.data.matching.R:498-525).
      if (tier == 1L) {
        keys <- as.character(fr$skey)
        wts  <- fr$n_frag / sum(fr$n_frag)
      } else {
        cb <- unique(fr$skey %/% 10000L)
        keys <- names(cand)[cand_cb %in% cb]
        if (!length(keys)) next
        wts <- rep(1 / length(keys), length(keys))
      }
      # Subset keys and weights TOGETHER. Dropping empty pools without dropping
      # the matching weights would silently misallocate the stratified draw.
      ok <- keys %in% names(cand)
      keys <- keys[ok]; wts <- wts[ok]
      if (!length(keys)) next
      ok <- lengths(cand[keys]) > 0L
      keys <- keys[ok]; wts <- wts[ok]
      if (!length(keys)) next
      pools <- cand[keys]
      wts <- wts / sum(wts)

      tries <- 0L; since_hit <- 0L
      while (got < DONOR_N && tries < DONOR_PA_TRIES &&
             since_hit < DONOR_MAX_TRIES) {
        # Which stratum this centre comes from, then one cell from it. Note
        # cand[[k]][sample.int(n, 1L)] and NEVER sample(cand[[k]], 1): on a
        # length-1 vector sample() returns a random integer in 1:x, which would
        # be a plausible-looking cell id absent from the surface, and the donor
        # would be silently booked as infeasible.
        kk <- if (length(pools) == 1L) 1L else
          sample.int(length(pools), 1L, prob = wts)
        pk <- pools[[kk]]
        if (length(pk) == 0L) { tries <- tries + 1L; since_hit <- since_hit + 1L; next }
        cc <- pk[sample.int(length(pk), 1L)]
        tries <- tries + 1L; since_hit <- since_hit + 1L; drawn <- drawn + 1L

        if (length(acc_c)) {
          ar <- (acc_c - 1L) %/% grid_ncols; ak <- (acc_c - 1L) %% grid_ncols
          cr <- (cc - 1L) %/% grid_ncols;    ck <- (cc - 1L) %% grid_ncols
          if (any((ar - cr)^2 + (ak - ck)^2 < DONOR_SEP_CELLS^2)) next
        }

        # Linear cell arithmetic wraps silently at both left/right columns and
        # the first/last grid rows. Remove invalid offsets in (row, col) space
        # before adding them to the centre's linear index.
        cr <- (cc - 1L) %/% grid_ncols
        ck <- (cc - 1L) %% grid_ncols
        on_grid <- cr + drs >= 0L & cr + drs < grid_nrows &
                   ck + dcs >= 0L & ck + dcs < grid_ncols
        idx <- cc + offs[on_grid]
        dds_here <- dds[on_grid]
        j <- findInterval(as.double(idx), ecell, checkSorted = FALSE,
                          checkNA = FALSE)
        hit <- which(j >= 1L & ecell[pmax(j, 1L)] == idx)
        if (length(hit) < N) next
        since_hit <- 0L

        sel <- idx[hit[seq_len(N)]]
        rf  <- dds_here[hit[N]]
        got <- got + 1L
        acc_c <- c(acc_c, cc)
        pool_acc[[got]] <- sort(sel)
        rows[[got]] <- data.frame(
          donor_idx   = got,
          centre_cell = cc,
          n_cells     = N,
          r_final     = rf,
          mult        = if (r0 > 0) rf / r0 else NA_real_,
          # From the LATTICE, never as mult^-2: fill is a lattice ratio, so that
          # relation is the Gauss-circle approximation (10.2% off at N = 41) and
          # is out of range whenever R_final < r0, since fill <= 1 < mult^-2.
          fill        = N / sum(dds_here <= rf + 1e-9),
          donor_tier  = tier
        )
        tier_used <- c(tier_used, tier)
      }
    }

    if (got == 0L) {
      return(list(pa_uid = pa$pa_uid[i], cells = list(), donor = NULL,
                  drawn = drawn, got = 0L))
    }
    dn <- bind_rows(rows[seq_len(got)])
    dn$pa_uid  <- pa$pa_uid[i]
    dn$unit_id <- pa$pa_uid[i] * 101L + dn$donor_idx
    list(pa_uid = pa$pa_uid[i], cells = pool_acc[seq_len(got)], donor = dn,
         drawn = drawn, got = got)
  }

  # LPT bin packing on cost ~ N, so one 125,356-cell PA does not sit alone in a
  # chunk while the rest finish. mc.preschedule = FALSE then dispatches
  # dynamically on top of that.
  ord <- order(pa$n_pixels_eligible, decreasing = TRUE)
  load_ <- numeric(DONOR_CHUNKS)
  assign_ <- integer(nrow(pa))
  for (i in ord) {
    b <- which.min(load_)
    assign_[i] <- b
    load_[b] <- load_[b] + pa$n_pixels_eligible[i]
  }
  chunks <- split(seq_len(nrow(pa)), assign_)
  cat(sprintf("  %d chunks | max/min chunk cost %.2fx | cores %d\n",
              length(chunks), max(load_) / min(load_), CORES))

  dir.create(paths$padonors_chunks, recursive = TRUE, showWarnings = FALSE)
  unlink(file.path(paths$padonors_chunks, "chunk_*.rds"))

  run_chunk <- function(ci) {
    # Seeded from the chunk's own index, NOT from the RNG stream. This is what
    # makes the output bit-identical on 1 core or 16 and independent of dispatch
    # order; L'Ecuyer + mc.reset.stream() would tie it to the worker count.
    set.seed(DONOR_SEED + ci)
    res <- lapply(chunks[[ci]], grow_one_pa)
    out <- file.path(paths$padonors_chunks, sprintf("chunk_%04d.rds", ci))
    atomic_save_rds(res, out, compress = FALSE)
    # Return diagnostics only. A worker returning its pool would ship gigabytes
    # back through a pipe, and a forked child's first gc() already copies ~1.7 GB
    # of the parent because R's mark phase writes into every inherited header.
    data.frame(chunk = ci, n_pa = length(res),
               n_donors = sum(vapply(res, `[[`, integer(1), "got")),
               n_drawn = sum(vapply(res, `[[`, integer(1), "drawn")),
               file = out, stringsAsFactors = FALSE)
  }

  t0 <- proc.time()
  diag_list <- mclapply(seq_along(chunks), run_chunk,
                        mc.cores = CORES, mc.preschedule = FALSE)

  # mclapply SWALLOWS worker failures: an erroring child returns a try-error in
  # its slot and an OOM-killed one returns NULL, and the call itself succeeds
  # either way. Reducing over a list with holes would give a quietly incomplete
  # pool, which is the worst failure mode available here.
  bad <- which(!vapply(diag_list, is.data.frame, logical(1)))
  if (length(bad) > 0L) {
    msgs <- vapply(diag_list[bad], function(z) {
      if (inherits(z, "try-error")) trimws(conditionMessage(attr(z, "condition")))
      else "NULL (worker killed)"
    }, character(1))
    stop(sprintf("%d of %d chunks failed:\n  %s", length(bad), length(chunks),
                 paste(sprintf("chunk %d: %s", bad, msgs), collapse = "\n  ")))
  }
  diags <- bind_rows(diag_list)
  cat(sprintf("  All %d chunks returned | %s donors from %s centre draws (%s)\n",
              nrow(diags), fmt_n(sum(diags$n_donors)), fmt_n(sum(diags$n_drawn)),
              elapsed_min(t0)))
}

############################
### assemble ###############
############################
{
  cat("\n=== Assembling the artifact ===\n")

  t0 <- proc.time()
  pool_cells <- vector("list", nrow(pa))
  donor_parts <- vector("list", length(chunks))
  n_drawn <- integer(nrow(pa)); n_got <- integer(nrow(pa))

  for (ci in seq_along(chunks)) {
    res <- readRDS(file.path(paths$padonors_chunks,
                             sprintf("chunk_%04d.rds", ci)))
    dparts <- vector("list", length(res))
    for (j in seq_along(res)) {
      r <- res[[j]]
      pool_cells[[r$pa_uid]] <- r$cells
      n_drawn[r$pa_uid] <- r$drawn
      n_got[r$pa_uid]   <- r$got
      dparts[[j]] <- r$donor
    }
    donor_parts[[ci]] <- bind_rows(dparts)
    rm(res, dparts); invisible(gc())
  }
  donor <- bind_rows(donor_parts); rm(donor_parts); invisible(gc())

  pa$n_centres_drawn    <- n_drawn
  pa$n_centres_accepted <- n_got
  pa$n_donors_t1 <- as.integer(table(factor(donor$pa_uid[donor$donor_tier == 1L],
                                            levels = pa$pa_uid)))
  pa$n_donors_t2 <- as.integer(table(factor(donor$pa_uid[donor$donor_tier == 2L],
                                            levels = pa$pa_uid)))
  pa$n_donors <- pa$n_donors_t1 + pa$n_donors_t2

  names(pool_cells) <- as.character(pa$wdpaid)
  names(pa_cells)   <- as.character(pa$wdpaid)

  cat(sprintf("  %s donors over %s PAs (%s)\n", fmt_n(nrow(donor)),
              fmt_n(sum(pa$n_donors > 0L)), elapsed_min(t0)))
  cat(sprintf("  Donors per PA: min %d | median %.0f | mean %.1f | at %d: %s PAs (%.1f%%)\n",
              min(pa$n_donors), median(pa$n_donors), mean(pa$n_donors), DONOR_N,
              fmt_n(sum(pa$n_donors == DONOR_N)),
              100 * mean(pa$n_donors == DONOR_N)))
  cat(sprintf("  Below the floor of %d: %s PAs (%.1f%% of PAs, %.1f%% of px)\n",
              DONOR_FLOOR, fmt_n(sum(pa$n_donors < DONOR_FLOOR)),
              100 * mean(pa$n_donors < DONOR_FLOOR),
              100 * sum(pa$n_pixels_eligible[pa$n_donors < DONOR_FLOOR]) /
                sum(pa$n_pixels_eligible)))
  cat(sprintf("  Tier 2 donors: %s (%.2f%%) over %s PAs\n",
              fmt_n(sum(pa$n_donors_t2)),
              100 * sum(pa$n_donors_t2) / max(1L, nrow(donor)),
              fmt_n(sum(pa$n_donors_t2 > 0L))))
}

############################
### donor diagnostics ######
############################
{
  cat("\n=== Donor diagnostics ===\n")

  # Overlap. 100 donors are NOT 100 independent regions: aggregate demand is
  # ~8.45x the eligible supply, so the average eligible cell appears in several
  # donors. Reported per PA rather than prevented, because the surface cannot
  # supply the separation that would prevent it.
  t0 <- proc.time()
  jac <- do.call(rbind, lapply(seq_len(nrow(pa)), function(i) {
    z <- pool_cells[[i]]
    m <- length(z)
    if (m < 2L) return(data.frame(pa_uid = pa$pa_uid[i], jaccard_mean = NA_real_,
                                  jaccard_max = NA_real_, eff_donors = as.numeric(m)))
    # All-pairs is O(m^2) set comparisons, so sample pairs, and sample fewer when
    # the sets themselves are big -- a 125,356-cell PA would otherwise dominate
    # this whole block.
    tot <- sum(lengths(z))
    u <- length(unique(unlist(z, use.names = FALSE)))
    set.seed(DONOR_SEED + i)
    npair <- if (lengths(z)[1] > 20000L) 20L else 200L
    pr <- if (m <= 20L) t(utils::combn(m, 2L)) else
      cbind(sample.int(m, npair, TRUE), sample.int(m, npair, TRUE))
    pr <- pr[pr[, 1] != pr[, 2], , drop = FALSE]
    if (nrow(pr) == 0L) {
      return(data.frame(pa_uid = pa$pa_uid[i], jaccard_mean = NA_real_,
                        jaccard_max = NA_real_, eff_donors = u / (tot / m)))
    }
    jv <- vapply(seq_len(nrow(pr)), function(k) {
      a <- z[[pr[k, 1]]]; b <- z[[pr[k, 2]]]
      ni <- n_inter_sorted(a, b)
      ni / (length(a) + length(b) - ni)
    }, numeric(1))
    data.frame(pa_uid = pa$pa_uid[i], jaccard_mean = mean(jv),
               jaccard_max = max(jv), eff_donors = u / (tot / m))
  }))
  pa <- merge(pa, jac, by = "pa_uid", sort = TRUE)
  cat(sprintf("  Jaccard between sibling donors: mean %.4f | median max %.4f (%s)\n",
              mean(pa$jaccard_mean, na.rm = TRUE),
              median(pa$jaccard_max, na.rm = TRUE), elapsed_min(t0)))
  cat(sprintf("  Effective donor count: median %.1f of %d\n",
              median(pa$eff_donors, na.rm = TRUE), DONOR_N))

  q <- function(x) quantile(x, c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE)
  cat("  mult  "); print(round(q(donor$mult), 3))
  cat("  fill  "); print(round(q(donor$fill), 3))
  cat(sprintf("  Acceptance rate (accepted/drawn): median %.3f | 5th pct %.3f\n",
              median(pa$n_centres_accepted / pmax(1L, pa$n_centres_drawn)),
              quantile(pa$n_centres_accepted / pmax(1L, pa$n_centres_drawn), 0.05)))
  cat("  NOTE: mult and fill are observed ONLY conditional on acceptance, so a PA\n")
  cat("        whose candidates were mostly rejected can still show mult ~ 1. The\n")
  cat("        acceptance rate is the statistic that carries that information.\n")
}

############################
### verification ###########
############################
{
  cat("\n=== Verification ===\n")

  # Internal consistency: with one artifact there is no second file to
  # cross-check against, so these replace it.
  if (!identical(names(pool_cells), as.character(pa$wdpaid))) {
    stop("pool_cells names do not match pa$wdpaid in order.")
  }
  if (sum(lengths(pool_cells)) != nrow(donor)) {
    stop(sprintf("nrow(donor) = %s but sum(lengths(pool_cells)) = %s.",
                 fmt_n(nrow(donor)), fmt_n(sum(lengths(pool_cells)))))
  }
  bad_len <- which(vapply(seq_len(nrow(pa)), function(i) {
    z <- pool_cells[[i]]
    length(z) > 0L && !all(lengths(z) == pa$n_pixels_eligible[i])
  }, logical(1)))
  if (length(bad_len) > 0L) {
    stop(sprintf("%s PAs have a donor whose cell count differs from N.",
                 fmt_n(length(bad_len))))
  }
  if (!all(lengths(pa_cells) == pa$n_pixels_eligible)) {
    stop("pa_cells lengths disagree with n_pixels_eligible.")
  }
  cat("  PASS: lengths, names and donor counts internally consistent.\n")

  # Donor invariants with power. Dropped from an earlier draft: "no donor cell
  # coincides with its own PA" is true by construction (eligibility implies
  # ever_pa == 0, every PA pixel has ever_pa == 1), and an assertion that
  # fill == mult^-2 would fail on correct output.
  if (any(donor$fill > 1 + 1e-9)) stop("fill exceeds 1.")
  if (any(donor$r_final > DONOR_RMAX_MULT * sqrt(donor$n_cells / pi) + 1e-9)) {
    stop("r_final exceeds the radius cap.")
  }
  cat("  PASS: fill <= 1 and r_final within the cap.\n")

  set.seed(11)
  chk <- sample(which(pa$n_donors >= 2L), min(300L, sum(pa$n_donors >= 2L)))
  dup <- vapply(chk, function(i) {
    z <- pool_cells[[i]]
    anyDuplicated(vapply(z, function(v) paste0(v[1], "_", v[length(v)], "_", sum(v)),
                         character(1))) > 0L
  }, logical(1))
  if (any(dup)) stop(sprintf("%d sampled PAs have duplicate donor cell sets.",
                             sum(dup)))
  cat(sprintf("  PASS: no duplicate donor sets in %d sampled pools.\n", length(chk)))

  # The eligibility join, tested from the other side: no donor cell may fall in
  # ANY PA footprint.
  pa_all <- sort(unlist(pa_cells, use.names = FALSE))
  samp <- unlist(lapply(sample(which(pa$n_donors > 0L), min(500L, nrow(pa))),
                        function(i) pool_cells[[i]][[1]]), use.names = FALSE)
  jj <- findInterval(as.double(samp), as.double(pa_all), checkSorted = FALSE,
                     checkNA = FALSE)
  inpa <- sum(jj >= 1L & pa_all[pmax(jj, 1L)] == samp)
  if (inpa > 0L) stop(sprintf("%s sampled donor cells fall inside a PA.",
                              fmt_n(inpa)))
  cat(sprintf("  PASS: 0 of %s sampled donor cells fall in any PA footprint.\n",
              fmt_n(length(samp))))

  # Keys.
  if (anyDuplicated(donor$unit_id)) stop("unit_id is not unique.")
  if (any(donor$unit_id != donor$pa_uid * 101L + donor$donor_idx)) {
    stop("unit_id does not invert.")
  }
  if (max(donor$unit_id) > 2147483647) stop("unit_id overflows int32.")
  cat(sprintf("  PASS: unit_id unique, invertible, max %s.\n",
              fmt_n(max(donor$unit_id))))

  # Grid integrity: no wraparound across row boundaries. A donor cell must sit
  # in the occupied column band, and its row must be within R_MAX of the centre.
  col_of <- function(c0) (c0 - 1L) %% grid_ncols
  bandv <- range(col_of(unlist(pa_cells, use.names = FALSE)))
  wrapbad <- sum(vapply(sample(which(pa$n_donors > 0L), min(500L, nrow(pa))),
                        function(i) {
                          v <- pool_cells[[i]][[1]]
                          cc <- donor$centre_cell[donor$pa_uid == pa$pa_uid[i]][1]
                          rr <- DONOR_RMAX_MULT * sqrt(length(v) / pi) + 2
                          sum(abs(col_of(v) - col_of(cc)) > rr)
                        }, numeric(1)))
  if (wrapbad > 0L) {
    stop(sprintf("%s donor cells sit outside the centre's column window ",
                 fmt_n(wrapbad)), "-- offset arithmetic wrapped a grid row.")
  }
  cat(sprintf("  PASS: no row wraparound (PA columns span %d-%d of %d).\n",
              bandv[1], bandv[2], grid_ncols))
}

############################
### write ##################
############################
{
  cat("\n=== Writing ===\n")

  spec <- list(
    script            = "code/paurban.data.padonors.R",
    built             = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    source            = paths$unmatched,
    source_md5        = if (file.exists(paths$unmatched_manifest))
                          readRDS(paths$unmatched_manifest)$source_md5 else NA,
    n_universe        = n_universe,
    mask              = paste(
      "complete.cases(biome_raster, country_rast, mlist) &",
      "!(pa_year_designated > 2020 %in% TRUE) &",
      "!(pa_year_designated <= 2000 %in% TRUE) &",
      "!((treat == 0 & buffer_5km == 1) %in% TRUE) & !is.na(admin1_id)"),
    donor_eligibility = "keep & treat == 0 & ever_pa == 0 & buffer_5km == 0",
    eligible_cells    = length(ecell),
    eligible_digest   = sum(as.numeric(ecell) %% 2147483647) %% 2147483647,
    wdpaid_leak_share = wdpaid_leak,
    unit              = paste(
      "THE PA. n_pixels_eligible is the PA's TOTAL eligible footprint across all",
      "its strata; stratum_id is the stratum holding the most of it; tier-1",
      "centres are drawn stratified over the PA's strata in proportion to pixels.",
      "1,724 PAs span 2-6 strata (46.8% of eligible treated pixels)."),
    grid              = list(ncols = grid_ncols, nrows = grid_nrows,
                             xmin = grid_xmin, ymax = grid_ymax, res = grid_res),
    cell_index        = "GHSL cell_id = cellFromXY(ghsl_grid(), cbind(x+500, y-500)); NOT pixel_id",
    params            = list(N_DONORS = DONOR_N, RMAX_MULT = DONOR_RMAX_MULT,
                             SEP_CELLS = DONOR_SEP_CELLS, FLOOR = DONOR_FLOOR,
                             MAX_TRIES = DONOR_MAX_TRIES,
                             PA_TRIES = DONOR_PA_TRIES, SEED = DONOR_SEED,
                             CHUNKS = DONOR_CHUNKS),
    caveats           = c(
      "fill is a LATTICE ratio and is NOT mult^-2 (Gauss-circle approximation; 10.2% off at N=41).",
      "mult/fill carry no signal where r0 < 1 cell, i.e. N <= 3.",
      "100 donors are NOT 100 independent regions: see jaccard_* and eff_donors.",
      "Donors are stratum-matched AT THE CENTRE ONLY; interiors may cross biome and country.",
      "Donors are matched on stratum and area only, not on the eight matching covariates.",
      "ever_pa == 0 is not 'never protected': see wdpaid_leak_share.",
      "Acceptance is a threshold on local eligible density, so accepted centres sit away from protected land and its collar."
    )
  )

  pa_strata <- lapply(frag_by_pa, function(z) sort(unique(as.integer(z$skey))))
  names(pa_strata) <- as.character(pa$wdpaid)
  obj <- list(spec = spec, pa = pa, donor = donor, pa_strata = pa_strata,
              pa_cells = pa_cells, pool_cells = pool_cells)

  cat(sprintf("  In memory: %.2f GB | cells stored: %s\n",
              as.numeric(object.size(obj)) / 1024^3,
              fmt_n(sum(lengths(pa_cells)) + sum(vapply(pool_cells,
                    function(z) sum(lengths(z)), numeric(1))))))

  # Uncompressed: measured ~11x faster to read than xz and ~2x than gzip, for an
  # artifact every downstream stage opens.
  t0 <- proc.time()
  atomic_save_rds(obj, paths$padonors, compress = FALSE)
  cat(sprintf("  %s (%.2f GB, %s)\n", paths$padonors,
              file.size(paths$padonors) / 1024^3, elapsed_min(t0)))
  write_artifact_manifest(
    paths$padonors,
    producer = "code/paurban.data.padonors.R",
    inputs = list(
      unmatched = unmatched_fingerprint,
      matching_manifest = file_fingerprint(paths$pathreat_matching_manifest,
                                           "md5")
    ),
    contract = list(
      n_pa = nrow(pa), n_donor = nrow(donor),
      donor_n = DONOR_N, donor_floor = DONOR_FLOOR,
      support_years = outcome_years
    )
  )

  # Everything a reader of this CSV alone could get wrong. Each clause is here
  # because the first draft of it got that clause wrong -- and every number is
  # COMPUTED, because hardcoding the ones measured on this run is how a header goes
  # stale the first time a parameter changes.
  n_stored <- sum(lengths(pa_cells)) +
    sum(vapply(pool_cells, function(z) sum(lengths(z)), numeric(1)))
  tiny  <- pa$n_pixels_eligible <= 3L
  bigpa <- pa$n_pixels_eligible > 1000L
  px    <- sum(pa$n_pixels_eligible)
  hdr <- paste0(
    "# paurban.data.padonors.R | PA-level donor pool feasibility. ",
    "n_pixels_eligible is the POST-MASK footprint; raw treat==1 counts are larger, ",
    "and PAs with zero eligible pixels are absent here by construction. ",
    "DO NOT take an unweighted median of anything in this file: ",
    sprintf("%.0f%% of PAs are 1-3 px and hold %.1f%% of the pixel mass, while %s PAs (>1000 px) hold %.1f%% of it. ",
            100 * mean(tiny), 100 * sum(pa$n_pixels_eligible[tiny]) / px,
            fmt_n(sum(bigpa)), 100 * sum(pa$n_pixels_eligible[bigpa]) / px),
    sprintf("eff_donors has a pooled median of %.1f and a median of %.1f among those %s -- ",
            median(pa$eff_donors, na.rm = TRUE),
            median(pa$eff_donors[bigpa], na.rm = TRUE), fmt_n(sum(bigpa))),
    "read it by size band or weight by n_pixels_eligible. ",
    "jaccard_* and eff_donors compare a PA's donors TO EACH OTHER only; separately, ",
    sprintf("%s stored cells over a %s-cell surface (%.1fx) means the average eligible ",
            fmt_n(n_stored), fmt_n(length(ecell)), n_stored / length(ecell)),
    "cell also appears in several donors of OTHER PAs, which no column here shows. ",
    "mult/fill are conditional on acceptance -- read ",
    "n_centres_accepted/n_centres_drawn alongside them, and both are meaningless ",
    "where r0 < 1 cell (N <= 3). ",
    sprintf("%.2f%% of donor cells carry an uppercase WDPAID (marine-realm or ",
            100 * wdpaid_leak),
    "non-designated PAs that the lowercase key misses)."
  )
  rep_cols <- c("pa_uid", "wdpaid", "pa_year_designated", "n_pixels_eligible",
                "size", "stratum_id", "gid_0", "n_strata", "n_countries",
                "share_in_home_stratum", "n_donors", "n_donors_t1", "n_donors_t2",
                "n_centres_drawn", "n_centres_accepted", "jaccard_mean",
                "jaccard_max", "eff_donors",
                grep("^(n_pre|n_post|usable)_", names(pa), value = TRUE))
  dir.create(dirname(paths$padonors_report), recursive = TRUE, showWarnings = FALSE)
  report_tmp <- tempfile(pattern = paste0(".", basename(paths$padonors_report), "."),
                         tmpdir = dirname(paths$padonors_report), fileext = ".csv")
  writeLines(hdr, report_tmp)
  suppressWarnings(write.table(pa[, rep_cols], report_tmp, sep = ",",
                               row.names = FALSE, qmethod = "double",
                               append = TRUE))
  atomic_rename(report_tmp, paths$padonors_report)
  cat(sprintf("  %s (%.1f KB)\n", paths$padonors_report,
              file.size(paths$padonors_report) / 1024))
}

############################
### summary ################
############################
{
  cat("\n=== PADONORS SUMMARY ===\n")
  cat(sprintf("  PAs:            %s\n", fmt_n(nrow(pa))))
  cat(sprintf("  Eligible px:    %s\n", fmt_n(sum(pa$n_pixels_eligible))))
  cat(sprintf("  Donors:         %s\n", fmt_n(nrow(donor))))
  cat(sprintf("  Cells stored:   %s\n", fmt_n(sum(lengths(pa_cells)) +
    sum(vapply(pool_cells, function(z) sum(lengths(z)), numeric(1))))))
  cat(sprintf("  Artifact:       %.2f GB\n", file.size(paths$padonors) / 1024^3))
  cat(sprintf("  Total:          %s\n", elapsed_min(t_start)))
  cat("\nDone.\n")
}
