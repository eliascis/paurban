##############################################################
### paurban.data.deposit.restore.R ###########################
### Restore the WDPA attributes of the deposited panels ######
##############################################################
#
# Purpose: The public data deposit carries the PA-level panel and the
#          settlement-growth pair panel without four attributes of the World
#          Database on Protected Areas (WDPA), whose terms do not permit
#          redistribution: the IUCN management class, the ownership type, the
#          GIS area and the size class. This script rebuilds them from a WDPA
#          download and writes them back, so that the two files equal the ones
#          the analysis was run on. It verifies the result against checksums
#          and category counts shipped with the deposit.
#
#          The attributes follow the sister project pathreat exactly: polygons
#          of the February 2026 release that are terrestrial and designated
#          (pathreat.data.wdpa.union.R), the first record of each site, and
#          the class definitions of pathreat.data.wdpa.R.
#
#          Run without a WDPA download on files that already carry the
#          attributes, it only verifies them. With
#          PAURBAN_DEPOSIT_WRITE_CHECKS=1 it writes the reference checks from
#          such files instead; that mode builds the deposit.
#
# Input:   data/store/paurban.data.papanel.parquet
#          data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#          data/store/paurban.data.deposit.checks.csv
#          data/store/paurban.data.deposit.columns.csv
#          the WDPA geodatabase named by the environment variable
#          PAURBAN_WDPA_GDB (layer PAURBAN_WDPA_LAYER, default
#          WDPA_poly_Feb2026)
#
# Output:  the two panels above, with the attribute columns restored in their
#          original positions, and the PA panel's manifest
#

source("code/paurban.config.R")

t_start <- proc.time()

############################
### settings ###############
############################
{
  PAIR_PATH    <- file.path(paths$store_dir,
                            "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  CHECKS_PATH  <- file.path(paths$store_dir, "paurban.data.deposit.checks.csv")
  COLUMNS_PATH <- file.path(paths$store_dir, "paurban.data.deposit.columns.csv")

  # The WDPA attributes each artifact carries.
  WDPA_COLS <- list(
    papanel   = c("iucn_class", "size", "size_class"),
    pairpanel = c("iucn_class", "own_type", "size", "size_class")
  )
  # The pair panel also carries a hash of its ownership lookup. It is not a
  # WDPA attribute, but it is constant and travels with own_type.
  LOOKUP_COL <- "own_type_lookup_md5"

  WRITE_CHECKS <- strict_env_flag("PAURBAN_DEPOSIT_WRITE_CHECKS")
  WDPA_GDB     <- Sys.getenv("PAURBAN_WDPA_GDB", "")
  WDPA_LAYER   <- Sys.getenv("PAURBAN_WDPA_LAYER", "WDPA_poly_Feb2026")

  for (f in c(paths$papanel, PAIR_PATH)) {
    if (!file.exists(f)) stop("Not found: ", f)
  }
}

############################
### helpers ################
############################
{
  # One canonical text form per value, so a checksum does not depend on how a
  # column is stored. Doubles are written with 17 significant digits, which
  # identifies a double exactly.
  canon <- function(x) {
    if (is.double(x)) sprintf("%.17g", x) else as.character(x)
  }
  md5_of <- function(x) {
    digest::digest(paste(canon(x), collapse = "\n"), algo = "md5",
                   serialize = FALSE)
  }

  # The reference checks of one artifact: one checksum per attribute over the
  # protected areas in key order, and the number of protected areas per class.
  # A checksum per protected area would reveal the attribute, so there is none.
  checks_of <- function(pa, artifact) {
    out <- data.frame(artifact = artifact, column = NA_character_,
                      check = "n_pa", level = NA_character_,
                      value = as.character(nrow(pa)))
    for (v in WDPA_COLS[[artifact]]) {
      out <- rbind(out, data.frame(artifact = artifact, column = v,
                                   check = "md5", level = NA_character_,
                                   value = md5_of(pa[[v]])))
      if (!is.double(pa[[v]])) {
        tab <- table(as.character(pa[[v]]), useNA = "ifany")
        out <- rbind(out, data.frame(artifact = artifact, column = v,
                                     check = "count", level = names(tab),
                                     value = as.character(as.integer(tab))))
      }
    }
    out
  }

  # Protected-area rows of the PA panel, one per protected area, in key order.
  papanel_pa_rows <- function(cols) {
    first_year <- min(PAPANEL_YEARS)
    d <- open_dataset(paths$papanel) %>%
      filter(arm == 1L, year == first_year) %>%
      select(all_of(c("pa_uid", "wdpaid", cols))) %>%
      collect() %>%
      as.data.frame()
    assert_unique(d$pa_uid, "protected areas of the PA panel")
    d[order(d$pa_uid), , drop = FALSE]
  }

  # The same for the pair panel. Both arms carry the protected area's values.
  pair_pa_rows <- function(cols) {
    d <- read_fst(PAIR_PATH, columns = c("pair_id", "arm", "wdpaid", cols))
    d <- d[d$arm == 1L, , drop = FALSE]
    d <- d[!duplicated(d$pair_id), setdiff(names(d), "arm"), drop = FALSE]
    d[order(d$pair_id), , drop = FALSE]
  }

  compare_checks <- function(got, want, artifact) {
    want <- want[want$artifact == artifact & want$check != "value", ,
                 drop = FALSE]
    key <- function(d) paste(d$column, d$check, d$level, sep = "|")
    m <- merge(data.frame(key = key(want), want = want$value),
               data.frame(key = key(got), got = got$value),
               by = "key", all = TRUE)
    bad <- m[is.na(m$want) | is.na(m$got) | m$want != m$got, , drop = FALSE]
    if (nrow(bad) > 0L) {
      cat(sprintf("  %s: %d of %d checks differ from the deposit.\n", artifact,
                  nrow(bad), nrow(m)))
      show <- bad[grepl("\\|(count|n_pa)\\|", bad$key), , drop = FALSE]
      if (nrow(show) > 0L) print(utils::head(show, 30L), row.names = FALSE)
      stop("The restored attributes of the ", artifact, " differ from the ",
           "deposited reference.\n  The reference was built from the WDPA ",
           "release of February 2026; a later release changes attributes of ",
           "some protected areas.")
    }
    cat(sprintf("  PASS: %s -- %d checks agree with the deposit.\n", artifact,
                nrow(m)))
    invisible(TRUE)
  }
}

############################
### state ##################
############################
{
  cat("=== Restoring WDPA attributes of the deposited panels ===\n")

  panel_names <- names(open_dataset(paths$papanel)$schema)
  pair_names  <- fst::metadata_fst(PAIR_PATH)$columnNames
  has <- list(
    papanel   = WDPA_COLS$papanel %in% panel_names,
    pairpanel = c(WDPA_COLS$pairpanel, LOOKUP_COL) %in% pair_names
  )
  for (a in names(has)) {
    if (any(has[[a]]) && !all(has[[a]])) {
      stop("The ", a, " carries some WDPA attribute columns but not all. ",
           "Start again from the deposited file.")
    }
  }
  has <- vapply(has, all, logical(1))
  cat(sprintf("  PA panel:   attributes %s\n",
              if (has[["papanel"]]) "present" else "absent"))
  cat(sprintf("  pair panel: attributes %s\n",
              if (has[["pairpanel"]]) "present" else "absent"))
}

############################
### write the checks #######
############################
if (WRITE_CHECKS) {
  cat("\n=== Writing the reference checks ===\n")
  if (!all(has)) {
    stop("The reference checks are written from files that carry the ",
         "attributes; at least one of the two panels does not.")
  }
  pa_panel <- papanel_pa_rows(WDPA_COLS$papanel)
  pa_pair  <- pair_pa_rows(c(WDPA_COLS$pairpanel, LOOKUP_COL))
  lookup <- unique(pa_pair[[LOOKUP_COL]])
  if (length(lookup) != 1L || is.na(lookup) || !nzchar(lookup)) {
    stop("The pair panel does not carry a single ownership lookup hash.")
  }
  checks <- rbind(
    checks_of(pa_panel, "papanel"),
    checks_of(pa_pair, "pairpanel"),
    data.frame(artifact = "pairpanel", column = LOOKUP_COL, check = "value",
               level = NA_character_, value = lookup)
  )
  col_type <- function(x) if (is.factor(x)) "factor" else typeof(x)
  panel_head <- as.data.frame(utils::head(open_dataset(paths$papanel), 1L))
  pair_head  <- read_fst(PAIR_PATH, from = 1L, to = 1L)
  columns <- rbind(
    data.frame(artifact = "papanel", position = seq_along(panel_head),
               column = names(panel_head),
               type = vapply(panel_head, col_type, "")),
    data.frame(artifact = "pairpanel", position = seq_along(pair_head),
               column = names(pair_head),
               type = vapply(pair_head, col_type, ""))
  )
  atomic_write_csv(checks, CHECKS_PATH)
  atomic_write_csv(columns, COLUMNS_PATH)
  cat(sprintf("  %s  (%d rows)\n  %s  (%d rows)\n", CHECKS_PATH, nrow(checks),
              COLUMNS_PATH, nrow(columns)))
  cat(sprintf("\nDone in %s.\n", elapsed_min(t_start)))
  quit(save = "no", status = 0L)
}

############################
### reference ##############
############################
{
  for (f in c(CHECKS_PATH, COLUMNS_PATH)) {
    if (!file.exists(f)) {
      stop("Not found: ", f, "\n  It ships with the data deposit.")
    }
  }
  checks  <- utils::read.csv(CHECKS_PATH, stringsAsFactors = FALSE,
                             colClasses = "character", na.strings = "NA")
  columns <- utils::read.csv(COLUMNS_PATH, stringsAsFactors = FALSE)
  lookup  <- checks$value[checks$artifact == "pairpanel" &
                            checks$column == LOOKUP_COL &
                            checks$check == "value"]
  if (length(lookup) != 1L) stop("The checks carry no ownership lookup hash.")
}

############################
### verify only ############
############################
if (all(has)) {
  cat("\n=== Both panels carry the attributes: verifying ===\n")
  compare_checks(checks_of(papanel_pa_rows(WDPA_COLS$papanel), "papanel"),
                 checks, "papanel")
  compare_checks(checks_of(pair_pa_rows(WDPA_COLS$pairpanel), "pairpanel"),
                 checks, "pairpanel")
  cat(sprintf("\nNothing to restore. Done in %s.\n", elapsed_min(t_start)))
  quit(save = "no", status = 0L)
}

############################
### read the WDPA ##########
############################
{
  cat("\n=== Reading the WDPA attribute table ===\n")
  if (!nzchar(WDPA_GDB) || !file.exists(WDPA_GDB)) {
    stop("Set PAURBAN_WDPA_GDB to the WDPA geodatabase, for example\n",
         "  PAURBAN_WDPA_GDB=/path/to/WDPA_Feb2026_Public.gdb\n",
         "The reference is the public release of February 2026, available ",
         "from protectedplanet.net or, once replaced there, on request from ",
         "UNEP-WCMC.")
  }
  cat(sprintf("  %s, layer %s (several minutes)\n", WDPA_GDB, WDPA_LAYER))
  t0 <- proc.time()
  wdpa <- terra::vect(WDPA_GDB, layer = WDPA_LAYER, what = "attributes")
  need <- c("SITE_ID", "IUCN_CAT", "GIS_AREA", "OWN_TYPE", "REALM", "STATUS",
            "ISO3")
  miss <- setdiff(need, names(wdpa))
  if (length(miss) > 0L) {
    stop("The WDPA layer lacks: ", paste(miss, collapse = ", "))
  }
  cat(sprintf("  %s records read in %s\n", fmt_n(nrow(wdpa)), elapsed_min(t0)))

  # pathreat.data.wdpa.union.R: terrestrial, designated, and without the
  # records of China and India, which pathreat takes from restricted layers.
  # No protected area of these panels comes from those layers.
  wdpa <- wdpa[wdpa$REALM == "Terrestrial" & wdpa$STATUS == "Designated" &
                 !(wdpa$ISO3 %in% c("CHN", "IND")), need[1:4], drop = FALSE]
  wdpa$wdpaid <- as.integer(wdpa$SITE_ID)

  # pathreat.data.wdpa.R: the first record of a site carries its attributes.
  site <- wdpa[!duplicated(wdpa$wdpaid), , drop = FALSE]
  site$iucn_class <- dplyr::case_when(
    site$IUCN_CAT %in% c("Ia", "Ib", "II", "III", "IV") ~ "Strict protection",
    site$IUCN_CAT %in% c("V", "VI")                      ~ "Less strict",
    !is.na(site$IUCN_CAT)                                 ~ "Not Reported",
    TRUE                                                  ~ NA_character_
  )
  site$size <- site$GIS_AREA
  site$size_class <- dplyr::case_when(
    site$size <   10                     ~ "class 1",
    site$size >=  10 & site$size <  500  ~ "class 2",
    site$size >= 500 & site$size < 2000  ~ "class 3",
    site$size >= 2000                    ~ "class 4",
    TRUE                                 ~ NA_character_
  )
  cat(sprintf("  %s terrestrial designated records, %s sites\n",
              fmt_n(nrow(wdpa)), fmt_n(nrow(site))))

  # Attributes of a set of sites, in the order asked for.
  site_attributes <- function(wdpaid, cols, label) {
    i <- match(wdpaid, site$wdpaid)
    if (anyNA(i)) {
      stop(sprintf("%s of %s protected areas of the %s are not in the WDPA layer.",
                   fmt_n(sum(is.na(i))), fmt_n(length(i)), label))
    }
    site[i, cols, drop = FALSE]
  }
}

############################
### pair panel #############
############################
if (!has[["pairpanel"]]) {
  cat("\n=== Pair panel ===\n")
  pa <- pair_pa_rows(character(0))
  att <- site_attributes(pa$wdpaid, c("iucn_class", "size", "size_class"),
                         "pair panel")

  # Ownership as the pair-panel stage attaches it: every record of a site must
  # agree, and the eight categories of the WDPA must all occur.
  own <- unique(wdpa[wdpa$wdpaid %in% pa$wdpaid, c("wdpaid", "OWN_TYPE")])
  if (anyDuplicated(own$wdpaid) || !all(pa$wdpaid %in% own$wdpaid)) {
    stop("WDPA ownership does not map uniquely for the protected areas of ",
         "the pair panel.")
  }
  att$own_type <- as.character(own$OWN_TYPE[match(pa$wdpaid, own$wdpaid)])
  if (anyNA(att$own_type) ||
      !setequal(unique(att$own_type), wdpa_ownership_levels)) {
    stop("Ownership values differ from the eight-category WDPA contract.")
  }
  compare_checks(checks_of(att, "pairpanel"), checks, "pairpanel")

  pan <- read_fst(PAIR_PATH)
  i <- match(pan$pair_id, pa$pair_id)
  if (anyNA(i)) stop("A pair-panel row has no protected-area attributes.")
  for (v in WDPA_COLS$pairpanel) pan[[v]] <- att[[v]][i]
  pan[[LOOKUP_COL]] <- lookup
  want <- columns$column[columns$artifact == "pairpanel"]
  if (!setequal(want, names(pan))) {
    stop("The restored pair panel does not have the deposited column set.")
  }
  pan <- pan[want]
  atomic_write_fst(pan, PAIR_PATH)
  cat(sprintf("  %s rows x %d columns -> %s\n", fmt_n(nrow(pan)), ncol(pan),
              PAIR_PATH))
  rm(pan, i, att, own, pa); invisible(gc())
}

############################
### PA panel ###############
############################
if (!has[["papanel"]]) {
  cat("\n=== PA panel ===\n")
  pa <- papanel_pa_rows(character(0))
  att <- site_attributes(pa$wdpaid, WDPA_COLS$papanel, "PA panel")
  compare_checks(checks_of(att, "papanel"), checks, "papanel")

  # The classes are factors on this panel, with the levels in sorted order.
  for (v in c("iucn_class", "size_class")) att[[v]] <- factor(att[[v]])
  want <- columns$column[columns$artifact == "papanel"]
  if (!setequal(want, c(panel_names, WDPA_COLS$papanel))) {
    stop("The restored PA panel would not have the deposited column set.")
  }
  put <- WDPA_COLS$papanel[order(match(WDPA_COLS$papanel, want))]

  # Rewritten one row group at a time: every unit of a protected area, the
  # area itself and its pseudo-PAs, carries the area's attributes. The existing
  # columns pass through as Arrow columns and keep their types.
  reader <- ParquetFileReader$create(paths$papanel)
  n_groups <- reader$num_row_groups
  temporary_path <- tempfile(pattern = paste0(".", basename(paths$papanel), "."),
                             tmpdir = dirname(paths$papanel),
                             fileext = ".parquet")
  add_columns <- function(tab) {
    i <- match(as.vector(tab$pa_uid), pa$pa_uid)
    if (anyNA(i)) stop("A PA-panel unit has no protected-area attributes.")
    for (v in put) {
      tab <- tab$AddColumn(match(v, want) - 1L,
                           arrow::field(v, arrow::infer_type(att[[v]])),
                           arrow::chunked_array(att[[v]][i]))
    }
    if (!identical(names(tab), want)) {
      stop("Restored column order differs from the deposited one.")
    }
    tab
  }
  first <- add_columns(reader$ReadRowGroup(0L))
  sink <- FileOutputStream$create(temporary_path)
  writer <- ParquetFileWriter$create(
    first$schema, sink = sink,
    properties = ParquetWriterProperties$create(
      column_names = names(first$schema), compression = "zstd",
      compression_level = 3L))
  written <- 0
  for (g in seq_len(n_groups)) {
    tab <- if (g == 1L) first else add_columns(reader$ReadRowGroup(g - 1L))
    writer$WriteTable(tab, chunk_size = nrow(tab))
    written <- written + nrow(tab)
    if (g %% 20L == 0L || g == n_groups) {
      cat(sprintf("    row group %d/%d  %s rows written\n", g, n_groups,
                  fmt_n(written)))
      invisible(gc())
    }
  }
  writer$Close(); sink$close()
  rm(first, tab, reader); invisible(gc())
  if (nrow(open_dataset(temporary_path)) != written ||
      !identical(names(open_dataset(temporary_path)$schema), want)) {
    unlink(temporary_path)
    stop("The rewritten PA panel does not read back as written.")
  }
  atomic_rename(temporary_path, paths$papanel)

  manifest_path <- artifact_manifest_path(paths$papanel)
  if (file.exists(manifest_path)) {
    manifest <- readRDS(manifest_path)
    manifest$output <- file_fingerprint(paths$papanel, "stat")
    manifest$contract$columns <- want
    atomic_save_rds(manifest, manifest_path)
  }
  cat(sprintf("  %s rows x %d columns -> %s\n", fmt_n(written), length(want),
              paths$papanel))
}

############################
### verify #################
############################
{
  cat("\n=== Verifying the restored files ===\n")
  compare_checks(checks_of(papanel_pa_rows(WDPA_COLS$papanel), "papanel"),
                 checks, "papanel")
  compare_checks(checks_of(pair_pa_rows(WDPA_COLS$pairpanel), "pairpanel"),
                 checks, "pairpanel")
  cat(sprintf("\nDone in %s.\n", elapsed_min(t_start)))
}
