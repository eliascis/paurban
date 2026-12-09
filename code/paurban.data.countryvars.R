##############################################################
### paurban.data.countryvars.R ###############################
### Country-level political-economy variables, fixed year ####
##############################################################
#
# Purpose: Build one row per country carrying every political-economy moderator
#          at a single fixed pre-treatment year, plus the time-invariant
#          supplementary indicators in to_add.csv, plus four composite indices
#          built from the moderators for use in interaction terms.
#
# Input:   data/external/TO_USE/*.csv   (nine files, nothing else)
#
# Output:  data/store/paurban.data.countryvars.fst
#          One row per gid_0 (ISO3).
#


source("code/paurban.config.R")

t_start <- proc.time()

############################
### helpers ################
############################

# Read one wide country-year file and return it long: gid_0, year, <var>.
strict_numeric <- function(x, label) {
  out <- suppressWarnings(as.numeric(x))
  raw <- trimws(as.character(x))
  bad <- !is.na(x) & nzchar(raw) & is.na(out)
  if (any(bad)) {
    example <- unique(raw[bad])[seq_len(min(3L, length(unique(raw[bad]))))]
    stop(label, " contains non-numeric value(s): ",
         paste(shQuote(example), collapse = ", "), ".")
  }
  if (any(!is.finite(out) & !is.na(out))) {
    stop(label, " contains non-finite numeric values.")
  }
  out
}

read_countryvar_long <- function(var_name, file_name) {
  path <- file.path(paths$countryvar_dir, file_name)
  if (!file.exists(path)) {
    stop("Country-variable file not found: ", path)
  }

  raw <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)

  # Strip a UTF-8 BOM if present, and drop the unnamed trailing columns some
  # of these files carry.
  names(raw) <- sub("^﻿", "", names(raw))
  unnamed <- which(!nzchar(names(raw)))
  if (length(unnamed) > 0L) {
    cat(sprintf("    note: dropping %d unnamed trailing column(s)\n",
                length(unnamed)))
    raw <- raw[, -unnamed, drop = FALSE]
  }

  # Locate the ISO3 key. `country` holds ISO3 codes in these files despite the
  # name; `ISO3` is used by to_add.csv.
  key_col <- if ("ISO3" %in% names(raw)) "ISO3" else
    if ("country" %in% names(raw)) "country" else
      stop("No ISO3 key column in ", file_name)

  keys <- trimws(as.character(raw[[key_col]]))
  is_iso3 <- grepl("^[A-Z]{3}$", keys)

  if (sum(is_iso3) < 0.9 * length(keys)) {
    stop(sprintf(
      "Column '%s' in %s does not look like ISO3 codes (%d of %d match). ",
      key_col, file_name, sum(is_iso3), length(keys)
    ), "Check the file layout.")
  }

  # Trailing blank rows are a spreadsheet-export artifact (GDP.csv has two).
  # Drop them, but say so -- silently discarding rows from a source file is
  # how a country goes missing without anyone noticing.
  if (any(!is_iso3)) {
    cat(sprintf("    note: dropping %d row(s) with a non-ISO3 key [%s]\n",
                sum(!is_iso3),
                paste(sprintf("'%s'@%d", keys[!is_iso3], which(!is_iso3)),
                      collapse = ", ")))
    raw <- raw[is_iso3, , drop = FALSE]
    keys <- keys[is_iso3]
  }
  raw[[key_col]] <- keys
  assert_unique(raw[[key_col]], paste0(file_name, " ISO3 key"))

  year_cols <- grep("^y[0-9]{4}$", names(raw), value = TRUE)
  if (length(year_cols) == 0L) {
    stop("No y#### year columns found in ", file_name)
  }

  # The whole design rests on every file carrying the baseline year. A file
  # that started later would otherwise contribute an all-NA column and read as
  # a coverage problem rather than the schema mismatch it is.
  baseline_col <- sprintf("y%d", countryvar_baseline_year)
  if (!baseline_col %in% year_cols) {
    stop(sprintf("%s has no %s column (years present: %s-%s).",
                 file_name, baseline_col, year_cols[1],
                 year_cols[length(year_cols)]))
  }

  long <- raw %>%
    select(all_of(c(key_col, year_cols))) %>%
    rename(gid_0 = all_of(key_col)) %>%
    mutate(across(all_of(year_cols),
                  ~ strict_numeric(.x, paste0(file_name, " ", cur_column())))) %>%
    pivot_longer(all_of(year_cols), names_to = "year", values_to = var_name) %>%
    mutate(year = as.integer(sub("^y", "", year)))

  # A duplicated country-year would make the join ambiguous and silently
  # multiply rows. It is an error here, because averaging duplicates would
  # hide a data problem.
  dup <- long %>% count(gid_0, year) %>% filter(n > 1L)
  if (nrow(dup) > 0L) {
    stop(sprintf("%s has %s duplicated country-year rows (e.g. %s %d).",
                 file_name, fmt_n(nrow(dup)), dup$gid_0[1], dup$year[1]))
  }

  cat(sprintf("    %-16s %3d countries x %d years (%d-%d)\n",
              var_name, n_distinct(long$gid_0), length(year_cols),
              min(long$year), max(long$year)))
  long
}

############################
### read country-year ######
############################
{
  cat("=== Reading country-year source files ===\n")
  cat(sprintf("  Baseline year: %d\n", countryvar_baseline_year))

  cv_long <- lapply(names(countryvar_files), function(v) {
    read_countryvar_long(v, countryvar_files[[v]])
  })
  names(cv_long) <- names(countryvar_files)
}

############################
### read supplementary #####
############################
{
  cat("\n=== Reading supplementary indicators (to_add.csv) ===\n")

  add_path <- file.path(paths$countryvar_dir, countryvar_extra_file)
  if (!file.exists(add_path)) {
    stop("Supplementary file not found: ", add_path)
  }

  add <- read.csv(add_path, check.names = FALSE, stringsAsFactors = FALSE)
  names(add) <- sub("^﻿", "", names(add))

  if (!"ISO3" %in% names(add)) stop("to_add.csv has no ISO3 column.")

  add <- add %>%
    rename(gid_0 = ISO3) %>%
    select(-any_of("countrycode"))
  add$gid_0 <- trimws(as.character(add$gid_0))
  if (any(!grepl("^[A-Z]{3}$", add$gid_0))) {
    stop("to_add.csv contains missing or malformed ISO3 keys.")
  }
  add <- add %>%
    mutate(across(-gid_0,
                  ~ strict_numeric(.x, paste0("to_add.csv ", cur_column()))))

  dup <- add %>% count(gid_0) %>% filter(n > 1L)
  if (nrow(dup) > 0L) {
    stop(sprintf("to_add.csv has %s duplicated ISO3 rows.", fmt_n(nrow(dup))))
  }

  observed_extra_names <- setdiff(names(add), "gid_0")
  missing_extra <- setdiff(countryvar_extra_names, observed_extra_names)
  unexpected_extra <- setdiff(observed_extra_names, countryvar_extra_names)
  if (length(missing_extra) || length(unexpected_extra)) {
    stop("to_add.csv does not match the canonical supplementary interface. ",
         "Missing: ", paste(missing_extra, collapse = ", "),
         "; unexpected: ", paste(unexpected_extra, collapse = ", "), ".")
  }
  extra_names <- countryvar_extra_names
  add <- add[, c("gid_0", extra_names), drop = FALSE]
  cat(sprintf("    %d countries x %d indicators (%s)\n",
              nrow(add), length(extra_names),
              paste(extra_names, collapse = ", ")))
}

############################
### country spine ##########
############################
{
  cat("\n=== Building country spine ===\n")

  # The union across all nine files, not the intersection: a country present in
  # only some of them belongs in the output with NA where it is missing, so the
  # gap stays visible downstream instead of being silently excluded here. The
  # panel merge is what restricts this to the countries actually in the sample.
  spine <- sort(unique(c(
    unlist(lapply(cv_long, function(d) unique(d$gid_0)), use.names = FALSE),
    add$gid_0
  )))

  country_vars <- data.frame(gid_0 = spine, stringsAsFactors = FALSE)
  cat(sprintf("  Countries in the source union: %d\n", nrow(country_vars)))
}

############################
### assign baseline year ###
############################
{
  cat("\n=== Assigning values at the baseline year ===\n")

  for (i in seq_along(cv_long)) {
    v       <- names(cv_long)[i]
    out_col <- countryvar_names[i]

    at_baseline <- cv_long[[v]] %>%
      filter(year == countryvar_baseline_year) %>%
      select(gid_0, all_of(v)) %>%
      rename(!!out_col := all_of(v))

    # One row per country at a single year, by construction -- but the per-file
    # duplicate check above is on (country, year), so assert the collapsed form
    # too rather than trusting the join not to multiply rows.
    assert_unique(at_baseline$gid_0, sprintf("%s baseline gid_0", v))

    n_before <- nrow(country_vars)
    country_vars <- country_vars %>% left_join(at_baseline, by = "gid_0")
    if (nrow(country_vars) != n_before) {
      stop(sprintf("Joining %s changed the country count: %s -> %s.",
                   v, fmt_n(n_before), fmt_n(nrow(country_vars))))
    }

    cat(sprintf("  %-20s %3d of %d countries have a %d value (%.1f%%)\n",
                out_col, sum(!is.na(country_vars[[out_col]])),
                nrow(country_vars), countryvar_baseline_year,
                100 * mean(!is.na(country_vars[[out_col]]))))
  }
}

############################
### supplementary join #####
############################
{
  cat("\n=== Joining supplementary indicators ===\n")

  n_before <- nrow(country_vars)
  country_vars <- country_vars %>% left_join(add, by = "gid_0")
  if (nrow(country_vars) != n_before) {
    stop("Joining to_add.csv changed the country count.")
  }

  for (v in extra_names) {
    cat(sprintf("  %-20s %3d of %d countries (%.1f%%)\n", v,
                sum(!is.na(country_vars[[v]])), nrow(country_vars),
                100 * mean(!is.na(country_vars[[v]]))))
  }
}

############################
### composite indices ######
############################
#
# The raw moderators cannot be entered jointly -- see countryvar_index_defs in
# paurban.config.R for the collinearity that motivates these four and for
# why the political block stays split in two rather than collapsing to one.
# This block only implements the spec; the reasoning lives there.
#
# STANDARDIZATION BASE: z-scores are taken over every country in the source
# union that carries the variable, NOT over the study sample -- this script
# deliberately cannot see the sample. The indices are therefore in world-sd
# units. Note this is not a pure rescaling: an index is a MEAN of z-scores, so
# a different base changes the relative weight each component receives, not
# just the units. Re-standardizing over the estimation sample is therefore a
# legitimate alternative that gives a genuinely different index -- but measured
# against the 107 sample countries it barely moves: r = 1.0000 for POL_cap and
# POL_rule, 0.9993 for DEV, 0.9980 for PRESS. The choice is not load-bearing.
{
  cat("\n=== Building composite indices ===\n")

  zs <- function(x) {
    sx <- sd(x, na.rm = TRUE)
    if (!is.finite(sx) || sx <= 0) {
      stop("Cannot standardize a moderator with zero/undefined dispersion.")
    }
    (x - mean(x, na.rm = TRUE)) / sx
  }

  # Transform before standardizing, on a copy: the logged variable is an input
  # to an index, not an output column. GDP2000 stays in levels in the artifact.
  index_source <- country_vars
  for (v in countryvar_log_vars) {
    if (!v %in% names(index_source)) {
      stop("countryvar_log_vars names a column that does not exist: ", v)
    }
    if (any(index_source[[v]] <= 0, na.rm = TRUE)) {
      stop(sprintf("%s has non-positive values; it cannot be logged.", v))
    }
    index_source[[v]] <- log(index_source[[v]])
    cat(sprintf("  logged before standardizing: %s\n", v))
  }

  for (ix in countryvar_index_names) {
    spec  <- countryvar_index_defs[[ix]]
    comps <- names(spec)

    absent <- setdiff(comps, names(index_source))
    if (length(absent) > 0L) {
      stop(sprintf("Index %s names %d column(s) that do not exist: %s",
                   ix, length(absent), paste(absent, collapse = ", ")))
    }

    Z <- vapply(comps,
                function(v) spec[[v]] * zs(index_source[[v]]),
                numeric(nrow(index_source)))

    # A country short ANY component gets NA, not the mean of the ones it has.
    # Averaging over what is present would silently give that country a
    # differently-defined index and hide the gap behind a plausible number.
    keep <- complete.cases(Z)
    val  <- rep(NA_real_, nrow(index_source))
    val[keep] <- rowMeans(Z[keep, , drop = FALSE])

    country_vars[[ix]] <- val

    cat(sprintf("  %-9s = mean of %d z-scores [%s]  ->  %3d countries (%.1f%%)\n",
                ix, length(comps),
                paste(sprintf("%s%s", ifelse(spec > 0, "+", "-"), comps),
                      collapse = ", "),
                sum(keep), 100 * mean(keep)))
  }

  # An index must be NA exactly where a component is NA -- nowhere else, and
  # nowhere less. This catches a sign vector or a transform silently producing
  # NaN (log of a negative, 0/0) rather than propagating the input's NA.
  for (ix in countryvar_index_names) {
    comps    <- names(countryvar_index_defs[[ix]])
    expected <- !complete.cases(index_source[, comps, drop = FALSE])
    if (!identical(is.na(country_vars[[ix]]), expected)) {
      stop(sprintf("%s is NA in %d rows but its components are incomplete in %d.",
                   ix, sum(is.na(country_vars[[ix]])), sum(expected)))
    }
  }
  cat("  PASS: every index is NA exactly where a component is missing.\n")

  cat("\n  Correlations among the indices (source union, unweighted):\n")
  ci <- round(cor(country_vars[countryvar_index_names],
                  use = "pairwise.complete.obs"), 2)
  ci[upper.tri(ci, diag = TRUE)] <- NA
  print(ci, na.print = "")
}

############################
### validate ###############
############################
{
  cat("\n=== Validation ===\n")

  assert_unique(country_vars$gid_0, "countryvars gid_0")
  cat(sprintf("  PASS: exactly one row per country (%d).\n",
              nrow(country_vars)))

  absent <- setdiff(countryvar_interface_names, names(country_vars))
  if (length(absent) > 0L) {
    stop("Expected columns absent from the output: ",
         paste(absent, collapse = ", "))
  }
  cat(sprintf("  PASS: all %d moderator and %d supplementary columns present.\n",
              length(countryvar_names), length(extra_names)))

  # Countries short on a moderator drop out of any specification using it.
  # Name them -- a silent sample loss is the kind of thing that only surfaces
  # when results look odd. Coverage RELATIVE TO THE STUDY SAMPLE is reported
  # by paurban.data.papanel.R at the merge: that is a property of the join, and
  # this script deliberately cannot see the sample.
  n_missing <- rowSums(is.na(country_vars[countryvar_names]))
  incomplete <- data.frame(gid_0 = country_vars$gid_0, n_missing = n_missing)
  incomplete <- incomplete[incomplete$n_missing > 0L, , drop = FALSE]
  incomplete <- incomplete[order(-incomplete$n_missing, incomplete$gid_0), ]

  cat(sprintf("\n  %d of %d countries are short at least one moderator at %d:\n",
              nrow(incomplete), nrow(country_vars), countryvar_baseline_year))
  if (nrow(incomplete) > 0L) {
    print(head(incomplete, 20), row.names = FALSE)
  }

  n_complete <- sum(n_missing == 0L)
  cat(sprintf("\n  Countries complete on all %d moderators: %d (%.1f%%)\n",
              length(countryvar_names), n_complete,
              100 * n_complete / nrow(country_vars)))
}

############################
### save ###################
############################
{
  cat("\n=== Saving ===\n")

  country_vars <- country_vars %>%
    select(gid_0, all_of(countryvar_interface_names)) %>%
    arrange(gid_0)

  atomic_write_fst(country_vars, paths$countryvars)
  input_paths <- c(
    setNames(file.path(paths$countryvar_dir, unname(countryvar_files)),
             names(countryvar_files)),
    supplementary = file.path(paths$countryvar_dir, countryvar_extra_file)
  )
  write_artifact_manifest(
    paths$countryvars,
    producer = "code/paurban.data.countryvars.R",
    inputs = lapply(input_paths, file_fingerprint, algorithm = "md5"),
    contract = list(
      baseline_year = countryvar_baseline_year,
      rows = nrow(country_vars), columns = names(country_vars),
      index_definitions = countryvar_index_defs
    )
  )
  cat(sprintf("  %s  (%.2f MB)\n", paths$countryvars,
              file.size(paths$countryvars) / 1024^2))
}

############################
### summary ################
############################
{
  cat("\n=== COUNTRY VARIABLE SUMMARY ===\n")
  cat(sprintf("  Countries:  %d\n", nrow(country_vars)))
  cat(sprintf("  Columns:    %d (1 key + %d moderators + %d supplementary + %d indices)\n",
              ncol(country_vars), length(countryvar_names),
              length(extra_names), length(countryvar_index_names)))
  cat(sprintf("  Baseline:   %d\n", countryvar_baseline_year))
  cat(sprintf("  Total:      %s\n", elapsed_min(t_start)))
}
