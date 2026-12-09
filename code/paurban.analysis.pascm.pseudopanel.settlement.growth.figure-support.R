# Sample support and permutation tests accompanying the supplementary figures.
# Run after the settlement-growth figures, sample counts and moderator diagnostics.
# The manuscript owns the figure, caption, tabular wrapper, and notes.
source("code/paurban.config.R")
suppressPackageStartupMessages(library(dplyr))

papanel <- "paurban.analysis.papanel.scm.settlement.growth"
pascm <- "paurban.analysis.pascm.pseudopanel.settlement.growth"
read_result <- function(stem, suffix = "", ...) {
  read.csv(file.path(paths$results_dir, paste0(stem, suffix, ".csv")), ...)
}
tab_path <- function(suffix) {
  file.path(paths$tables_dir,
            paste0("tab.pascm.pseudopanel.settlement.growth.figure-support.", suffix, ".tex"))
}
int <- function(x) formatC(x, format = "d", big.mark = ",")
pairs <- function(a, b) paste(int(a), int(b), sep = " / ")
header <- function(lines) paste0("\\shortstack{", lines, "}")
tab_body <- function(labels, rows) {
  lines <- trimws(c(paste(labels, collapse = " & "), apply(rows, 1, paste, collapse = " & ")),
                  which = "right")
  c(paste0(lines[1], " \\\\"), "\\midrule",
    paste0(lines[-1], c(rep(" \\\\", nrow(rows) - 1L), "")))
}
# Read down the left half and continue in the right half.
side_by_side <- function(rows) {
  if (nrow(rows) %% 2L) rows <- rbind(rows, rep("", ncol(rows)))
  half <- nrow(rows) %/% 2L
  cbind(rows[seq_len(half), , drop = FALSE], rows[half + seq_len(half), , drop = FALSE])
}

# Full event-time figure. Verify that the rows match the plotted data (including
# the early pre-treatment years). A donor unit is counted once in each PA's pool.
support <- read_result(papanel, ".support") %>% arrange(k)
plotted <- read_result(papanel, comment.char = "#") %>%
  filter(estimator == "ascm", group == "all", basis == "pooled", weight == "equal") %>%
  arrange(k)
stopifnot(nrow(support) > 0L, !anyDuplicated(support$k),
          all(diff(support$k) == 1L), identical(support$k, plotted$k),
          identical(support$n_pa, plotted$n_pa), identical(support$n_countries, plotted$n_countries),
          !anyNA(support[c("n_donor_units", "cohort_min", "cohort_max")]),
          all(support$n_donor_units >= support$n_pa), all(support$cohort_min <= support$cohort_max))

# Combine consecutive event years only when all the displayed counts and cohort
# endpoints agree. Each number in a combined row applies to every year in it.
ranges <- support %>%
  mutate(run = consecutive_id(n_pa, n_donor_units, n_countries, cohort_min, cohort_max)) %>%
  group_by(run) %>%
  summarise(first_k = first(k), last_k = last(k), across(
    c(n_pa, n_donor_units, n_countries, cohort_min, cohort_max), first), .groups = "drop")
year_range <- ifelse(ranges$first_k == ranges$last_k, sprintf("$%d$", ranges$first_k),
                     sprintf("$%d$ to $%d$", ranges$first_k, ranges$last_k))
cohorts <- ifelse(ranges$cohort_min == ranges$cohort_max, as.character(ranges$cohort_min),
                  paste0(ranges$cohort_min, "--", ranges$cohort_max))
event_rows <- cbind(year_range, int(ranges$n_pa), int(ranges$n_donor_units),
                    int(ranges$n_countries), cohorts)
event_tex <- tab_body(rep(c("$k$", "PAs", "Donors", "Countries", "Cohorts"), 2L),
                      side_by_side(event_rows))

# Use the permutation ledger's figure row order and cross-check the same sample
# against the interaction estimates, the count ledger and the split diagnostics.
permutation <- read_result(pascm, ".moderators.permutation")
effects <- read_result(pascm, ".twfe.interactions") %>% filter(display_in_figure)
samples <- read_result(pascm, ".samples") %>% filter(block == "Country moderators, median split")
diagnostics <- read_result(pascm, ".moderators.diagnostics")
ids <- permutation$moderator
polity <- "polity2"
regime <- "polity2_regime"
expected <- c(diagnostics$moderator, polity, regime)
stopifnot(!anyDuplicated(expected), !anyDuplicated(ids), !anyDuplicated(effects$moderator),
          !anyDuplicated(samples$moderator), setequal(ids, expected),
          setequal(ids, effects$moderator), setequal(ids, samples$moderator))
effects <- effects[match(ids, effects$moderator), ]
samples <- samples[match(ids, samples$moderator), ]
diagnostics <- diagnostics[match(ids, diagnostics$moderator), ]
standard <- !ids %in% c(polity, regime)
for (field in c("n_countries_low", "n_countries_high", "n_pa_low", "n_pa_high")) {
  stopifnot(identical(samples[[field]], permutation[[field]]),
            identical(effects[[field]], permutation[[field]]),
            identical(diagnostics[[field]][standard], permutation[[field]][standard]))
}
stopifnot(isTRUE(all.equal(effects$country_median[standard], diagnostics$median[standard])),
          isTRUE(all.equal(permutation$q_bh, p.adjust(permutation$p_permutation, method = "BH"))),
          !anyNA(permutation[c("p_permutation", "q_bh")]),
          all(permutation$p_permutation > 0 & permutation$p_permutation <= 1))

# Only the regime contrast has an additional exclusion with an observed score:
# its middle category. Take missingness for that score from the full-score split.
missing_countries <- samples$n_countries_missing
missing_pas <- samples$n_pa_not_used
missing_countries[ids == regime] <- missing_countries[ids == polity]
missing_pas[ids == regime] <- missing_pas[ids == polity]
middle_countries <- samples$n_countries_missing[ids == regime] - missing_countries[ids == regime]
middle_pas <- samples$n_pa_not_used[ids == regime] - missing_pas[ids == regime]
stopifnot(all(samples$n_countries_low + samples$n_countries_high + missing_countries +
                (ids == regime) * middle_countries == samples$main_sample_n_countries),
          all(samples$n_pa_low + samples$n_pa_high + missing_pas +
                (ids == regime) * middle_pas == samples$main_sample_n_pa),
          all(missing_countries >= 0L), all(missing_pas >= 0L),
          middle_countries >= 0L, middle_pas >= 0L)

labels <- sub(" \\(2000\\)$", "", permutation$display_label)
medians <- effects$country_median
labels[ids == "GDP2000"] <- "GDP (US\\$ billion)"
medians[ids == "GDP2000"] <- medians[ids == "GDP2000"] / 1e9
threshold <- trimws(formatC(medians, digits = 4, format = "fg", flag = "#"))
threshold[ids == regime] <- "$\\leq -6$ / $\\geq 6$"
# S13's distribution diagnostics cover the 13 original moderators.
one_decimal <- function(x) ifelse(is.na(x), "---", sprintf("%.1f", x))
moderator_rows <- cbind(labels, threshold,
                         pairs(samples$n_countries_low, samples$n_countries_high),
                         pairs(samples$n_pa_low, samples$n_pa_high),
                         pairs(missing_countries, missing_pas),
                         one_decimal(diagnostics$skewness),
                         one_decimal(diagnostics$share_at_median_pct),
                         one_decimal(diagnostics$share_at_minimum_pct))
moderator_headers <- c("Moderator", "Split", header("Countries\\\\Low / High"),
                       header("PAs\\\\Low / High"), header("Missing\\\\countries / PAs"),
                       header("Skew-\\\\ness"), header("At median\\\\(\\%)"),
                       header("At minimum\\\\(\\%)"))
moderator_tex <- tab_body(moderator_headers, moderator_rows)

# Report the two-sided permutation p-value of the studentized statistic. The
# p_permutation_raw column is a different test based on an unscaled contrast.
p_rows <- cbind(sub(" \\(2000\\)$", "", permutation$display_label),
                sprintf("%.3f", permutation$p_permutation), sprintf("%.3f", permutation$q_bh))
p_tex <- tab_body(rep(c("Moderator", header("Permutation\\\\$p$"), header("Adjusted\\\\$p$")), 2L),
                  side_by_side(p_rows))

placebo <- read_result(pascm, ".placebo")
stopifnot(nrow(placebo) == 1L, !anyNA(placebo[c("n_pa", "n_pa_without_placebo", "placebo_units", "draws")]),
          placebo$n_pa + placebo$n_pa_without_placebo == support$n_pa[support$k == 0L],
          placebo$placebo_units >= placebo$n_pa, placebo$draws > 0L)
placebo_rows <- cbind(int(placebo$n_pa), int(placebo$placebo_units),
                      int(placebo$n_pa_without_placebo), int(placebo$draws))
placebo_tex <- tab_body(c("PAs with a placebo", "Donor placebo units", "PAs without a placebo", "Draws"),
                        placebo_rows)

atomic_write_lines(event_tex, tab_path("event-time"))
atomic_write_lines(moderator_tex, tab_path("moderators"))
atomic_write_lines(p_tex, tab_path("permutation"))
atomic_write_lines(placebo_tex, tab_path("placebo"))
cat(sprintf("Event support: %d years (%d to %d), %d distinct consecutive rows.\n",
            nrow(support), min(support$k), max(support$k), nrow(ranges)))
cat(sprintf(paste0("Polity5 regime contrast: %d countries / %d PAs without scores; ",
                   "%d countries / %d PAs in the middle category.\n"),
            missing_countries[ids == regime], missing_pas[ids == regime], middle_countries, middle_pas))
