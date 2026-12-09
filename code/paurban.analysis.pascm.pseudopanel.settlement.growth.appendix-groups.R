### Descriptive statistics below the supplementary subgroup and outcome figures ###
# Reads the published figure ledgers and writes tabular-body fragments only.
source("code/paurban.config.R")

results_prefix <- "results/paurban.analysis."
settlement_prefix <- paste0(results_prefix, "pascm.pseudopanel.settlement.growth.")
output_prefix <- "pub/tables/tab.appendix-groups."
number <- function(x) {
  if (any(!is.finite(x) | x < 0 | x != floor(x))) stop("Invalid sample count in a figure ledger.")
  formatC(x, format = "d", big.mark = ",")
}
count_pair <- function(countries, pas) paste(number(countries), number(pas), sep = " / ")

write_body <- function(name, headings, rows) {
  if (!nrow(rows) || ncol(rows) != length(headings) || anyNA(rows)) {
    stop(name, ": incomplete appendix table or incompatible columns.")
  }
  headers <- sprintf("{\\shortstack{(%d)\\\\%s}}", seq_along(headings), headings)
  cells <- apply(rows, 1L, paste, collapse = " & ")
  writeLines(c(paste0(paste(headers, collapse = " & "), " \\\\"), "\\midrule",
               paste0(cells, c(rep(" \\\\", length(cells) - 1L), ""))),
             paste0(output_prefix, name, ".tex"))
}

# The first and last plotted points need not have the same number of contributing PAs.
outcomes <- read.csv(paste0(results_prefix, "papanel.scm.complementary.csv"))
if (anyDuplicated(outcomes[c("outcome", "k")]) ||
    !setequal(outcomes$outcome, c("built", "lights"))) {
  stop("Unexpected outcomes or repeated event years in complementary-outcome results.")
}
coverage <- lapply(c("built", "lights"), function(key) {
  z <- outcomes[outcomes$outcome == key, ]
  z <- z[order(z$k), ]
  lo <- unique(z$common_support_min)
  hi <- unique(z$common_support_max)
  if (length(lo) != 1L || length(hi) != 1L || lo > hi) stop("Invalid common window: ", key)
  common <- z[z$k >= lo & z$k <= hi, ]
  if (!identical(common$k, seq.int(lo, hi)) || length(unique(common$n_pa)) != 1L ||
      length(unique(common$n_countries)) != 1L || !all(common$n_pa == max(z$n_pa))) {
    stop("Common event-time window and coverage disagree: ", key)
  }
  last <- nrow(z)
  cell <- function(k, countries, pas) sprintf("$%s$: %s", k, count_pair(countries, pas))
  c(z$outcome_label[1L], if (key == "built") "Five-year epochs" else "Years",
    cell(z$k[1L], z$n_countries[1L], z$n_pa[1L]),
    cell(paste(lo, hi, sep = "\\ldots"), common$n_countries[1L], common$n_pa[1L]),
    cell(z$k[last], z$n_countries[last], z$n_pa[last]))
})
write_body("complementary", c("Outcome", "Event time", "First point", "Full sample", "Last point"),
           do.call(rbind, coverage))

# PA counts appear alongside the plotted management and size estimates.
management <- read.csv(paste0(settlement_prefix, "twfe.by-iucn-management-and-size.csv"))
if (anyDuplicated(management[c("dimension", "level_key")]) || anyDuplicated(management$plot_rank)) {
  stop("Duplicate management/size group or plotted position.")
}
management <- management[order(management$plot_rank, decreasing = TRUE), ]
labels <- gsub("km²", "km\\textsuperscript{2}", management$label, fixed = TRUE)
labels <- gsub("≥", "$\\geq$", labels, fixed = TRUE)
labels <- gsub("<", "$<$", labels, fixed = TRUE)
write_body("management-size", c("Group", "Countries", "Matching strata", "PA-years\\\\before designation",
                               "PA-years\\\\from designation"),
           cbind(labels, number(management$n_countries), number(management$n_strata),
                 number(management$n_pre_obs), number(management$n_post_obs)))

# Individual hotspots can overlap, so describe ranges across hotspots rather than summing memberships.
hotspots <- read.csv(paste0(settlement_prefix, "by-hotspot.csv"))
ecosystems <- read.csv(paste0(settlement_prefix, "by-hotspot.groups.csv"))
outside <- ecosystems[ecosystems$group == "Outside hotspots", ]
if (anyDuplicated(hotspots$hotspot_id) || anyNA(hotspots$figure5_assessed) || nrow(outside) != 1L) {
  stop("Unexpected hotspot identifiers, assessment status or outside-hotspot group.")
}
span <- function(x) paste(number(range(x)), collapse = "--")
hotspot_row <- function(label, z) {
  if (!nrow(z)) stop("No hotspots in coverage group: ", label)
  c(label, number(nrow(z)), span(z$n_countries_main), span(z$n_strata_main))
}
write_body("hotspots", c("Coverage", "Hotspots", "Countries", "Matching strata"),
           rbind(hotspot_row("Hotspots shown", hotspots[hotspots$figure5_assessed, ]),
                 hotspot_row("Other hotspots", hotspots[!hotspots$figure5_assessed, ]),
                 c("PAs outside all hotspots", "---", number(outside$n_countries), number(outside$n_strata))))

# Match the predictor and group order of each plot. Each cell gives countries / PAs.
splits <- read.csv(paste0(settlement_prefix, "moderators.splits.csv"))
write_groups <- function(name, kind, groups) {
  z <- splits[splits$analysis == kind, ]
  if (!nrow(z) || anyDuplicated(z[c("moderator", "group")])) {
    stop("Missing or duplicate split groups: ", kind)
  }
  by_moderator <- split(z, factor(z$moderator, levels = unique(z$moderator)))
  rows <- lapply(by_moderator, function(m) {
    if (!setequal(m$group, groups) || length(unique(m$display_label)) != 1L) {
      stop("Unexpected split labels for ", m$moderator[1L], ": ", kind)
    }
    m <- m[match(groups, m$group), ]
    c(m$display_label[1L], count_pair(m$n_countries, m$n_pa))
  })
  write_body(name, c("Moderator", groups), do.call(rbind, rows))
}
write_groups("terciles", "terciles", c("Low", "Middle", "High"))
write_groups("political-quintiles", "quintiles", paste0("Q", 1L:5L))
