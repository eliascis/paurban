# Supplementary figure: travel time to cities and distance to urban centres.
# Read the quintile ledgers and the jointly bootstrapped travel-time contrast.
source("code/paurban.config.R")

stem <- "paurban.analysis.pascm.pseudopanel.settlement.growth."
read_ledger <- function(suffix) {
  read.csv(file.path(paths$results_dir, paste0(stem, suffix, ".csv")))
}
access <- read_ledger("twfe.accessibility")
proximity <- read_ledger("urban.proximity")
distance <- subset(proximity, row_type == "quintile")
pooled <- subset(proximity, key == "all")
access <- access[order(access$quintile), ]
distance <- distance[order(distance$dist_lower_km), ]

stopifnot(identical(access$quintile, 1:5),
          identical(distance$key, paste0("Q", 1:5)),
          all(distance$dist_lower_km < distance$dist_upper_km),
          identical(head(distance$dist_upper_km, -1L), tail(distance$dist_lower_km, -1L)),
          nrow(pooled) == 1L)
for (field in c("fit_run_id", "sample", "pair_spec")) {
  stopifnot(field %in% names(access), field %in% names(proximity))
  values <- c(access[[field]], distance[[field]], pooled[[field]])
  stopifnot(!anyNA(values), length(unique(values)) == 1L)
}
for (rows in list(access, distance)) {
  stopifnot(all(is.finite(as.matrix(rows[c("estimate", "ci_low", "ci_high", "n_pa")]))),
            all(rows$ci_low <= rows$estimate & rows$estimate <= rows$ci_high),
            all(rows$n_pa > 0), sum(rows$n_pa) == pooled$n_pa,
            sum(rows$n_obs) == pooled$n_obs)
}

access$label <- sub(" min.*$", "", sub("^Q[0-9]+: ", "", access$quintile_label))
access$label <- sub(" to ", "\u2013", access$label, fixed = TRUE)
distance$label <- sub(" km$", "", distance$label)
distance$label <- sub("^Up to ", "\u2264", distance$label)
distance$label <- sub(" to ", "\u2013", distance$label, fixed = TRUE)

contrasts <- read_ledger("national-vs-local")
travel <- subset(contrasts, scale == "PA level" &
                   comparison == "most accessible minus most remote quintile")
stopifnot(nrow(travel) == 1L, travel$n_pa == sum(access$n_pa),
          isTRUE(all.equal(travel$share_high_pct, access$estimate[1L])),
          isTRUE(all.equal(travel$share_low_pct, access$estimate[5L])),
          isTRUE(all.equal(travel$difference_pp, access$estimate[1L] - access$estimate[5L])),
          is.finite(travel$difference_se_pp), travel$difference_se_pp > 0)
half_width <- qnorm(0.975) * travel$difference_se_pp
travel_note <- pascm_quintile_contrast_note(
  "A  Most accessible minus most remote (Q1 minus Q5)", travel$difference_pp,
  travel$difference_pp - half_width, travel$difference_pp + half_width)

out <- file.path(paths$figures_dir, "fig.pascm.pseudopanel.settlement.growth.access-proximity.pdf")
pascm_plot_two_panel_shares(
  access, distance, c("A   Travel time to the nearest city", "B   Distance to the nearest urban centre"),
  c("A  Travel time (min)", "B  Distance (km)"), c(travel_note, NA_character_), out)
