# Supplementary Figure S6: baseline settlement pressures in the 0-50 km outside-PA ring.
# The two upstream analyses own their quintile boundaries, percentages and country-bootstrap CIs.
source("code/paurban.config.R")

stem <- file.path(paths$results_dir, "paurban.analysis.pascm.pseudopanel.settlement.growth.")
population <- read.csv(paste0(stem, "population.pressure.csv"))
lights <- read.csv(paste0(stem, "light.pressure.csv"))

pop <- subset(population, ring_outer_km == 50 & population_year == 2000 &
                outcome_scale == "percent_counterfactual" & row_type == "quintile")
light <- subset(lights, row_type == "group")
pop <- pop[order(pop$quintile), ]
light <- light[order(light$light_lower_dn), ]
fit <- unique(c(pop$fit_run_id, light$fit_run_id))
stopifnot(identical(pop$quintile, 1:5), identical(light$group, paste0("Q", 1:5)),
          length(fit) == 1L, !is.na(fit),
          all(light$unit == "percent of the group's summed post-designation augmented-synthetic outcome"),
          all(light$light_measure == "mean harmonized nighttime-lights DN in 2000 over the 0-50 km outside-PA ring"))
pop_test <- subset(population, row_type == "quintile_equality" & ring_outer_km == 50 &
                     population_year == 2000 & outcome_scale == "percent_counterfactual")
light_test <- subset(lights, row_type == "equality")
stopifnot(nrow(pop_test) == 1L, nrow(light_test) == 1L,
          pop_test$fit_run_id == fit, light_test$fit_run_id == fit,
          sum(pop$n_pa) == pop_test$n_pa, sum(light$n_pa) == light_test$n_pa,
          pop_test$n_pa == light_test$n_pa)
for (rows in list(pop, light)) {
  stopifnot(all(is.finite(as.matrix(rows[c("estimate", "ci_low", "ci_high", "n_pa")]))),
            all(rows$ci_low <= rows$estimate & rows$estimate <= rows$ci_high),
            all(rows$n_pa > 0))
}
pop$label <- sub("^Q[0-9]+: ", "", sub(" residents/km2$", "", pop$quintile_label))
light$label <- sub("^Q[0-9]+: ", "", sub(" DN$", "", light$group_label))
pop$label <- sub("--", "\u2013", pop$label, fixed = TRUE)
light$label <- sub("--", "\u2013", light$label, fixed = TRUE)
pop_extremes <- subset(population, row_type == "q5_minus_q1" & ring_outer_km == 50 &
                         population_year == 2000 & outcome_scale == "percent_counterfactual")
light_extremes <- subset(lights, row_type == "top_minus_bottom")
stopifnot(nrow(pop_extremes) == 1L, nrow(light_extremes) == 1L,
          pop_extremes$fit_run_id == fit, light_extremes$fit_run_id == fit,
          pop_extremes$n_pa == sum(pop$n_pa), light_extremes$n_pa == sum(light$n_pa),
          isTRUE(all.equal(pop_extremes$estimate, pop$estimate[5L] - pop$estimate[1L])),
          isTRUE(all.equal(light_extremes$estimate, light$estimate[5L] - light$estimate[1L])))
contrasts <- c(pascm_quintile_contrast_note("A  Highest minus lowest density (Q5 minus Q1)",
                                            pop_extremes$estimate, pop_extremes$ci_low,
                                            pop_extremes$ci_high),
               pascm_quintile_contrast_note("B  Brightest minus darkest (Q5 minus Q1)",
                                            light_extremes$estimate, light_extremes$ci_low,
                                            light_extremes$ci_high))
out <- file.path(paths$figures_dir, "fig.pascm.pseudopanel.settlement.growth.pressure-quintiles.pdf")
pascm_plot_two_panel_shares(
  pop, light, c("A   Surrounding population density", "B   Surrounding nighttime lights"),
  c("A  Residents per km\u00b2", "B  Brightness (DN)"), contrasts, out)
cat(sprintf("Joint equality tests: population p = %.2f, lights p = %.2f\n",
            pop_test$p_value, light_test$p_value))
