#############################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.pressure.slopes.R ##
### Settlement-growth effect as a line in three measures of local pressure ##
#############################################################################
#
# Purpose: Main-text figure on development pressure around each protected area
#          (PA). For surrounding population density, surrounding nighttime
#          lights and travel time to the nearest city, the shared summed-gap
#          percentage (pascm_summed_gap() in the config: summed post-designation
#          gap over summed post-designation augmented-synthetic outcome) is
#          allowed to change linearly with x = log2(1 + measure):
#            sum over PAs of (gap - (a + b x) * counterfactual) * (1, x) = 0.
#          The two equations are solved from the totals, so no PA is divided by
#          its own counterfactual, and with group dummies in place of x they
#          return the group percentages of the quintile scripts. Uncertainty is
#          a country block bootstrap on one set of draws per measure. The three
#          slopes are adjusted as one family with pascm_bh_family().
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#          data/store/paurban.data.pa.population.pressure.fst + manifest
#          data/store/paurban.data.pa.light.pressure.fst + manifest
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.pressure.slopes.csv
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.pressure.slopes.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(fst)
  library(ggplot2)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  SEED <- 20260803L
  BOOT <- 1000L
  MAX_NRMSE <- 1
  RING_KM <- 50L
  LINE_RANGE <- c(0.10, 0.90)   # the line is drawn between these quantiles of the measure
  LINE_POINTS <- 40L
  Z_95 <- stats::qnorm(0.975)

  IN_PAIR  <- file.path(paths$store_dir, "paurban.data.pascm.pseudopanel.settlement.growth.fst")
  IN_POP   <- file.path(paths$store_dir, "paurban.data.pa.population.pressure.fst")
  IN_LIGHT <- file.path(paths$store_dir, "paurban.data.pa.light.pressure.fst")
  OUT_CSV  <- file.path(paths$results_dir,
                        "paurban.analysis.pascm.pseudopanel.settlement.growth.pressure.slopes.csv")
  OUT_FIG  <- file.path(paths$figures_dir,
                        "fig.pascm.pseudopanel.settlement.growth.pressure.slopes.pdf")

  MEASURES <- list(
    population = list(
      label = "Surrounding population", title = "A  Surrounding population",
      definition = "mean residents per km2 in 2000 within 50 km of the PA, outside the PA",
      x_label = "Residents per km²\nwithin 50 km (log scale)",
      ticks = c(0, 10, 30, 100, 300, 1000)),
    lights = list(
      label = "Surrounding nighttime lights", title = "B  Surrounding nighttime lights",
      definition = "mean harmonized nighttime-lights DN in 2000 within 50 km of the PA, outside the PA",
      x_label = "Mean nighttime lights\nwithin 50 km, DN (log scale)",
      ticks = c(0, 1, 3, 7, 15, 30)),
    access = list(
      label = "Travel time to the nearest city", title = "C  Travel time to the nearest city",
      definition = "PA-mean travel time in 2000 to the nearest city of at least 50,000 people, minutes",
      x_label = "Minutes to a city\nof 50,000 or more (log scale)",
      ticks = c(0, 10, 30, 100, 300, 1000)))
  tx <- function(v) log2(1 + v)
}

#################################
### PA totals and measures ######
#################################
{
  cat("=== Settlement-growth effect as a line in three measures of local pressure ===\n")
  manifest_check <- function(path, producer, what) {
    man <- readRDS(artifact_manifest_path(path))
    if (!identical(man$producer, producer)) stop("The ", what, " manifest does not name the expected producer.")
    validate_file_fingerprint(path, man$output, what)
  }
  manifest_check(IN_POP, "code/paurban.data.pa.population.pressure.R", "PA population-pressure artifact")
  manifest_check(IN_LIGHT, "code/paurban.data.pa.light.pressure.R", "PA light-pressure artifact")

  pan <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "k", "y", "gap_ascm", "gid_0", "access",
                                       "n_cells", "flat_pre", "sd_pre", "nrmse_ascm", "fit_run_id"))
  FIT_RUN_ID <- unique(pan$fit_run_id)
  if (length(FIT_RUN_ID) != 1L) stop("The pair panel carries more than one fit vintage.")
  pan <- pan[pan$arm == 1L, ]
  u   <- pan[!duplicated(pan$pair_id),
             c("pair_id", "gid_0", "access", "n_cells", "flat_pre", "sd_pre", "nrmse_ascm")]
  scr <- papanel_pre_fit_screen(u[, c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm")],
                                max_nrmse = MAX_NRMSE, require_pre_var = TRUE)
  u   <- u[scr$keep, ]
  post <- pan[pan$pair_id %in% u$pair_id & pan$k >= 0L, ]
  if (anyNA(post[c("gap_ascm", "y")])) stop("A post-designation PA-year has no gap or outcome.")
  pa <- post %>% group_by(pair_id) %>%
    summarise(gap = sum(gap_ascm), cf = sum(y - gap_ascm), .groups = "drop")
  rm(pan, post); invisible(gc())
  pa <- pa[match(u$pair_id, pa$pair_id), ]
  if (anyNA(pa$pair_id)) stop("A main-sample PA has no post-designation year.")
  pa$gid_0 <- u$gid_0
  pa$access <- u$access

  pop <- read_fst(IN_POP, columns = c("pa_uid", "gid_0", "n_pa_cells", "ring_outer_km",
                                      "population_density_km2"))
  pop <- pop[pop$ring_outer_km == RING_KM, ]
  lig <- read_fst(IN_LIGHT, columns = c("pa_uid", "gid_0", "n_pa_cells", "light_mean_dn"))
  mp <- match(u$pair_id, pop$pa_uid); ml <- match(u$pair_id, lig$pa_uid)
  if (anyNA(mp) || anyNA(ml) || any(pop$gid_0[mp] != u$gid_0) || any(lig$gid_0[ml] != u$gid_0) ||
      any(pop$n_pa_cells[mp] != u$n_cells) || any(lig$n_pa_cells[ml] != u$n_cells)) {
    stop("A pressure artifact does not align with the main PA sample.")
  }
  pa$population <- pop$population_density_km2[mp]
  pa$lights     <- lig$light_mean_dn[ml]
  if (any(!is.finite(pa$population)) || any(!is.finite(pa$access)) ||
      any(pa$population < 0) || any(pa$access < 0)) {
    stop("Surrounding population or travel time is missing or negative for a main-sample PA.")
  }
  cat(sprintf("  %s PAs in %d countries\n", fmt_n(nrow(pa)), length(unique(pa$gid_0))))
}

#################################
### slopes ######################
#################################
{
  # (a, b) from the two estimating equations, in percent and percentage points
  solve2 <- function(c0, c1, c2, t0, t1) {
    det <- c0 * c2 - c1^2
    list(a = 100 * (t0 * c2 - t1 * c1) / det, b = 100 * (c0 * t1 - c1 * t0) / det, det = det)
  }

  one <- function(key) {
    M <- MEASURES[[key]]
    d <- pa[is.finite(pa[[key]]), ]
    d$v <- d[[key]]
    if (any(d$v < 0)) stop(key, " has a negative value.")
    d$x <- tx(d$v) - tx(stats::median(d$v))   # 0 at the median PA

    # countries are the blocks, one set of draws for everything of this measure
    cty <- sort(unique(d$gid_0)); nb <- length(cty)
    set.seed(SEED)
    idx <- matrix(sample.int(nb, nb * BOOT, replace = TRUE), nrow = nb)
    draws <- function(w) {
      s <- tapply(w, factor(d$gid_0, levels = cty), sum); s[is.na(s)] <- 0
      colSums(matrix(as.numeric(s)[idx], nrow = nb))
    }
    obs <- solve2(sum(d$cf), sum(d$cf * d$x), sum(d$cf * d$x^2), sum(d$gap), sum(d$gap * d$x))
    bt  <- solve2(draws(d$cf), draws(d$cf * d$x), draws(d$cf * d$x^2), draws(d$gap), draws(d$gap * d$x))
    if (sum(d$cf) <= 0 || obs$det <= 0 || any(!is.finite(bt$a)) || any(!is.finite(bt$b))) {
      stop("The slope of ", key, " is not identified in the sample or in a bootstrap draw.")
    }
    sdx <- stats::sd(d$x)
    est <- data.frame(
      row_type = c("slope_per_sd", "slope_per_doubling", "level_at_median"),
      value = c(NA_real_, NA_real_, stats::median(d$v)),
      estimate = c(obs$b * sdx, obs$b, obs$a),
      std_error = c(stats::sd(bt$b) * sdx, stats::sd(bt$b), stats::sd(bt$a)))

    rg <- as.numeric(stats::quantile(d$v, LINE_RANGE, names = FALSE))
    fit <- data.frame(row_type = "fitted_line",
                      value = 2^seq(tx(rg[1]), tx(rg[2]), length.out = LINE_POINTS) - 1)
    fx <- tx(fit$value) - tx(stats::median(d$v))
    fit$estimate  <- obs$a + obs$b * fx
    fit$std_error <- vapply(fx, function(v) stats::sd(bt$a + bt$b * v), numeric(1))

    out <- bind_rows(est, fit)
    cbind(measure = key, measure_label = M$label, out, n_pa = nrow(d), n_countries = nb,
          median_measure = stats::median(d$v), sd_log2_measure = sdx,
          measure_definition = M$definition, stringsAsFactors = FALSE)
  }
  res <- bind_rows(lapply(names(MEASURES), one))
  res$ci_low  <- res$estimate - Z_95 * res$std_error
  res$ci_high <- res$estimate + Z_95 * res$std_error
  res$p_value <- 2 * stats::pnorm(-abs(res$estimate / res$std_error))

  # the three slopes are one family
  sl <- res$row_type == "slope_per_sd"
  bh <- pascm_bh_family(res$estimate[sl], res$std_error[sl], res$p_value[sl])
  res$p_value_bh <- NA_real_
  for (rt in c("slope_per_sd", "slope_per_doubling")) res$p_value_bh[res$row_type == rt] <- bh$p_value_bh
  res$scale <- "x = log2(1 + measure), centred at the median PA"
  res$estimand <- paste0(
    "summed post-designation gap = (a + b x) * summed post-designation augmented-synthetic ",
    "outcome, solved from the two estimating equations; a in percent, b in percentage points")
  res$uncertainty <- sprintf(
    "country block bootstrap (%d replicates, seed %d); symmetric normal 95%% CI; fitted SCM weights treated as fixed",
    BOOT, SEED)
  res$fit_run_id <- FIT_RUN_ID
  if (any(!is.finite(unlist(res[c("estimate", "std_error", "ci_low", "ci_high")]))) ||
      sum(sl) != length(MEASURES)) {
    stop("The slope ledger is incomplete.")
  }
  atomic_write_csv(res, OUT_CSV)

  show <- res[res$row_type != "fitted_line",
              c("measure", "row_type", "estimate", "std_error", "ci_low", "ci_high", "p_value", "p_value_bh")]
  num <- vapply(show, is.numeric, logical(1)); show[num] <- lapply(show[num], function(v) round(v, 3))
  write.table(show, sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("  Wrote %s\n", OUT_CSV))
}

#################################
### figure ######################
#################################
{
  f_all <- res[res$row_type == "fitted_line", ]
  ylim <- range(c(f_all$ci_low, f_all$ci_high, 0))
  panel <- function(key) {
    M <- MEASURES[[key]]; f <- f_all[f_all$measure == key, ]
    ggplot(f, aes(x = tx(value))) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.45) +
      geom_ribbon(aes(ymin = ci_low, ymax = ci_high), fill = "grey87") +
      geom_line(aes(y = estimate), colour = "black", linewidth = 0.8) +
      scale_x_continuous(breaks = tx(M$ticks), labels = formatC(M$ticks, format = "d", big.mark = ",")) +
      scale_y_continuous(breaks = seq(-80, 60, 10), labels = function(v) paste0(v, "%")) +
      coord_cartesian(ylim = ylim) +
      labs(title = M$title, x = M$x_label, y = NULL) +
      theme_minimal(base_size = 8.5) +
      theme(panel.grid.minor = element_blank(), axis.text = element_text(colour = "black"),
            plot.title = element_text(face = "bold", size = 9), axis.title.x = element_text(size = 7.8))
  }
  ps <- lapply(names(MEASURES), panel)
  ps[[1]] <- ps[[1]] + labs(y = "Change in settlement growth after designation")
  ps[[2]] <- ps[[2]] + theme(axis.text.y = element_blank())
  ps[[3]] <- ps[[3]] + theme(axis.text.y = element_blank())
  p <- patchwork::wrap_plots(ps, nrow = 1)
  ggsave(OUT_FIG, p, units = "cm", width = FIG_WIDTH_CM, height = 8, device = FIG_DEVICE)
  cat(sprintf("  Wrote %s\n=== Done in %s ===\n", OUT_FIG, elapsed_min(t_start)))
}
