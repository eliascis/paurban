####################################################################
### paurban.analysis.papanel.scm.settlement.growth.descriptives.R ##
### Sample flow, descriptive statistics and raw trajectories #######
####################################################################
#
# Purpose: Transparency exhibits for the settlement-growth analysis. (1) The
#          sample flow from the eligible PA registry through every restriction
#          to the main sample, with protected areas, countries and area at each
#          step. (2) Descriptive statistics of the main sample at the start and
#          end of the record: PA characteristics, and settlement extent and
#          growth for the PAs, their donor pools at equal weights and their
#          synthetic controls at the fitted weights. (3) Raw trajectories of
#          settlement growth in calendar time and relative to designation, for
#          the PAs, the donor pools and the synthetic controls. (4) Support at
#          each event time: PAs with their synthetic controls, countries,
#          designation cohorts and donor units.
#
# Input:   data/store/paurban.data.papanel.parquet   (registry rows and via load_papanel_sample())
#          data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#          results/paurban.analysis.papanel.scm.settlement.growth.weights.fst
#
# Output:  results/paurban.analysis.papanel.scm.settlement.growth.sample-flow.csv
#          results/paurban.analysis.papanel.scm.settlement.growth.descriptives.csv
#          results/paurban.analysis.papanel.scm.settlement.growth.trajectories.csv
#          results/paurban.analysis.papanel.scm.settlement.growth.support.csv
#          pub/tables/tab.papanel.scm.settlement.growth.sample-flow.tex
#          pub/tables/tab.papanel.scm.settlement.growth.support.tex
#          pub/tables/tab.papanel.scm.settlement.growth.descriptives.tex
#          pub/figures/fig.papanel.scm.settlement.growth.trajectories.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(fst)
  library(arrow)
  library(ggplot2)
  library(patchwork)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  MAX_NRMSE <- 1
  RECORD_END <- 2015L
  STOCK_YEARS <- c(1985L, 2000L, 2015L)
  GROWTH_WINDOWS <- list("1986--1990" = 1986L:1990L, "2011--2015" = 2011L:2015L)
  K_WIN <- -15L:14L
  SUPPORT_K <- c(-29L, -25L, -20L, -15L, -10L, -5L, -1L, 0L, 1L, 5L, 10L, 14L)
  IN_PAIR    <- "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst"
  IN_WEIGHTS <- "results/paurban.analysis.papanel.scm.settlement.growth.weights.fst"
  R  <- "results/paurban.analysis.papanel.scm.settlement.growth."
  TB <- "pub/tables/tab.papanel.scm.settlement.growth."
  OUT_FIG <- "pub/figures/fig.papanel.scm.settlement.growth.trajectories.pdf"
  f0  <- function(x) formatC(x, format = "f", digits = 0, big.mark = ",")
  f1  <- function(x) formatC(x, format = "f", digits = 1, big.mark = ",")
  int <- function(x) formatC(x, format = "d", big.mark = ",")
  yr  <- function(x, digits = 0) formatC(x, format = "f", digits = digits)
}

#################################
### sample flow #################
#################################
{
  cat("=== Sample flow, descriptives and trajectories ===\n")
  reg <- open_dataset(paths$papanel) %>%
    filter(arm == 1L, year == 2000L) %>%
    select(pa_uid, gid_0, n, pa_year_designated) %>% collect()
  base <- papanel_settlement_growth_baseline_sample(quiet = TRUE)
  reg$settled <- base$baseline_settled[match(reg$pa_uid, base$pa_uid)]
  pan <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "year", "k", "cohort", "y", "gap_ascm",
                                       "gid_0", "n_cells", "n_pre", "n_donors_fit",
                                       "sd_pre", "nrmse_ascm", "flat_pre"))
  fit <- pan[pan$arm == 1L & !duplicated(pan[c("pair_id", "arm")]), ]
  scr <- papanel_pre_fit_screen(fit[, c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm")],
                                max_nrmse = MAX_NRMSE, require_pre_var = TRUE)
  reg$fitted   <- reg$pa_uid %in% fit$pair_id
  reg$nonflat  <- reg$pa_uid %in% fit$pair_id[!scr$flat]
  reg$main     <- reg$pa_uid %in% fit$pair_id[scr$keep]
  if (anyNA(reg$settled) || any(reg$fitted & !reg$settled) ||
      any(reg$fitted & reg$pa_year_designated > RECORD_END)) {
    stop("The registry, the baseline rule and the fitted set are not nested as expected.")
  }

  step <- function(label, keep) data.frame(
    step = label, n_pa = sum(keep), n_countries = n_distinct(reg$gid_0[keep]),
    area_km2 = sum(reg$n[keep]), stringsAsFactors = FALSE)
  s1 <- reg$settled
  s2 <- s1 & reg$pa_year_designated <= RECORD_END
  flow <- bind_rows(
    step("Eligible protected areas designated 2001--2020", rep(TRUE, nrow(reg))),
    step("With settlement inside the PA in 2000", s1),
    step(sprintf("Designated by %d, the last year of the settlement record", RECORD_END), s2),
    step("Synthetic control fitted", reg$fitted),
    step("Settlement growth varies before designation", reg$nonflat),
    step("Synthetic control fits the pre-designation path (main sample)", reg$main))
  flow$dropped_pa <- c(NA, -diff(flow$n_pa))
  flow$share_of_registry_pct <- 100 * flow$n_pa / flow$n_pa[1L]
  write.csv(flow, paste0(R, "sample-flow.csv"), row.names = FALSE)
  write.table(flow, sep = "\t", row.names = FALSE, quote = FALSE)

  rows <- sprintf("%s & %s & %s & %s & %s \\\\", flow$step, int(flow$n_pa),
                  ifelse(is.na(flow$dropped_pa), "", int(flow$dropped_pa)),
                  int(flow$n_countries), int(flow$area_km2))
  rows[length(rows)] <- sub(" \\\\\\\\$", "", rows[length(rows)])
  writeLines(c(
    paste0("{\\shortstack{(1)\\\\Sample after each restriction}} & {\\shortstack{(2)\\\\Protected\\\\areas}}",
           " & {\\shortstack{(3)\\\\Removed}} & {\\shortstack{(4)\\\\Countries}}",
           " & {\\shortstack{(5)\\\\Area\\\\(km\\textsuperscript{2})}} \\\\"),
    "\\midrule", rows), paste0(TB, "sample-flow.tex"))
}

#################################
### stocks and flows by unit ####
#################################
{
  keep_ids <- fit$pair_id[scr$keep]
  d <- load_papanel_sample(
    "settlement", year_min = NULL, year_end = NULL,
    min_pa_cells = NA_integer_, min_donors = NA_integer_,
    access_q = NA_integer_, access_nq = 3L,
    pa_ids = base$pa_uid[base$baseline_settled], pa_ids_label = PA_SETTLEMENT_BASELINE_LABEL,
    ref = -1L, verbose = FALSE)
  d <- d[d$pa_uid %in% keep_ids, c("pa_uid", "unit_id", "arm", "year", "y", "n_obs")]
  d <- d[order(d$pa_uid, d$unit_id, d$year), ]
  yrs <- sort(unique(d$year)); ny <- length(yrs)
  first <- seq(1L, nrow(d), by = ny)
  if (nrow(d) %% ny != 0L || !identical(d$year, rep(yrs, times = nrow(d) %/% ny))) {
    stop("The settlement sample is not rectangular in (unit, year).")
  }
  unit <- data.frame(pa_uid = d$pa_uid[first], unit_id = d$unit_id[first],
                     arm = d$arm[first], cells = d$n_obs[first])
  S <- t(matrix(d$y, nrow = ny)); colnames(S) <- yrs          # units x years, stock totals
  rm(d); invisible(gc())
  FL <- S[, -1L, drop = FALSE] - S[, -ny, drop = FALSE]; colnames(FL) <- yrs[-1L]

  w <- read_fst(IN_WEIGHTS, columns = c("pa_uid", "donor_unit_id", "weight"))
  don <- unit$arm == 0L
  m <- match(paste(unit$pa_uid[don], unit$unit_id[don]), paste(w$pa_uid, w$donor_unit_id))
  if (anyNA(m)) stop("A donor unit of the main sample has no stored weight.")
  unit$w_fit <- 0; unit$w_fit[don] <- w$weight[m]
  nd <- table(unit$pa_uid[don])
  unit$w_eq <- 0; unit$w_eq[don] <- 1 / as.numeric(nd[as.character(unit$pa_uid[don])])
  trt <- unit$arm == 1L
  cells_total <- sum(unit$cells[trt])
  # area-weighted value per km2 for PAs, donor pools and synthetic controls
  per_km2 <- function(M) rbind(
    `Protected areas` = colSums(M[trt, , drop = FALSE]),
    `Donor pools` = colSums(M[don, , drop = FALSE] * unit$w_eq[don]),
    `Synthetic controls` = colSums(M[don, , drop = FALSE] * unit$w_fit[don])) / cells_total
  stock_km2 <- per_km2(S); flow_km2 <- per_km2(FL)
  cat(sprintf("  main sample: %s PAs, %s donor units, %s km2 (%s)\n", fmt_n(sum(trt)),
              fmt_n(sum(don)), fmt_n(cells_total), elapsed_min(t_start)))
}

#################################
### descriptive table ###########
#################################
{
  ms <- fit[scr$keep, ]
  q  <- function(x, p) unname(stats::quantile(x, p))
  chars <- data.frame(
    panel = "Protected areas in the main sample",
    variable = c("Area (km2)", "Designation year", "Pre-designation years in the record",
                 "Donor units behind the synthetic control"),
    mean = c(mean(ms$n_cells), mean(ms$cohort), mean(ms$n_pre), mean(ms$n_donors_fit)),
    median = c(stats::median(ms$n_cells), stats::median(ms$cohort), stats::median(ms$n_pre),
               stats::median(ms$n_donors_fit)),
    p10 = c(q(ms$n_cells, .1), q(ms$cohort, .1), q(ms$n_pre, .1), q(ms$n_donors_fit, .1)),
    p90 = c(q(ms$n_cells, .9), q(ms$cohort, .9), q(ms$n_pre, .9), q(ms$n_donors_fit, .9)),
    stringsAsFactors = FALSE)
  st <- stock_km2[, as.character(STOCK_YEARS), drop = FALSE]
  gr <- vapply(GROWTH_WINDOWS, function(yy) rowMeans(flow_km2[, as.character(yy), drop = FALSE]),
               numeric(3))
  levels_tab <- rbind(
    data.frame(panel = "Settlement extent (m2 per km2)", variable = as.character(STOCK_YEARS),
               pa = st[1L, ], donors = st[2L, ], synthetic = st[3L, ]),
    data.frame(panel = "Annual settlement growth (m2 per km2 per year)",
               variable = names(GROWTH_WINDOWS), pa = gr[1L, ], donors = gr[2L, ],
               synthetic = gr[3L, ]))
  rownames(levels_tab) <- NULL
  desc <- bind_rows(chars, levels_tab)
  desc$n_pa <- nrow(ms); desc$n_countries <- n_distinct(ms$gid_0)
  desc$note <- "extent and growth are area-weighted over the main sample; donors at equal weights, synthetic controls at the fitted simplex weights"
  write.csv(desc, paste0(R, "descriptives.csv"), row.names = FALSE)
  cat("\n"); print(format(as.data.frame(desc[, 1:9]), digits = 4), row.names = FALSE)

  body <- c(
    paste0(" & {\\shortstack{(1)\\\\Mean}} & {\\shortstack{(2)\\\\Median}}",
           " & {\\shortstack{(3)\\\\10th\\\\percentile}} & {\\shortstack{(4)\\\\90th\\\\percentile}} \\\\"),
    "\\midrule",
    "\\multicolumn{5}{l}{\\textit{Protected areas in the main sample}} \\\\",
    sprintf("\\quad %s & %s & %s & %s & %s \\\\",
            c("Area (km\\textsuperscript{2})", "Designation year",
              "Pre-designation years in the record", "Donor units behind the synthetic control"),
            c(f1(chars$mean[1L]), yr(chars$mean[2L], 1), f1(chars$mean[3L]), f1(chars$mean[4L])),
            c(f0(chars$median[1L]), yr(chars$median[2L]), f0(chars$median[3L]), f0(chars$median[4L])),
            c(f0(chars$p10[1L]), yr(chars$p10[2L]), f0(chars$p10[3L]), f0(chars$p10[4L])),
            c(f0(chars$p90[1L]), yr(chars$p90[2L]), f0(chars$p90[3L]), f0(chars$p90[4L]))),
    "\\midrule",
    paste0(" & {\\shortstack{(1)\\\\Protected\\\\areas}} & {\\shortstack{(2)\\\\Donor\\\\pools}}",
           " & {\\shortstack{(3)\\\\Synthetic\\\\controls}} & \\\\"),
    "\\midrule",
    "\\multicolumn{5}{l}{\\textit{Settlement extent (m\\textsuperscript{2} per km\\textsuperscript{2})}} \\\\",
    sprintf("\\quad %s & %s & %s & %s & \\\\", STOCK_YEARS, f0(st[1L, ]), f0(st[2L, ]), f0(st[3L, ])),
    "\\multicolumn{5}{l}{\\textit{Annual settlement growth (m\\textsuperscript{2} per km\\textsuperscript{2} per year)}} \\\\",
    sprintf("\\quad %s & %s & %s & %s & \\\\", names(GROWTH_WINDOWS), f1(gr[1L, ]), f1(gr[2L, ]), f1(gr[3L, ])))
  body[length(body)] <- sub(" \\\\\\\\$", "", body[length(body)])
  writeLines(body, paste0(TB, "descriptives.tex"))
}

#################################
### trajectories ################
#################################
{
  main <- pan[pan$pair_id %in% keep_ids, ]
  cal <- main %>% group_by(year, arm) %>%
    summarise(value = sum(y) / sum(n_cells), n_pa = n(), .groups = "drop") %>%
    mutate(axis = "calendar", x = year,
           series = ifelse(arm == 1L, "Protected areas", "Synthetic controls (augmented)")) %>%
    select(axis, x, series, value, n_pa)
  cal_don <- data.frame(axis = "calendar", x = as.integer(colnames(flow_km2)),
                        series = "Donor pools, equal weights",
                        value = as.numeric(flow_km2["Donor pools", ]), n_pa = sum(trt))
  ev <- main %>% filter(k %in% K_WIN) %>% group_by(k, arm) %>%
    summarise(value = sum(y) / sum(n_cells), n_pa = n(), .groups = "drop") %>%
    mutate(axis = "event", x = k,
           series = ifelse(arm == 1L, "Protected areas", "Synthetic controls (augmented)")) %>%
    select(axis, x, series, value, n_pa)
  # donor pools on the event axis: each donor unit takes its PA's designation year
  coh  <- fit$cohort[match(unit$pa_uid[don], fit$pair_id)]
  kk   <- outer(-coh, as.integer(colnames(FL)), "+")
  dsum <- rowsum(as.vector(FL[don, , drop = FALSE] * unit$w_eq[don]), as.vector(kk))
  cells_k <- main %>% filter(arm == 1L, k %in% K_WIN) %>% group_by(k) %>%
    summarise(cells = sum(n_cells), n_pa = n(), .groups = "drop")
  if (anyNA(coh) || !all(as.character(cells_k$k) %in% rownames(dsum))) {
    stop("The donor pools do not cover the event window of the main sample.")
  }
  ev_don <- data.frame(axis = "event", x = cells_k$k, series = "Donor pools, equal weights",
                       value = dsum[as.character(cells_k$k), 1L] / cells_k$cells,
                       n_pa = cells_k$n_pa)
  rm(kk); invisible(gc())
  traj <- bind_rows(cal, cal_don, ev, ev_don)
  traj$unit <- "m2 of newly settled area per km2 per year, area-weighted"
  write.csv(traj, paste0(R, "trajectories.csv"), row.names = FALSE)

  lv <- c("Protected areas", "Synthetic controls (augmented)", "Donor pools, equal weights")
  traj$series <- factor(traj$series, levels = lv)
  base_plot <- function(dd, xlab, title) ggplot(dd, aes(x = x, y = value, colour = series, linetype = series)) +
    geom_line(linewidth = 0.55) + geom_point(size = 1.1) +
    scale_colour_manual(values = c("black", "#D55E00", "grey55"), drop = FALSE) +
    scale_linetype_manual(values = c("solid", "solid", "dashed"), drop = FALSE) +
    labs(x = xlab, y = NULL, title = title, colour = NULL, linetype = NULL) +
    theme_bw(base_size = 8.5) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom",
          plot.title = element_text(face = "bold", size = 9))
  pA <- base_plot(traj[traj$axis == "calendar", ], "Year", "A  Calendar time") +
    labs(y = expression(paste("Newly settled area (m"^2, " per km"^2, " per year)")))
  pB <- base_plot(traj[traj$axis == "event", ], "Years since designation", "B  Relative to designation") +
    geom_vline(xintercept = -0.5, linetype = "dashed", colour = "grey40", linewidth = 0.3)
  ggsave(OUT_FIG, pA + pB + plot_layout(guides = "collect") & theme(legend.position = "bottom"),
         units = "cm", width = FIG_WIDTH_CM, height = 9.5, device = FIG_DEVICE)
}

#################################
### support by event time #######
#################################
{
  sup <- main %>% filter(arm == 1L) %>% group_by(k) %>%
    summarise(n_pa = n(), n_countries = n_distinct(gid_0), cohort_min = min(cohort),
              cohort_max = max(cohort), n_donor_units = sum(n_donors_fit),
              area_km2 = sum(n_cells), .groups = "drop") %>% arrange(k)
  sup$share_of_main_sample_pct <- 100 * sup$n_pa / length(keep_ids)
  sup$note <- "each PA is paired with one synthetic control at every event time it is observed"
  if (anyDuplicated(main[main$arm == 1L, c("pair_id", "k")]) ||
      max(sup$n_pa) != length(keep_ids)) {
    stop("Event-time support does not reconcile with the main sample.")
  }
  write.csv(sup, paste0(R, "support.csv"), row.names = FALSE)
  sh <- sup[sup$k %in% SUPPORT_K, ]
  rows <- sprintf("$%d$ & %s & %s & %s & %s \\\\", sh$k, int(sh$n_pa), int(sh$n_countries),
                  ifelse(sh$cohort_min == sh$cohort_max, sh$cohort_min,
                         paste0(sh$cohort_min, "--", sh$cohort_max)), int(sh$n_donor_units))
  rows[length(rows)] <- sub(" \\\\\\\\$", "", rows[length(rows)])
  writeLines(c(
    paste0("{\\shortstack{(1)\\\\Years since\\\\designation}} & {\\shortstack{(2)\\\\Protected areas and\\\\synthetic controls}}",
           " & {\\shortstack{(3)\\\\Countries}} & {\\shortstack{(4)\\\\Designation\\\\cohorts}}",
           " & {\\shortstack{(5)\\\\Donor\\\\units}} \\\\"),
    "\\midrule", rows), paste0(TB, "support.tex"))
  write.table(sh[, 1:7], sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("\n  Wrote 4 ledgers, 3 table fragments and %s\n=== Done in %s ===\n", OUT_FIG,
              elapsed_min(t_start)))
}
