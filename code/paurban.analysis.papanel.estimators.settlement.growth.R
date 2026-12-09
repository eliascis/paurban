##############################################################
### paurban.analysis.papanel.estimators.settlement.growth.R ##
### APPENDIX EXHIBIT: alternative estimators side by side ####
##############################################################
#
# Purpose: Assemble one table and one figure that put the PA-specific
#          ridge-augmented synthetic control beside every alternative estimator
#          tried on the same PAs: the plain synthetic control and the per-PA
#          synthetic difference-in-differences on the PA-specific donor pools,
#          and the cohort-level estimators on a common control pool. Each row
#          carries its pre-designation fit. Nothing is estimated here.
#
# Input:   results/paurban.analysis.papanel.sdid.settlement.growth{,.event}.csv
#          results/paurban.analysis.papanel.pooled.settlement.growth{,.event}.csv
#          results/paurban.analysis.pascm.pseudopanel.settlement.growth.avoided.csv
#
# Output:  results/paurban.analysis.papanel.estimators.settlement.growth.csv
#          pub/tables/tab.papanel.estimators.settlement.growth.tex
#          pub/figures/fig.papanel.estimators.settlement.growth.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

#################################
### parameters ##################
#################################
{
  PRE_K <- -10L:-1L
  R <- "results/paurban.analysis."
  IN_SDID    <- paste0(R, "papanel.sdid.settlement.growth.csv")
  IN_SDID_EV <- paste0(R, "papanel.sdid.settlement.growth.event.csv")
  IN_POOL    <- paste0(R, "papanel.pooled.settlement.growth.csv")
  IN_POOL_EV <- paste0(R, "papanel.pooled.settlement.growth.event.csv")
  IN_AVOIDED <- paste0(R, "pascm.pseudopanel.settlement.growth.avoided.csv")
  OUT_CSV <- paste0(R, "papanel.estimators.settlement.growth.csv")
  OUT_TEX <- "pub/tables/tab.papanel.estimators.settlement.growth.tex"
  OUT_FIG <- "pub/figures/fig.papanel.estimators.settlement.growth.pdf"

  ROWS <- data.frame(
    key = c("scm", "ascm", "sdid", "did_fe", "sdid_raw", "sdid_fe", "seq_sdid", "ppscm_nu0.5"),
    pool = c(rep("PA-specific donor pools", 3L), rep("Common control pool, by cohort", 5L)),
    label = c("Synthetic control", "Ridge-augmented synthetic control (main)",
              "Synthetic DiD",
              "DiD with fixed effects",
              "Synthetic DiD",
              "Synthetic DiD with fixed effects",
              "Sequential synthetic DiD",
              "Partially pooled synthetic control"),
    stringsAsFactors = FALSE)
}

#################################
### assemble ####################
#################################
{
  sd <- read.csv(IN_SDID); sdev <- read.csv(IN_SDID_EV)
  po <- read.csv(IN_POOL); poev <- read.csv(IN_POOL_EV)
  av <- read.csv(IN_AVOIDED, comment.char = "#")
  if (nrow(av) != 1L) stop("The avoided-total ledger must hold exactly one row.")
  observed_km2 <- av$counterfactual_settlement_expansion_km2 -
    av$total_avoided_settlement_expansion_km2

  # PA-specific rows: country block bootstrap from the per-PA comparison.
  a  <- sd[sd$sample == "main (good pre-fit)" & sd$window == "all years", ]
  a2 <- sd[sd$sample == "main (good pre-fit)" & sd$window == "through 2012", ]
  ev1 <- sdev %>% mutate(km2 = mean_m2 * n_pa / 1e6) %>% select(estimator, k, km2)
  per_pa <- data.frame(
    key = a$estimator, total_km2 = a$total_post_km2, total_se_km2 = a$total_se_km2,
    total_to_2012_km2 = a2$total_post_km2[match(a$estimator, a2$estimator)],
    uncertainty = "country block bootstrap, 1,000 replicates", stringsAsFactors = FALSE)

  # Pooled rows: country-weight bootstrap from the pooled comparison.
  b <- po[po$sample == "main", ]
  pooled <- data.frame(
    key = b$estimator, total_km2 = b$total_km2, total_se_km2 = b$total_se_km2,
    total_to_2012_km2 = b$total_to_2012_km2,
    uncertainty = "country-weight (Bayesian) bootstrap, 200 replicates",
    stringsAsFactors = FALSE)
  ev2 <- poev[poev$sample == "main", c("estimator", "k", "km2")]

  # The same PAs and the same total must come out of both comparison scripts
  # and the headline ledger.
  ascm_pool <- pooled$total_km2[pooled$key == "ascm_per_pa"]
  ascm_pa   <- per_pa$total_km2[per_pa$key == "ascm"]
  if (abs(ascm_pool - ascm_pa) > 1e-6 ||
      abs(ascm_pa + av$total_avoided_settlement_expansion_km2) > 1e-6) {
    stop("The comparison scripts and the headline ledger disagree on the main total.")
  }

  est <- bind_rows(per_pa, pooled[pooled$key != "ascm_per_pa", ])
  ev  <- bind_rows(ev1, ev2[ev2$estimator != "ascm_per_pa", ])
  pre <- ev %>% filter(k %in% PRE_K) %>% group_by(estimator) %>%
    summarise(pre_mean_km2 = mean(km2, na.rm = TRUE),
              pre_rms_km2 = sqrt(mean(km2^2, na.rm = TRUE)),
              pre_years = sum(!is.na(km2)), .groups = "drop")

  out <- ROWS %>%
    left_join(est, by = "key") %>%
    left_join(pre, by = c("key" = "estimator"))
  if (anyNA(out$total_km2) || anyNA(out$pre_mean_km2)) {
    stop("An estimator row is missing from the comparison outputs.")
  }
  out$ci_low_km2  <- out$total_km2 - stats::qnorm(0.975) * out$total_se_km2
  out$ci_high_km2 <- out$total_km2 + stats::qnorm(0.975) * out$total_se_km2
  out$share_pct   <- 100 * out$total_km2 / (observed_km2 - out$total_km2)
  out$observed_post_total_km2 <- observed_km2
  out$n_pa <- av$n_pa
  write.csv(out, OUT_CSV, row.names = FALSE)

  show <- out[, c("label", "total_km2", "total_se_km2", "share_pct",
                  "total_to_2012_km2", "pre_mean_km2", "pre_rms_km2", "pre_years")]
  num <- vapply(show, is.numeric, logical(1))
  show[num] <- lapply(show[num], function(z) round(z, 1))
  cat("=== Alternative estimators, main sample ===\n")
  write.table(show, sep = "\t", row.names = FALSE, quote = FALSE)
}

#################################
### table fragment ##############
#################################
{
  f1 <- function(x) formatC(x, format = "f", digits = 1, big.mark = ",")
  body <- character(0)
  for (pl in unique(out$pool)) {
    body <- c(body, sprintf("\\multicolumn{7}{l}{\\textit{%s}} \\\\", pl))
    o <- out[out$pool == pl, ]
    body <- c(body, sprintf(
      "\\quad %s & $%s$ & $(%s)$ & $%s$ & $%s$ & $%s$ & $%s$ \\\\",
      o$label, f1(o$total_km2), f1(o$total_se_km2), f1(o$share_pct),
      f1(o$total_to_2012_km2), f1(o$pre_mean_km2), f1(o$pre_rms_km2)))
  }
  body[length(body)] <- sub(" \\\\\\\\$", "", body[length(body)])
  lines <- c(
    paste0(" & {\\shortstack{(1)\\\\Summed gap\\\\(km\\textsuperscript{2})}}",
           " & {\\shortstack{(2)\\\\Standard\\\\error}}",
           " & {\\shortstack{(3)\\\\Share\\\\(\\%)}}",
           " & {\\shortstack{(4)\\\\Summed gap\\\\through 2012}}",
           " & {\\shortstack{(5)\\\\Mean before\\\\designation}}",
           " & {\\shortstack{(6)\\\\RMS before\\\\designation}} \\\\"),
    "\\midrule", body)
  writeLines(lines, OUT_TEX)
}

#################################
### figure ######################
#################################
{
  ref <- ev[ev$estimator == "ascm", ]
  panel_of <- function(keys, title, cols) {
    d <- bind_rows(ref, ev[ev$estimator %in% setdiff(keys, "ascm"), ])
    lab <- c(scm = "Synthetic control", ascm = "Ridge-augmented synthetic control (main)",
             sdid = "Synthetic DiD", did_fe = "DiD, country-year and biome-year effects",
             sdid_raw = "Synthetic DiD", sdid_fe = "Synthetic DiD, same fixed effects",
             seq_sdid = "Sequential synthetic DiD",
             `ppscm_nu0.5` = "Partially pooled synthetic control")
    d$series <- factor(lab[d$estimator], levels = unique(lab[keys]))
    ggplot(d[!is.na(d$km2), ], aes(x = k, y = km2, colour = series, shape = series)) +
      geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey35") +
      geom_vline(xintercept = -0.5, linewidth = 0.3, linetype = "dashed", colour = "grey35") +
      geom_line(linewidth = 0.45) + geom_point(size = 1.3) +
      scale_colour_manual(values = cols) +
      scale_x_continuous(breaks = seq(-15, 10, 5)) +
      coord_cartesian(ylim = c(-55, 30)) +
      labs(x = "Years since designation", y = NULL, title = title, colour = NULL, shape = NULL) +
      guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)) +
      theme_bw(base_size = 8.5) +
      theme(legend.position = "bottom", legend.text = element_text(size = 7),
            legend.key.height = grid::unit(9, "pt"), panel.grid.minor = element_blank(),
            plot.title = element_text(face = "bold", size = 9))
  }
  pA <- panel_of(c("ascm", "scm", "sdid"), "A  PA-specific donor pools",
                 c("black", "grey55", "#D55E00")) +
    labs(y = expression(paste("Summed difference (km"^2, " per event year)")))
  pB <- panel_of(c("ascm", "did_fe", "sdid_raw", "sdid_fe", "seq_sdid", "ppscm_nu0.5"),
                 "B  Common control pool, by cohort",
                 c("black", "grey55", "#D55E00", "#E69F00", "#0072B2", "#009E73"))
  ggsave(OUT_FIG, pA + pB, units = "cm", width = FIG_WIDTH_CM, height = 12.5,
         device = FIG_DEVICE)
  cat(sprintf("\n  Wrote %s\n  Wrote %s\n  Wrote %s\n", OUT_CSV, OUT_TEX, OUT_FIG))
}
