######################################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.ownership-hotspots.fig.R ###
### Main-text figure: ownership types and hotspot ecosystem groups ##################
######################################################################################
#
# Purpose: Draw the main-text figure that shows the settlement-growth effect by
#          ownership type (panel A) and by ecosystem group of the biodiversity
#          hotspots, with the protected areas outside hotspots (panel B), on one
#          shared axis. Nothing is estimated here: the rows, their intervals and
#          their adjustment for multiple comparisons come from the two ledgers.
#
# Input:   results/paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.by-ownership.csv
#          results/paurban.analysis.pascm.pseudopanel.settlement.growth.by-hotspot.groups.csv
#
# Output:  pub/figures/fig.pascm.pseudopanel.settlement.growth.ownership-hotspots.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

#################################
### parameters ##################
#################################
{
  R <- "results/paurban.analysis.pascm.pseudopanel.settlement.growth."
  IN_OWN    <- paste0(R, "twfe.by-ownership.csv")
  IN_GROUPS <- paste0(R, "by-hotspot.groups.csv")
  OUT_FIG   <- file.path(paths$figures_dir,
                         "fig.pascm.pseudopanel.settlement.growth.ownership-hotspots.pdf")
  OUTSIDE_LABEL <- "Outside hotspots"
  FIG_HEIGHT_CM <- 13.5
}

#################################
### rows ########################
#################################
{
  cat("=== Figure: ownership types and hotspot ecosystem groups ===\n")
  own <- read.csv(IN_OWN, stringsAsFactors = FALSE)
  grp <- read.csv(IN_GROUPS, stringsAsFactors = FALSE)
  need <- c("estimate", "ci_low", "ci_high", "ci_low_bh", "ci_high_bh", "n_pa", "fit_run_id")
  if (!all(need %in% names(own)) || !all(need %in% names(grp))) {
    stop("A ledger lacks an estimate, an interval, the PA count or the fit vintage.")
  }
  if (length(unique(c(own$fit_run_id, grp$fit_run_id))) != 1L) {
    stop("The ownership and the hotspot-group ledgers come from different fit vintages.")
  }
  if (nrow(grp) != 6L || sum(grp$group == OUTSIDE_LABEL) != 1L ||
      any(!is.finite(unlist(own[need[1:6]]))) || any(!is.finite(unlist(grp[need[1:6]])))) {
    stop("The ledgers do not hold complete ownership rows and six hotspot-group rows.")
  }

  # Rows are ordered by estimate; the PAs outside hotspots close their panel.
  rows <- function(x, label) {
    x <- x[order(x$estimate), ]
    x <- rbind(x[x[[label]] != OUTSIDE_LABEL, ], x[x[[label]] == OUTSIDE_LABEL, ])
    x$axis_label <- sprintf("%s  (%s PAs)", x[[label]],
                            formatC(x$n_pa, format = "d", big.mark = ","))
    x$axis_label <- factor(x$axis_label, levels = rev(x$axis_label))
    x$outside <- x[[label]] == OUTSIDE_LABEL
    x
  }
  d_own <- rows(own, "own_type")
  d_grp <- rows(grp, "group")
  cat(sprintf("  %d ownership types, %d hotspot groups and the PAs outside hotspots\n",
              nrow(d_own), nrow(d_grp) - 1L))
}

#################################
### figure ######################
#################################
{
  WIDTH  <- c("95% confidence interval" = 0.85, "Adjusted for multiple comparisons" = 0.3)
  COLOUR <- c("95% confidence interval" = "grey20", "Adjusted for multiple comparisons" = "grey50")
  # one axis for both panels
  x_lim <- range(c(d_own$ci_low_bh, d_own$ci_high_bh, d_grp$ci_low_bh, d_grp$ci_high_bh))

  panel <- function(d, title, x_title = NULL) {
    p <- ggplot(d, aes(x = estimate, y = axis_label)) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.45) +
      # thin: interval adjusted for multiple comparisons; thick: 95% interval; no shading
      geom_segment(aes(x = ci_low_bh, xend = ci_high_bh, yend = axis_label,
                       linewidth = "Adjusted for multiple comparisons",
                       colour = "Adjusted for multiple comparisons")) +
      geom_segment(aes(x = ci_low, xend = ci_high, yend = axis_label,
                       linewidth = "95% confidence interval", colour = "95% confidence interval")) +
      geom_point(fill = "black", colour = "black", size = 2.3, shape = 21L) +
      scale_linewidth_manual(name = NULL, values = WIDTH) +
      scale_colour_manual(name = NULL, values = COLOUR) +
      scale_x_continuous(
        labels = function(x) paste0(format(x, big.mark = ",", scientific = FALSE, trim = TRUE), "%"),
        expand = expansion(mult = c(0.05, 0.04))) +
      coord_cartesian(xlim = x_lim) +
      labs(title = title, x = x_title, y = NULL) +
      theme_minimal(base_size = 9.5) +
      theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
            panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.35),
            axis.text.y = element_text(colour = "black", hjust = 1),
            axis.text.x = element_text(colour = "black"),
            axis.title.x = element_text(margin = margin(t = 8)),
            plot.title = element_text(face = "bold", size = 9.5),
            plot.title.position = "plot",
            legend.text = element_text(size = 8.5))
    if (any(d$outside)) p <- p + geom_hline(yintercept = 1.5, colour = "grey78", linewidth = 0.35)
    p
  }
  p <- patchwork::wrap_plots(
    panel(d_own, "A  Ownership type") + theme(axis.text.x = element_blank()),
    panel(d_grp, "B  Biodiversity hotspots by biome",
          x_title = "Change in settlement growth after designation (%)"),
    ncol = 1, heights = c(nrow(d_own), nrow(d_grp)), guides = "collect") &
    theme(legend.position = "bottom")
  ggsave(OUT_FIG, p, units = "cm", width = FIG_WIDTH_CM, height = FIG_HEIGHT_CM,
         device = FIG_DEVICE)
  cat(sprintf("  Wrote %s\n", OUT_FIG))
}
