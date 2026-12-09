###############################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.national-vs-local.R ##
### Development pressure: national moderators beside PA-level measures ########
###############################################################################
#
# Purpose: Put the national economic moderators beside the PA-level measures of
#          development pressure in one appendix table, so a reader can judge
#          whether national patterns reflect the pressure individual PAs face.
#          Every row is the difference of summed-gap shares between the
#          higher-pressure and the lower-pressure group. National rows and the
#          surrounding-population and ring-lights rows are read from their
#          ledgers; the accessibility contrast is computed here because its
#          ledger holds no contrast.
#
# Input:   results/…settlement.growth.twfe.interactions.csv
#          results/…settlement.growth.twfe.accessibility.csv
#          results/…settlement.growth.population.pressure.csv
#          results/…settlement.growth.light.pressure.csv
#          data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.national-vs-local.csv
#          pub/tables/tab.pascm.pseudopanel.settlement.growth.national-vs-local.tex

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(fst)
})

#################################
### parameters ##################
#################################
{
  # The seed of the accessibility, population and lights scripts, so the
  # accessibility contrast sits on the same country draws as those ledgers.
  SEED <- 20260803L
  BOOT <- 1000L
  MAX_NRMSE <- 1
  R <- "results/paurban.analysis.pascm.pseudopanel.settlement.growth."
  IN_PAIR <- "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst"
  OUT_CSV <- paste0(R, "national-vs-local.csv")
  OUT_TEX <- "pub/tables/tab.pascm.pseudopanel.settlement.growth.national-vs-local.tex"
  NATIONAL <- c(GDP2000 = "GDP (aggregate, 2000)", GDP_growth2000 = "GDP growth (2000)",
                Pop_growth_rate2000 = "Population growth (2000)",
                Employ_agr2000 = "Agricultural employment (2000)",
                PPP_avg = "Poverty rate (mean)", DEV = "Development index",
                PRESS = "Growth-pressure index")
}

#################################
### assemble ####################
#################################
{
  cat("=== National moderators beside PA-level development pressure ===\n")
  ix <- read.csv(paste0(R, "twfe.interactions.csv"), comment.char = "#")
  ix <- ix[match(names(NATIONAL), ix$moderator), ]
  if (anyNA(ix$moderator)) stop("A national moderator is missing from its ledger.")
  nat <- data.frame(
    scale = "National", measure = unname(NATIONAL),
    comparison = "above minus at-or-below the country median",
    share_low_pct = ix$low_estimate, share_high_pct = ix$high_estimate,
    difference_pp = ix$interaction_estimate, difference_se_pp = ix$interaction_se,
    p_value = ix$interaction_p, n_pa = ix$n_pa, n_countries = ix$n_countries,
    stringsAsFactors = FALSE)

  from_quintiles <- function(file, measure, type_col, key_col, top, bottom, contrast_type) {
    x <- read.csv(file, comment.char = "#")
    if ("outcome_scale" %in% names(x)) x <- x[x$outcome_scale == "percent_counterfactual", ]
    g <- x[x[[type_col]] %in% c("quintile", "group"), ]
    cr <- x[x[[type_col]] == contrast_type, ]
    if (nrow(cr) != 1L) stop("Expected exactly one contrast row in ", file)
    data.frame(
      scale = "PA level", measure = measure,
      comparison = "highest minus lowest quintile",
      share_low_pct = g$estimate[g[[key_col]] == bottom],
      share_high_pct = g$estimate[g[[key_col]] == top],
      difference_pp = cr$estimate, difference_se_pp = cr$std_error, p_value = cr$p_value,
      n_pa = cr$n_pa, n_countries = cr$n_countries, stringsAsFactors = FALSE)
  }
  pop <- from_quintiles(paste0(R, "population.pressure.csv"),
                        "Population within 50 km (2000)", "row_type", "quintile_key",
                        "Q5", "Q1", "q5_minus_q1")
  lx  <- read.csv(paste0(R, "light.pressure.csv"))
  top <- max(lx$group[lx$row_type == "group"])
  lit <- from_quintiles(paste0(R, "light.pressure.csv"),
                        "Nighttime lights within 50 km (2000)", "row_type", "group",
                        top, "Q1", "top_minus_bottom")

  # Accessibility: most accessible (Q1) minus most remote (Q5), on the draws of
  # the accessibility ledger, whose five shares and SEs must be reproduced.
  d <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "k", "y", "gap_ascm", "gid_0",
                                     "access", "sd_pre", "nrmse_ascm", "flat_pre")) %>%
    filter(arm == 1L)
  u   <- d[!duplicated(d$pair_id), ]
  scr <- papanel_pre_fit_screen(u[, c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm")],
                                max_nrmse = MAX_NRMSE, require_pre_var = TRUE)
  u   <- u[scr$keep, ]
  u$q <- cut(u$access, breaks = stats::quantile(u$access, 0:5 / 5, type = 7),
             include.lowest = TRUE, labels = paste0("Q", 1:5))
  d   <- d[d$pair_id %in% u$pair_id, ]
  d$q <- u$q[match(d$pair_id, u$pair_id)]
  set.seed(SEED)
  sg <- pascm_summed_gap(d$gap_ascm, d$y - d$gap_ascm, d$k >= 0L, d$gid_0,
                         group = d$q, boot = BOOT, joint = TRUE)
  ax <- read.csv(paste0(R, "twfe.accessibility.csv"), comment.char = "#")
  ax <- ax[match(paste0("Q", 1:5), ax$quintile_key), ]
  if (anyNA(ax$quintile_key) ||
      !isTRUE(all.equal(sg$share_pct, ax$estimate, tolerance = 1e-8)) ||
      !isTRUE(all.equal(sg$share_se_pct, ax$std_error, tolerance = 1e-8))) {
    stop("The accessibility quintile shares or their bootstrap SEs do not reproduce ",
         "the accessibility ledger, so the contrast is not on that ledger's draws.")
  }
  bs <- attr(sg, "boot_share")
  dl <- sg$share_pct[1L] - sg$share_pct[5L]
  se <- stats::sd(bs[, "Q1"] - bs[, "Q5"])
  acc <- data.frame(
    scale = "PA level", measure = "Travel time to a city of 50,000 (2000)",
    comparison = "most accessible minus most remote quintile",
    share_low_pct = sg$share_pct[5L], share_high_pct = sg$share_pct[1L],
    difference_pp = dl, difference_se_pp = se, p_value = 2 * stats::pnorm(-abs(dl / se)),
    n_pa = nrow(u), n_countries = length(unique(u$gid_0)), stringsAsFactors = FALSE)

  out <- bind_rows(nat, pop, lit, acc)
  out$estimand <- "difference of summed-gap shares, higher-pressure minus lower-pressure group"
  out$uncertainty <- "joint country block bootstrap of the difference; nominal normal p-value"
  write.csv(out, OUT_CSV, row.names = FALSE)

  show <- out[, c("scale", "measure", "share_low_pct", "share_high_pct", "difference_pp",
                  "difference_se_pp", "p_value", "n_pa")]
  num <- vapply(show, is.numeric, logical(1))
  show[num] <- lapply(show[num], function(z) round(z, 2))
  write.table(show, sep = "\t", row.names = FALSE, quote = FALSE)

  f1 <- function(x) formatC(x, format = "f", digits = 1)
  body <- character(0)
  for (s in unique(out$scale)) {
    o <- out[out$scale == s, ]
    body <- c(body, sprintf("\\multicolumn{5}{l}{\\textit{%s}} \\\\", s),
              sprintf("\\quad %s & $%s$ & $%s$ & $%s$ & $(%s)$ \\\\", o$measure,
                      f1(o$share_low_pct), f1(o$share_high_pct), f1(o$difference_pp),
                      f1(o$difference_se_pp)))
  }
  body[length(body)] <- sub(" \\\\\\\\$", "", body[length(body)])
  writeLines(c(
    paste0("{\\shortstack{(1)\\\\Measure}} & {\\shortstack{(2)\\\\Share, lower\\\\group (\\%)}}",
           " & {\\shortstack{(3)\\\\Share, higher\\\\group (\\%)}} & {\\shortstack{(4)\\\\Difference\\\\(pp)}}",
           " & {\\shortstack{(5)\\\\Standard\\\\error}} \\\\"),
    "\\midrule", body), OUT_TEX)
  cat(sprintf("\n  Wrote %s\n  Wrote %s\n", OUT_CSV, OUT_TEX))
}
