#####################################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.moderators.permutation.R ##
### Family-wise permutation test of the 15 moderator contrasts #####################
#####################################################################################
#
# Purpose: The pre-specified primary test of the national moderators. Whole
#          country moderator profiles are reassigned at random across countries
#          and the 15 High-minus-Low differences of summed-gap shares are
#          recomputed each time: the 13 political and economic moderators and
#          two partitions on the Polity5 score for 2000. Each contrast's permutation distribution is the
#          random-assignment placebo for that moderator; the family-wise p-value
#          compares each observed permutation p-value with the distribution of
#          the smallest p-value across the family (step-down min-p), which
#          respects the correlation among moderators and puts balanced and
#          unbalanced splits on the same footing. Holm and Benjamini-Hochberg
#          adjustments are reported alongside.
#
#          Two statistics are permuted. The raw difference is exact only if
#          countries are exchangeable, and it over-rejects when the observed
#          groups differ in how noisy their shares are, which they do: the
#          smaller group in PA terms has the noisier share. The studentized
#          difference (difference over its country-level linearization standard
#          error, recomputed in every permutation) stays valid in that case
#          (Chung and Romano 2013), and is the one the framing rule reads.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#          data/external/polity5/p5v2018.xls
#          results/paurban.analysis.pascm.pseudopanel.settlement.growth.twfe.interactions.csv
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.moderators.permutation.csv
#          pub/tables/tab.pascm.pseudopanel.settlement.growth.moderators.permutation.tex
#          pub/figures/fig.pascm.pseudopanel.settlement.growth.moderators.permutation.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(fst)
  library(ggplot2)
  library(readxl)
  library(countrycode)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  SEED  <- 20260728L
  PERMS <- 5000L
  MAX_NRMSE <- 1
  ALPHA <- 0.05

  IN_PAIR <- "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst"
  R <- "results/paurban.analysis.pascm.pseudopanel.settlement.growth."
  IN_CONTRASTS <- paste0(R, "twfe.interactions.csv")
  OUT_CSV <- paste0(R, "moderators.permutation.csv")
  OUT_TEX <- "pub/tables/tab.pascm.pseudopanel.settlement.growth.moderators.permutation.tex"
  OUT_FIG <- "pub/figures/fig.pascm.pseudopanel.settlement.growth.moderators.permutation.pdf"

  # The family: the 15 partitions displayed in the moderator figure (political
  # and economic context), 13 country fields and two partitions on the Polity5
  # score for 2000 (POLITY). PREVIOUS holds the three conservation-funding
  # partitions, which the paper does not report. They are permuted alongside
  # only to report what the adjustment would be with them included (18
  # comparisons).
  POLITY_YEAR      <- 2000L
  POLITY_MD5       <- "036d1a3232478536fd763c9f329ee22a"
  POLITY_DEMOCRACY <- 6
  POLITY_AUTOCRACY <- -6
  IN_POLITY <- "data/external/polity5/p5v2018.xls"
  POLITY <- c(polity2 = "Democracy score (2000)",
              polity2_regime = "Democracies vs autocracies (2000)")
  PREVIOUS <- c(Exp_env = "Environmental-protection spending", GBF_GEF = "Any GBFF funding",
                Total_GEF = "Total GEF funding")
  FAMILY <- c(
    GDP2000 = "GDP (aggregate, 2000)", GDP_growth2000 = "GDP growth (2000)",
    Pop_growth_rate2000 = "Population growth (2000)",
    Employ_agr2000 = "Agricultural employment (2000)", PPP_avg = "Poverty rate (mean)",
    Political_stab2000 = "Political stability (2000)", Rule_of_law2000 = "Rule of law (2000)",
    state_cap2000 = "State capacity (2000)", Liberal2000 = "Liberal institutions (2000)",
    POLITY,
    DEV = "Development index",
    PRESS = "Growth-pressure index", POL_cap = "Capacity/stability index",
    POL_rule = "Rule/rights index")
  if (length(FAMILY) != 15L) stop("The family must hold 15 partitions.")
  DECIDER <- "Liberal2000"
  ALL <- c(FAMILY, PREVIOUS)
  FIELDS <- setdiff(names(ALL), names(POLITY))   # carried by the pseudopanel
}

#################################
### country sums and profiles ###
#################################
{
  cat("=== Family-wise permutation test of the moderator contrasts ===\n")
  d <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "k", "y", "gap_ascm", "gid_0",
                                     "sd_pre", "nrmse_ascm", "flat_pre", FIELDS)) %>%
    filter(arm == 1L)
  u   <- d[!duplicated(d$pair_id), c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm")]
  scr <- papanel_pre_fit_screen(u, max_nrmse = MAX_NRMSE, require_pre_var = TRUE)
  d   <- d[d$pair_id %in% u$pair_id[scr$keep], ]

  post <- d$k >= 0L
  cty  <- sort(unique(d$gid_0))
  Tc   <- as.numeric(tapply(d$gap_ascm[post], d$gid_0[post], sum)[cty])
  Cc   <- as.numeric(tapply((d$y - d$gap_ascm)[post], d$gid_0[post], sum)[cty])
  first <- d[!duplicated(d$gid_0), ]
  M <- as.matrix(first[match(cty, first$gid_0), FIELDS])
  single <- vapply(FIELDS, function(m) {
    all(tapply(d[[m]], d$gid_0, function(z) length(unique(z))) == 1L)
  }, logical(1))
  if (!all(single)) stop("A moderator is not single-valued within country.")

  # Polity5: the 2000 score, with the country match of the splits script. Two
  # codes need a manual match for that year: Sudan, and the Federal Republic of
  # Yugoslavia, which covered Serbia and Montenegro. Both Polity5 partitions
  # read this one score.
  if (!file.exists(IN_POLITY)) {
    stop("The Polity5 file is missing: ", IN_POLITY, ". Download p5v2018.xls from the ",
         "Center for Systemic Peace (see data/README.md) and place it there.")
  }
  if (unname(tools::md5sum(IN_POLITY)) != POLITY_MD5) {
    stop("The Polity5 file is not the vintage this script was written against.")
  }
  px <- read_excel(IN_POLITY)
  px <- px[px$year == POLITY_YEAR, c("ccode", "country", "polity2")]
  px$iso3 <- suppressWarnings(countrycode(px$ccode, "p5n", "iso3c",
                                          custom_match = c(`625` = "SDN", `347` = "SRB")))
  px <- rbind(px, transform(px[px$ccode == 347, ], iso3 = "MNE"))
  if (anyDuplicated(stats::na.omit(px$iso3))) stop("Polity5 maps two rows to one country.")
  score <- px$polity2[match(cty, px$iso3)]
  M <- cbind(M, polity2 = score, polity2_regime = score)[, names(ALL)]
  nc <- length(cty)
  cat(sprintf("  %s PAs in %d countries; family of %d contrasts; %s profile permutations\n",
              fmt_n(n_distinct(d$pair_id)), nc, length(FAMILY), fmt_n(PERMS)))
}

#################################
### observed and permuted #######
#################################
{
  # High = above the ordinary median across available countries, ties Low. A
  # permutation moves a country's whole profile, missing values included, so the
  # set of values behind each median never changes.
  cuts <- apply(M, 2, stats::median, na.rm = TRUE)
  OK   <- is.finite(M)
  HIGH <- sweep(M, 2, cuts, ">") & OK
  LOW  <- !HIGH & OK
  # The Polity5 regime classes are not a median split: democracies are High,
  # autocracies are Low and the countries in between are in neither group.
  HIGH[, "polity2_regime"] <- OK[, "polity2_regime"] & M[, "polity2_regime"] >= POLITY_DEMOCRACY
  LOW[, "polity2_regime"]  <- OK[, "polity2_regime"] & M[, "polity2_regime"] <= POLITY_AUTOCRACY

  # Difference of the two shares and its country-level linearization standard
  # error, for country x replicate logical matrices.
  contrast <- function(high, low) {
    part <- function(g) {
      n  <- colSums(g); sC <- colSums(Cc * g); sT <- colSums(Tc * g)
      r  <- sT / sC
      ss <- colSums(Tc^2 * g) - 2 * r * colSums(Tc * Cc * g) + r^2 * colSums(Cc^2 * g)
      list(share = 100 * r, var = 100^2 * (n / (n - 1)) * ss / sC^2, ok = sC > 0 & n > 1)
    }
    h <- part(high); l <- part(low)
    ok <- h$ok & l$ok
    list(delta = ifelse(ok, h$share - l$share, NA_real_),
         t = ifelse(ok, (h$share - l$share) / sqrt(h$var + l$var), NA_real_))
  }
  obs_l <- lapply(seq_along(ALL), function(j) contrast(matrix(HIGH[, j]), matrix(LOW[, j])))
  obs   <- vapply(obs_l, function(z) z$delta, numeric(1)); names(obs) <- names(ALL)
  obs_t <- vapply(obs_l, function(z) z$t, numeric(1));     names(obs_t) <- names(ALL)

  set.seed(SEED)
  P <- vapply(seq_len(PERMS), function(b) sample.int(nc), integer(nc))   # nc x PERMS
  perm_l <- lapply(seq_along(ALL), function(j) {
    contrast(matrix(HIGH[P, j], nrow = nc), matrix(LOW[P, j], nrow = nc))
  })
  perm   <- vapply(perm_l, function(z) z$delta, numeric(PERMS))          # PERMS x family
  perm_t <- vapply(perm_l, function(z) z$t, numeric(PERMS))
  colnames(perm) <- colnames(perm_t) <- names(ALL)
  if (anyNA(perm) || anyNA(perm_t)) {
    stop(sprintf("%d permuted contrasts have a non-positive group counterfactual.", sum(is.na(perm))))
  }

  # Unadjusted two-sided permutation p-values, then step-down min-p (Westfall
  # and Young): each permuted statistic is first turned into its own
  # permutation p-value, so contrasts are comparable.
  adjust <- function(o, pm) {
    p_un <- vapply(seq_along(o), function(j) (1 + sum(abs(pm[, j]) >= abs(o[j]))) / (1 + PERMS),
                   numeric(1))
    p_null <- apply(abs(pm), 2, function(z) (PERMS - rank(z, ties.method = "min") + 1) / PERMS)
    ord <- order(p_un); p_fw <- numeric(length(o))
    for (r in seq_along(ord)) {
      rest <- ord[r:length(ord)]
      minp <- apply(p_null[, rest, drop = FALSE], 1, min)
      p_fw[ord[r]] <- (1 + sum(minp <= p_un[ord[r]])) / (1 + PERMS)
    }
    p_fw[ord] <- cummax(p_fw[ord])
    list(p = stats::setNames(p_un, names(o)), fw = stats::setNames(p_fw, names(o)))
  }
  fam <- names(FAMILY)
  stu_all <- adjust(obs_t, perm_t)                       # with the three funding comparisons: 18
  obs <- obs[fam]; obs_t <- obs_t[fam]
  perm <- perm[, fam, drop = FALSE]; perm_t <- perm_t[, fam, drop = FALSE]
  HIGH <- HIGH[, fam, drop = FALSE]; LOW <- LOW[, fam, drop = FALSE]
  raw <- adjust(obs, perm)
  stu <- adjust(obs_t, perm_t)
  p_perm <- stu$p; p_fw <- stu$fw
}

#################################
### ledger ######################
#################################
{
  ix <- read.csv(IN_CONTRASTS, comment.char = "#")
  ix <- ix[match(names(FAMILY), ix$moderator), ]
  if (anyNA(ix$moderator) || max(abs(ix$interaction_estimate - obs)) > 1e-6) {
    stop("The contrasts recomputed from country sums do not reproduce the moderator ledger.")
  }
  out <- data.frame(
    moderator = names(FAMILY), display_label = unname(FAMILY),
    n_countries_low = colSums(LOW), n_countries_high = colSums(HIGH),
    n_pa_low = ix$n_pa_low, n_pa_high = ix$n_pa_high,
    low_share_pct = ix$low_estimate, high_share_pct = ix$high_estimate,
    contrast_pp = obs,
    contrast_se_pp = obs / obs_t,
    contrast_t = obs_t,
    perm_mean_pp = colMeans(perm), perm_sd_pp = apply(perm, 2, stats::sd),
    perm_p025_pp = apply(perm, 2, stats::quantile, 0.025, names = FALSE),
    perm_p975_pp = apply(perm, 2, stats::quantile, 0.975, names = FALSE),
    p_permutation = p_perm,
    p_familywise_minp = p_fw,
    p_familywise_minp_incl_funding = stu_all$fw[fam],
    q_bh_incl_funding = stats::p.adjust(stu_all$p, "BH")[fam],
    p_holm = stats::p.adjust(p_perm, "holm"),
    q_bh = stats::p.adjust(p_perm, "BH"),
    p_permutation_raw = raw$p,
    p_familywise_minp_raw = raw$fw,
    p_bootstrap_nominal = ix$interaction_p,
    permutations = PERMS, seed = SEED,
    test = paste0("country moderator profiles permuted across countries; two-sided; ",
                  "studentized difference (country-level linearization SE) is primary, raw ",
                  "difference reported in the _raw columns; family-wise p by step-down min-p ",
                  "over the 15 contrasts; _incl_funding adds the three funding contrasts of the submitted version"),
    row.names = NULL, stringsAsFactors = FALSE)
  out$passes_familywise_05 <- out$p_familywise_minp < ALPHA
  write.csv(out, OUT_CSV, row.names = FALSE)

  show <- out[order(out$p_permutation),
              c("moderator", "n_countries_low", "n_countries_high", "contrast_pp",
                "contrast_se_pp", "contrast_t", "p_permutation", "p_familywise_minp",
                "p_holm", "q_bh", "p_permutation_raw", "p_familywise_minp_raw",
                "p_bootstrap_nominal")]
  num <- vapply(show, is.numeric, logical(1))
  show[num] <- lapply(show[num], function(z) round(z, 3))
  write.table(show, sep = "\t", row.names = FALSE, quote = FALSE)
  dec <- out[out$moderator == DECIDER, ]
  cat(sprintf(paste0("\n  DECIDER %s: contrast %.1f pp (t = %.2f)\n",
                     "    studentized: permutation p = %.4f; family-wise p = %.4f -> %s the rule at %.2f\n",
                     "    raw difference: permutation p = %.4f; family-wise p = %.4f\n"),
              DECIDER, dec$contrast_pp, dec$contrast_t, dec$p_permutation, dec$p_familywise_minp,
              if (dec$passes_familywise_05) "PASSES" else "FAILS", ALPHA,
              dec$p_permutation_raw, dec$p_familywise_minp_raw))
  cat(sprintf("  contrasts with family-wise p < %.2f: %d of %d\n", ALPHA,
              sum(out$passes_familywise_05), nrow(out)))
}

#################################
### table and figure ############
#################################
{
  f1 <- function(x) formatC(x, format = "f", digits = 1)
  f3 <- function(x) formatC(x, format = "f", digits = 3)
  # The paper adjusts with Benjamini-Hochberg everywhere;
  # the step-down and Holm values stay in the ledger only.
  rows <- sprintf("%s & %d / %d & $%s$ & $[%s, %s]$ & $%s$ & $%s$ \\\\",
                  out$display_label, out$n_countries_low, out$n_countries_high,
                  f1(out$contrast_pp), f1(out$perm_p025_pp), f1(out$perm_p975_pp),
                  f3(out$p_permutation), f3(out$q_bh))
  rows[length(rows)] <- sub(" \\\\\\\\$", "", rows[length(rows)])
  writeLines(c(
    paste0("{\\shortstack{(1)\\\\Moderator}} & {\\shortstack{(2)\\\\Countries\\\\Low / High}}",
           " & {\\shortstack{(3)\\\\High $-$ Low\\\\(pp)}} & {\\shortstack{(4)\\\\Placebo\\\\95\\% range}}",
           " & {\\shortstack{(5)\\\\Permutation\\\\$p$}} & {\\shortstack{(6)\\\\Adjusted\\\\$p$}} \\\\"),
    "\\midrule", rows), OUT_TEX)

  pd <- out
  pd$display_label <- factor(pd$display_label, levels = rev(unname(FAMILY)))
  p <- ggplot(pd, aes(y = display_label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.4) +
    geom_segment(aes(x = perm_p025_pp, xend = perm_p975_pp, yend = display_label),
                 colour = "grey70", linewidth = 2.6, lineend = "round") +
    geom_point(aes(x = contrast_pp), shape = 23, size = 2.4, fill = "black", colour = "black") +
    labs(x = "High minus Low, percentage points", y = NULL) +
    theme_minimal(base_size = 9) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          legend.position = "bottom", axis.text.y = element_text(colour = "black"))
  ggsave(OUT_FIG, p, units = "cm", width = FIG_WIDTH_CM, height = 12, device = FIG_DEVICE)
  cat(sprintf("\n  Wrote %s\n  Wrote %s\n  Wrote %s\n=== Done in %s ===\n", OUT_CSV, OUT_TEX,
              OUT_FIG, elapsed_min(t_start)))
}
