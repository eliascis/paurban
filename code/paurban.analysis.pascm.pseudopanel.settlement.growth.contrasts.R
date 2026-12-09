########################################################################
### paurban.analysis.pascm.pseudopanel.settlement.growth.contrasts.R ###
### Formal contrasts between subgroups of protected areas #############
########################################################################
#
# Purpose: Test the differences between PA subgroups that the text compares,
#          on the shared summed-gap estimand (pascm_summed_gap() in the config).
#          A significant share in one subgroup and an insignificant one in
#          another do not establish a difference, so each contrast evaluates
#          both groups on the same matching-stratum bootstrap draws and reports
#          the difference of their shares with its own standard error:
#          multi-use minus strict management, each ownership category minus all
#          other PAs, and the largest minus the smallest size class.
#
# Input:   data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst
#
# Output:  results/paurban.analysis.pascm.pseudopanel.settlement.growth.contrasts.csv
#          pub/tables/tab.pascm.pseudopanel.settlement.growth.contrasts.tex

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(fst)
})

#################################
### parameters ##################
#################################
{
  SEED <- 20260728L
  BOOT <- 1000L
  MAX_NRMSE <- 1
  MIN_N_PA_GROUP <- 10L
  IN_PAIR <- "data/store/paurban.data.pascm.pseudopanel.settlement.growth.fst"
  OUT_CSV <- "results/paurban.analysis.pascm.pseudopanel.settlement.growth.contrasts.csv"
  OUT_TEX <- "pub/tables/tab.pascm.pseudopanel.settlement.growth.contrasts.tex"
}

#################################
### main sample #################
#################################
{
  cat("=== Formal contrasts between PA subgroups ===\n")
  pascm_require_wdpa_cols(IN_PAIR, c("iucn_class", "own_type", "size_class"))
  d <- read_fst(IN_PAIR, columns = c("pair_id", "arm", "k", "y", "gap_ascm", "gid_0",
                                     "stratum_id", "sd_pre", "nrmse_ascm", "flat_pre",
                                     "iucn_class", "own_type", "size_class", "n_cells")) %>%
    filter(arm == 1L)
  u   <- d[!duplicated(d$pair_id), c("pair_id", "flat_pre", "sd_pre", "nrmse_ascm")]
  scr <- papanel_pre_fit_screen(u, max_nrmse = MAX_NRMSE, require_pre_var = TRUE)
  d   <- d[d$pair_id %in% u$pair_id[scr$keep], ]
  d$cf <- d$y - d$gap_ascm; d$post <- d$k >= 0L
  if (anyNA(d[c("iucn_class", "own_type", "size_class", "stratum_id")])) {
    stop("A PA attribute needed for the contrasts is missing.")
  }
  pa <- d[!duplicated(d$pair_id), ]
  cat(sprintf("  main sample: %s PAs\n", fmt_n(nrow(pa))))
  cat("  IUCN classes: ", paste(sprintf("%s (%s)", names(table(pa$iucn_class)), table(pa$iucn_class)), collapse = "; "), "\n", sep = "")
  cat("  size classes: ", paste(sprintf("%s (%s)", names(table(pa$size_class)), table(pa$size_class)), collapse = "; "), "\n", sep = "")

  # `a` minus `b`, both logical over PA-year rows, on the same stratum draws.
  contrast <- function(dimension, label_a, label_b, a, b) {
    use <- a | b
    g   <- factor(ifelse(a[use], "a", "b"), levels = c("a", "b"))
    set.seed(SEED)
    sg <- pascm_summed_gap(d$gap_ascm[use], d$cf[use], d$post[use], d$stratum_id[use],
                           group = g, boot = BOOT, joint = TRUE)
    bs <- attr(sg, "boot_share")
    dl <- sg$share_pct[1L] - sg$share_pct[2L]
    se <- stats::sd(bs[, "a"] - bs[, "b"], na.rm = TRUE)
    data.frame(
      dimension = dimension, group_a = label_a, group_b = label_b,
      n_pa_a = n_distinct(d$pair_id[a]), n_pa_b = n_distinct(d$pair_id[b]),
      n_strata_a = n_distinct(d$stratum_id[a]), n_strata_b = n_distinct(d$stratum_id[b]),
      share_a_pct = sg$share_pct[1L], share_a_se_pct = sg$share_se_pct[1L],
      share_b_pct = sg$share_pct[2L], share_b_se_pct = sg$share_se_pct[2L],
      difference_pp = dl, difference_se_pp = se,
      difference_ci_low_pp = dl - stats::qnorm(0.975) * se,
      difference_ci_high_pp = dl + stats::qnorm(0.975) * se,
      p_value = 2 * stats::pnorm(-abs(dl / se)),
      replicates_dropped = sum(!is.finite(bs[, "a"] - bs[, "b"])),
      stringsAsFactors = FALSE)
  }
}

#################################
### contrasts ###################
#################################
{
  strict <- d$iucn_class == "Strict protection"
  multi  <- d$iucn_class == "Less strict"
  nrep   <- d$iucn_class == "Not Reported"
  if (!any(strict) || !any(multi) || !any(nrep)) {
    stop("The IUCN management classes are not labelled as this script expects.")
  }
  res <- list(
    contrast("Management category", "Multi-use (V-VI)", "Strict protection (Ia-IV)", multi, strict),
    contrast("Management category", "Not reported", "Strict protection (Ia-IV)", nrep, strict),
    contrast("Management category", "Multi-use (V-VI)", "Not reported", multi, nrep))

  own_n <- table(pa$own_type)
  for (o in names(own_n)[own_n >= MIN_N_PA_GROUP]) {
    res[[length(res) + 1L]] <- contrast("Ownership", o, "All other PAs",
                                        d$own_type == o, d$own_type != o)
  }

  sz <- pa %>% group_by(size_class) %>% summarise(med = stats::median(n_cells), .groups = "drop") %>%
    arrange(med)
  size_label <- c("class 1" = "Size $<$10 km\\textsuperscript{2}",
                  "class 2" = "Size 10 to $<$500 km\\textsuperscript{2}",
                  "class 3" = "Size 500 to $<$2,000 km\\textsuperscript{2}",
                  "class 4" = "Size $\\geq$2,000 km\\textsuperscript{2}")
  if (!all(as.character(sz$size_class) %in% names(size_label)) ||
      !identical(as.character(sz$size_class), names(size_label))) {
    stop("The size classes are not the four ordered Pathreat classes.")
  }
  res[[length(res) + 1L]] <- contrast(
    "Size class", size_label[[nrow(sz)]], size_label[[1L]],
    d$size_class == sz$size_class[nrow(sz)], d$size_class == sz$size_class[1L])

  out <- bind_rows(res)
  # Benjamini-Hochberg adjustment over every contrast in the table
  out$p_bh <- stats::p.adjust(out$p_value, method = "BH")
  out$estimand <- "difference of summed-gap shares (group a minus group b)"
  out$uncertainty <- sprintf("joint matching-stratum block bootstrap, %d replicates, seed %d; normal p-value",
                             BOOT, SEED)
  write.csv(out, OUT_CSV, row.names = FALSE)

  show <- out[, c("dimension", "group_a", "group_b", "n_pa_a", "n_pa_b", "share_a_pct",
                  "share_b_pct", "difference_pp", "difference_se_pp", "p_value")]
  num <- vapply(show, is.numeric, logical(1))
  show[num] <- lapply(show[num], function(z) round(z, 3))
  write.table(show, sep = "\t", row.names = FALSE, quote = FALSE)

  f1  <- function(x) formatC(x, format = "f", digits = 1, big.mark = ",")
  int <- function(x) formatC(x, format = "d", big.mark = ",")
  star <- function(p) ifelse(p < 0.01, "^{***}", ifelse(p < 0.05, "^{**}", ifelse(p < 0.10, "^{*}", "")))
  f2  <- function(x) formatC(x, format = "f", digits = 2)
  body <- character(0)
  for (dm in unique(out$dimension)) {
    o <- out[out$dimension == dm, ]
    # Only the pooled comparator for ownership has no group estimate in the figures.
    other_share <- if (dm == "Ownership") sprintf("$%s$", f1(o$share_b_pct)) else ""
    body <- c(body, sprintf("\\multicolumn{8}{l}{\\textit{%s}} \\\\", dm),
              sprintf("\\quad %s minus %s & %s & %s & %s & $%s%s$ & $(%s)$ & $%s$ & $%s$ \\\\",
                      o$group_a, tolower(substr(o$group_b, 1, 1)) %>% paste0(substring(o$group_b, 2)),
                      int(o$n_pa_a), int(o$n_pa_b), other_share,
                      f1(o$difference_pp), star(o$p_value), f1(o$difference_se_pp),
                      f2(o$p_value), f2(o$p_bh)))
  }
  body[length(body)] <- sub(" \\\\\\\\$", "", body[length(body)])
  writeLines(c(
    paste0("{\\shortstack{(1)\\\\Contrast}} & {\\shortstack{(2)\\\\PAs,\\\\first group}}",
           " & {\\shortstack{(3)\\\\PAs,\\\\second group}} & {\\shortstack{(4)\\\\Share, all\\\\other PAs (\\%)}}",
           " & {\\shortstack{(5)\\\\Difference\\\\(pp)}} & {\\shortstack{(6)\\\\Standard\\\\error}}",
           " & {\\shortstack{(7)\\\\$p$}} & {\\shortstack{(8)\\\\Adjusted\\\\$p$}} \\\\"),
    "\\midrule", body), OUT_TEX)
  cat(sprintf("\n  Wrote %s\n  Wrote %s\n", OUT_CSV, OUT_TEX))
}
