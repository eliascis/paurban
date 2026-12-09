##############################################################
### paurban.analysis.papanel.scm.complementary.fig.R ########
### MATCHING-STRATUM SI EXHIBIT: BUILT-UP + LIGHTS ############
##############################################################
#
# Purpose: Draw the two complementary PA-level augmented-SCM gap paths used in
#          the Supplementary Information. The script re-aggregates stored gap
#          paths with Figure 1A's matching-stratum block bootstrap. It does not
#          read donor pools, estimate weights, or refit an SCM.
#
# Inputs:  results/paurban.analysis.papanel.scm.{built,lights}.gaps.fst
#          results/paurban.analysis.papanel.scm.{built,lights}.diag.csv
#          data/store/paurban.data.papanel.parquet (baseline + stratum_id)
#
# Outputs: results/paurban.analysis.papanel.scm.complementary.csv
#          pub/figures/fig.papanel.scm.complementary.pdf

source("code/paurban.config.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

t_start <- proc.time()

#################################
### parameters ##################
#################################
{
  SEED  <- 20260728L
  BOOT  <- 1000L
  Z_95  <- qnorm(0.975)

  REQUIRE_PRE_VAR <- TRUE
  MAX_NRMSE       <- 1

  SIGNIFICANCE_LEVELS <- c("p >= 0.10", "p < 0.10", "p < 0.05")
  SIGNIFICANCE_FILL <- c(
    "p >= 0.10" = "white",
    "p < 0.10"  = "grey70",
    "p < 0.05"  = "black"
  )
  significance_level_of <- function(p) {
    factor(
      ifelse(p < 0.05, "p < 0.05",
             ifelse(p < 0.10, "p < 0.10", "p >= 0.10")),
      levels = SIGNIFICANCE_LEVELS
    )
  }

  paths$pscm_complementary_csv <- file.path(
    paths$results_dir, "paurban.analysis.papanel.scm.complementary.csv")
  paths$pscm_complementary_fig <- file.path(
    paths$figures_dir, "fig.papanel.scm.complementary.pdf")
  dir.create(paths$results_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(paths$figures_dir, recursive = TRUE, showWarnings = FALSE)

  specs <- list(
    built = list(
      outcome = "built",
      label = "Built-up area",
      panel_title = "A  Built-up area",
      k = -5L:4L,
      x_label = "Epochs since designation (5-year steps)",
      x_breaks = -5L:4L,
      y_label = "Difference in built-up area\n(1,000 m² per PA)",
      display_scale = 1000
    ),
    lights = list(
      outcome = "lights",
      label = "Nighttime lights",
      panel_title = "B  Nighttime lights",
      k = -10L:10L,
      x_label = "Years since designation",
      x_breaks = seq(-10L, 10L, by = 5L),
      y_label = "Difference in nighttime lights\n(DN summed over the PA)",
      display_scale = 1
    )
  )
}

#################################
### inputs and provenance ########
#################################
{
  cat("=== Complementary PA-level SCM gap exhibit ===\n")

  read_outcome_inputs <- function(spec) {
    gap_path <- file.path(
      paths$results_dir,
      sprintf("paurban.analysis.papanel.scm.%s.gaps.fst", spec$outcome))
    diag_path <- file.path(
      paths$results_dir,
      sprintf("paurban.analysis.papanel.scm.%s.diag.csv", spec$outcome))

    if (!file.exists(gap_path)) {
      stop("Gap database not found: ", gap_path)
    }
    if (!file.exists(diag_path)) {
      stop("SCM diagnostics not found: ", diag_path)
    }

    gaps <- read_fst(gap_path)
    diag <- read.csv(diag_path, comment.char = "#")
    validate_papanel_scm_artifacts(gaps, diag)

    required_gaps <- c(
      "pa_uid", "run_id", "gid_0", "year", "k", "gap_ascm", "sample")
    required_diag <- c("pa_uid", "run_id", "sd_pre", "nrmse_ascm")
    miss_gaps <- setdiff(required_gaps, names(gaps))
    miss_diag <- setdiff(required_diag, names(diag))
    if (length(miss_gaps)) {
      stop(spec$label, " gap database lacks: ", paste(miss_gaps, collapse = ", "))
    }
    if (length(miss_diag)) {
      stop(spec$label, " diagnostics lack: ", paste(miss_diag, collapse = ", "))
    }

    run_id <- unique(gaps$run_id)
    if (length(run_id) != 1L || is.na(run_id) || !nzchar(run_id)) {
      stop(spec$label, " gap database does not carry one nonblank run_id.")
    }
    if (!identical(run_id, unique(diag$run_id))) {
      stop(spec$label, " gap and diagnostic run_id values disagree.")
    }

    cat(sprintf("  %-16s %s PAs, run_id %s\n", spec$label,
                fmt_n(length(unique(gaps$pa_uid))), run_id))
    list(gaps = gaps, diag = diag, run_id = run_id)
  }

  inputs <- lapply(specs, read_outcome_inputs)
  all_pa_ids <- sort(unique(unlist(lapply(inputs, function(x) x$diag$pa_uid))))
  baseline <- papanel_main_baseline_sample(all_pa_ids)
  if (!"stratum_id" %in% names(baseline)) {
    stop("papanel_main_baseline_sample() does not return stratum_id.")
  }
  baseline$stratum_id <- as.character(baseline$stratum_id)
  if (anyNA(baseline$stratum_id) || any(!nzchar(baseline$stratum_id))) {
    stop("The treated-PA baseline carries a missing or blank stratum_id.")
  }
  assert_unique(baseline$pa_uid, "treated-PA baseline mapping")
}

#################################
### downstream samples ###########
#################################
{
  screen_outcome <- function(input, spec) {
    diag <- input$diag
    ib <- match(diag$pa_uid, baseline$pa_uid)
    if (anyNA(ib)) {
      stop(spec$label, " diagnostics include PAs absent from the baseline mapping.")
    }

    prefit <- papanel_pre_fit_screen(
      diag, max_nrmse = MAX_NRMSE,
      require_pre_var = REQUIRE_PRE_VAR, quiet = TRUE)
    keep <- baseline$baseline_developed[ib] & prefit$keep
    if (!any(keep)) stop(spec$label, " reporting screen excludes every PA.")

    keep_ids <- diag$pa_uid[keep]
    gaps <- input$gaps[
      input$gaps$pa_uid %in% keep_ids & input$gaps$k %in% spec$k, ]
    gaps$stratum_id <- baseline$stratum_id[
      match(gaps$pa_uid, baseline$pa_uid)]
    if (anyNA(gaps$stratum_id) || any(!nzchar(gaps$stratum_id))) {
      stop(spec$label, " gap rows could not be assigned to matching strata.")
    }
    assert_unique(
      paste(gaps$pa_uid, gaps$k, sep = "\r"),
      paste0(spec$label, " PA-event-time key"))

    missing_k <- setdiff(spec$k, sort(unique(gaps$k)))
    if (length(missing_k)) {
      stop(spec$label, " has no observations at k = ",
           paste(missing_k, collapse = ", "))
    }

    k_lo <- as.integer(max(tapply(gaps$k, gaps$pa_uid, min)))
    k_hi <- as.integer(min(tapply(gaps$k, gaps$pa_uid, max)))
    sample_label <- paste0(
      unique(gaps$sample), " | ", PA_MAIN_BASELINE_LABEL,
      " | good pre-fit: sd_pre > 0 & nrmse_ascm <= ", MAX_NRMSE)
    if (length(sample_label) != 1L) {
      stop(spec$label, " gaps carry more than one sample label.")
    }

    at_zero <- gaps[gaps$k == 0L, ]
    cat(sprintf(
      paste0("  %-16s kept %s PAs at designation, %s countries, %s strata; ",
             "common support k=%d..%d\n"),
      spec$label, fmt_n(nrow(at_zero)),
      fmt_n(length(unique(at_zero$gid_0))),
      fmt_n(length(unique(at_zero$stratum_id))), k_lo, k_hi))

    list(
      gaps = gaps,
      sample = sample_label,
      run_id = input$run_id,
      common_support_min = k_lo,
      common_support_max = k_hi
    )
  }

  samples <- Map(screen_outcome, inputs, specs)
}

#################################
### matching-stratum bootstrap ###
#################################
{
  wmean_by_k <- function(k, gap) {
    num <- rowsum(gap, k)
    den <- rowsum(rep.int(1, length(gap)), k)
    setNames(as.vector(num / den), rownames(num))
  }

  block_boot_se <- function(long, kk, nboot, seed) {
    set.seed(seed)
    su <- split(seq_len(nrow(long)), long$stratum_id)
    uu <- names(su)
    key <- as.character(kk)
    bs <- matrix(NA_real_, nrow = nboot, ncol = length(kk))
    for (b in seq_len(nboot)) {
      idx <- unlist(
        su[sample(uu, length(uu), replace = TRUE)], use.names = FALSE)
      bs[b, ] <- wmean_by_k(long$k[idx], long$gap[idx])[key]
    }
    finite_n <- colSums(is.finite(bs))
    if (any(finite_n < nboot)) {
      stop("Bootstrap produced incomplete event-time support: ",
           paste(key[finite_n < nboot], collapse = ", "))
    }
    list(se = apply(bs, 2, sd), finite_n = finite_n)
  }

  aggregate_outcome <- function(sample, spec) {
    gaps <- sample$gaps
    kk <- spec$k
    estimate <- unname(
      wmean_by_k(gaps$k, gaps$gap_ascm)[as.character(kk)])
    boot <- block_boot_se(
      data.frame(
        k = gaps$k,
        gap = gaps$gap_ascm,
        stratum_id = gaps$stratum_id,
        stringsAsFactors = FALSE),
      kk = kk, nboot = BOOT, seed = SEED)
    se <- boot$se
    p_value <- ifelse(se > 0, 2 * pnorm(-abs(estimate / se)), NA_real_)

    out <- data.frame(
      outcome = spec$outcome,
      outcome_label = spec$label,
      run_id = sample$run_id,
      estimator = "ascm",
      weighting = "equal_pa",
      k = kk,
      estimate = estimate,
      se = se,
      ci_lo = estimate - Z_95 * se,
      ci_hi = estimate + Z_95 * se,
      p_value = p_value,
      significance_level = as.character(significance_level_of(p_value)),
      n_pa = as.integer(table(factor(gaps$k, levels = kk))),
      n_countries = vapply(
        kk, function(z) length(unique(gaps$gid_0[gaps$k == z])), integer(1)),
      n_strata = vapply(
        kk, function(z) length(unique(gaps$stratum_id[gaps$k == z])), integer(1)),
      bootstrap_reps = BOOT,
      bootstrap_seed = SEED,
      bootstrap_finite = boot$finite_n,
      common_support_min = sample$common_support_min,
      common_support_max = sample$common_support_max,
      sample = sample$sample,
      stringsAsFactors = FALSE
    )
    if (any(!is.finite(out$estimate)) || any(!is.finite(out$se)) ||
        any(out$se <= 0) || any(!is.finite(out$ci_lo)) ||
        any(!is.finite(out$ci_hi)) || any(!is.finite(out$p_value))) {
      stop(spec$label, " aggregation produced invalid estimates or inference.")
    }
    out
  }

  results <- do.call(rbind, Map(aggregate_outcome, samples, specs))
  rownames(results) <- NULL
  assert_unique(
    paste(results$outcome, results$k, sep = "\r"),
    "complementary-figure outcome-event-time key")

  write.csv(results, paths$pscm_complementary_csv, row.names = FALSE)
  check <- read.csv(paths$pscm_complementary_csv, stringsAsFactors = FALSE)
  if (nrow(check) != nrow(results) ||
      !identical(check$outcome, results$outcome) ||
      !identical(check$k, results$k)) {
    stop("Complementary results failed CSV read-back validation.")
  }
  cat(sprintf("\n  Wrote %s (%s rows)\n",
              paths$pscm_complementary_csv, fmt_n(nrow(results))))
}

#################################
### stacked figure ###############
#################################
{
  figure_theme <- function() {
    theme_classic(base_size = FIG_BASE_SIZE) +
      theme(
        panel.grid.major.y = element_line(linewidth = 0.25, colour = "grey90"),
        panel.grid.minor = element_blank(),
        axis.text = element_text(colour = "grey20"),
        axis.title = element_text(colour = "grey10"),
        plot.title = element_text(
          size = FIG_BASE_SIZE, face = "bold", hjust = 0,
          margin = margin(b = 5)),
        legend.position = "bottom",
        plot.margin = margin(5.5, 8, 5.5, 5.5)
      )
  }

  significance_fill_scale <- function() {
    scale_fill_manual(
      values = SIGNIFICANCE_FILL,
      breaks = SIGNIFICANCE_LEVELS,
      labels = c(
        "p >= 0.10" = expression(italic(p) >= 0.10),
        "p < 0.10" = expression(italic(p) < 0.10),
        "p < 0.05" = expression(italic(p) < 0.05)
      ),
      drop = FALSE,
      name = "Significance level",
      guide = guide_legend(
        direction = "horizontal",
        title.position = "top", title.hjust = 0.5,
        override.aes = list(shape = 21L, size = 2.8))
    )
  }

  panel_of <- function(spec) {
    d <- results[results$outcome == spec$outcome, ]
    d <- d[order(d$k), ]
    d$significance_level <- factor(
      d$significance_level, levels = SIGNIFICANCE_LEVELS)
    d$estimate_display <- d$estimate / spec$display_scale
    d$ci_lo_display <- d$ci_lo / spec$display_scale
    d$ci_hi_display <- d$ci_hi / spec$display_scale

    ggplot(d, aes(x = k, y = estimate_display)) +
      geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey25") +
      geom_vline(
        xintercept = -0.5, linetype = "dashed", linewidth = 0.25,
        colour = "grey45") +
      geom_segment(
        aes(xend = k, y = ci_lo_display, yend = ci_hi_display),
        linewidth = 0.55, colour = "black") +
      geom_line(linewidth = 0.55, colour = "black") +
      geom_point(
        aes(fill = significance_level), size = 2.8, shape = 21L,
        stroke = 0.8, colour = "black") +
      significance_fill_scale() +
      scale_x_continuous(breaks = spec$x_breaks) +
      scale_y_continuous(breaks = scales::pretty_breaks(n = 5)) +
      coord_cartesian(
        xlim = range(spec$k) + c(-0.5, 0.5), expand = FALSE) +
      labs(
        x = spec$x_label,
        y = spec$y_label,
        title = spec$panel_title) +
      figure_theme()
  }

  panels <- lapply(specs, panel_of)
  figure <- (panels[["built"]] / panels[["lights"]]) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

  ggsave(
    paths$pscm_complementary_fig, plot = figure,
    units = "cm", width = FIG_WIDTH_CM, height = 11,
    device = FIG_DEVICE)
  cat(sprintf("  Wrote %s\n", paths$pscm_complementary_fig))
}

cat(sprintf(
  "\n=== Complementary PA-level SCM gap exhibit complete (%s) ===\n",
  elapsed_min(t_start)))
cat("Results: ", paths$pscm_complementary_csv, "\n", sep = "")
cat("Figure:  ", paths$pscm_complementary_fig, "\n", sep = "")
