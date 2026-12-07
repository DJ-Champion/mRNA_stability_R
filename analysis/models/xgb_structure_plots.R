# =============================================================================
# Figures for the Without Structure / With Structure comparison — rendering only, no modelling
# =============================================================================
# Every figure here is built from tables already written to disk by
# xgb_structure_comparison.R. Nothing in this file fits, tunes or predicts
# anything, and it never loads the fitted models.
#
# WHY IT IS SEPARATE. Tuning is the great majority of the comparison script's
# runtime and every figure takes about a second. Restyling a plot should not
# cost a re-tune, so:
#
#   Rscript analysis/models/xgb_structure_plots.R      # figures only, ~5 s
#   Rscript analysis/models/xgb_structure_comparison.R # models, then figures
#
# The comparison script sources this file at the end, so a full run still
# produces everything in one command AND this file's inputs are exercised on
# every run — it cannot silently rot against a changed table format.
#
# THE CONTRACT. This script reads; it does not compute. If a number belongs on
# a figure it must first exist in a table written by the modelling script, so
# that what is on the slide can always be traced to a file. The one thing
# computed here is arithmetic already implied by those tables (a mean, an axis
# range) — never a metric, an interval or a model quantity.
#
# Anything genuinely derived from the fitted models (gain importance, the
# redundancy regression) is computed upstream and lands here as a CSV.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
})

if (!exists("OUTPUT_DIR")) source("R/load_all.R")
if (!exists("run_dir")) source("analysis/models/xgb_structure_features.R")


# ----------------------------- Style knobs ----------------------------------
# The things worth adjusting when a figure needs to fit a slide. Edit freely;
# nothing below depends on a model.

COL_BASELINE  <- "#4C6EF5"   # the reference model
COL_STRUCTURE <- "#E8590C"   # the structure model / a conclusive result
COL_NULL      <- "grey70"    # a CI that spans zero
BASE_SIZE     <- 12
PLOT_DPI      <- 300
PLOT_FORMATS  <- c("jpg", "pdf")

RUN_DIR   <- run_dir("root")
PLOT_DIR  <- run_dir("plots")
TABLE_DIR <- run_dir("tables")
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

# The metrics that appear ON A FIGURE, and their panel order. Spearman rho is
# the headline (the primary metric since 2026-12-07, matching every other
# association in the paper); RMSE sits beside it on the slice figure because
# rho ignores the level and scale of the predictions. R² and MAE are still
# computed, bootstrapped and written to xgb_structure_delta_bootstrap.csv, so a
# reviewer asking about them gets an answer without a re-run — they are simply
# not on a figure. Adding "rsq_trad" or "mae" here puts them back.
PLOT_METRICS <- c("spearman", "rmse")

METRIC_LABEL <- c(spearman = "Spearman ρ", rsq_trad = "R²", rmse = "RMSE",
                  mae = "MAE", rsq = "r² (correlation)")

#' Order a metric column as an axis / facet factor, dropping what is not drawn.
#'
#' One place decides both which metrics appear and in what order, so a figure
#' cannot quietly disagree with PLOT_METRICS.
metric_factor <- function(x) {
  keep <- intersect(PLOT_METRICS, unique(x))
  factor(METRIC_LABEL[x], levels = unname(METRIC_LABEL[keep]))
}

#' Restrict a table to the metrics that go on figures.
plot_metrics_only <- function(df) dplyr::filter(df, metric %in% PLOT_METRICS)

# Annotation policy: a short title, and a subtitle carrying SAMPLE SIZES only.
# Interpretation belongs in the paper's figure legend, where it can be as long
# as it needs to be and is read alongside the text. A figure that argues with
# itself in 9pt grey is harder to read and impossible to typeset.
theme_xgb <- function() {
  theme_minimal(base_size = BASE_SIZE) +
    theme(plot.title    = element_text(face = "bold", size = 14),
          plot.subtitle = element_text(size = 9, colour = "grey35"),
          strip.text    = element_text(face = "bold"),
          plot.margin   = margin(6, 10, 6, 6))
}

#' Write one plot in every configured format.
#'
#' PDF goes through cairo_pdf, not R's default pdf device. The default device
#' has no UTF-8 support: it silently rendered "Spearman ρ" as "Spearman ." in
#' the PDF while the JPEG was fine, with nothing but a buried mbcsToSbcs
#' warning to show for it. Since the PDFs are the presentation assets, a
#' silently corrupted glyph is the worst possible failure mode. cairo_pdf
#' handles ρ, ² and the em dash correctly.
save_plot <- function(p, name, w = 210, h = 148, dir = PLOT_DIR) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  for (ext in PLOT_FORMATS) {
    args <- list(filename = file.path(dir, paste0(name, ".", ext)),
                 plot = p, width = w, height = h, units = "mm", dpi = PLOT_DPI)
    if (ext == "pdf") args$device <- grDevices::cairo_pdf
    do.call(ggsave, args)
  }
  message("  wrote ", file.path(dir, name), " (",
          paste(PLOT_FORMATS, collapse = ", "), ")")
}


# ----------------------------- Artefact loading -----------------------------
# Named so a missing file names the script that produces it, rather than
# failing somewhere downstream with an unhelpful "object not found".

MAIN <- "analysis/models/xgb_structure_comparison.R"

need <- function(path) {
  if (!file.exists(path)) {
    stop("missing artefact: ", path,
         "\n  run `Rscript ", MAIN, "` first", call. = FALSE)
  }
  path
}

manifest <- readRDS(need(file.path(RUN_DIR, "run_manifest.rds")))

PLOT_MODELS <- manifest$models
REFMOD      <- manifest$reference_model
STRMOD      <- manifest$structure_model

as_model <- function(x) factor(x, levels = PLOT_MODELS)

preds  <- read_csv(need(file.path(TABLE_DIR, "xgb_structure_test_predictions.csv")),
                   show_col_types = FALSE) |> mutate(model = as_model(model))
model_ci <- read_csv(need(file.path(TABLE_DIR, "xgb_structure_model_ci.csv")),
                     show_col_types = FALSE) |> mutate(model = as_model(model))
chunks <- read_csv(need(file.path(TABLE_DIR, "xgb_structure_chunk_metrics.csv")),
                   show_col_types = FALSE) |> mutate(model = as_model(model))
imp    <- read_csv(need(file.path(TABLE_DIR, "xgb_structure_gain_importance.csv")),
                   show_col_types = FALSE) |> mutate(model = as_model(model))
redun  <- read_csv(need(file.path(TABLE_DIR, "xgb_structure_redundancy.csv")),
                   show_col_types = FALSE)

N_BOOT <- manifest$n_boot
N_TEST <- manifest$n_test

# The headline metric. Runs scored before 2026-12-07 have no primary_metric in
# their manifest and no Spearman rows, and keep drawing R² as they did; rescore
# one with `XGB_NO_TUNE=1 Rscript analysis/models/xgb_structure_comparison.R`.
PRIMARY <- if (is.null(manifest$primary_metric)) "rsq_trad" else manifest$primary_metric
if (!PRIMARY %in% model_ci$metric) {
  stop("primary metric '", PRIMARY, "' is not in xgb_structure_model_ci.csv;",
       " rescore the run with XGB_NO_TUNE=1 Rscript ", MAIN, call. = FALSE)
}
PRIMARY_LAB  <- unname(METRIC_LABEL[PRIMARY])
PRIMARY_FILE <- c(spearman = "xgb_structure_spearman",
                  rsq_trad = "xgb_structure_r2")[[PRIMARY]]

MODEL_COLS <- setNames(c(COL_BASELINE, COL_STRUCTURE), PLOT_MODELS)

# Predictor counts per model are no longer on any figure — they belong in the
# paper's methods, and manifest$model_metrics / the feature-list CSV remain the
# authority. Sample sizes are the one thing the subtitles still carry, because
# a reader cannot judge an interval without n.

message("Rendering figures from ", RUN_DIR, " (", N_TEST, " held-out genes)")


# ----------------------------- 1. Held-out headline metric -------------------
# Each model's own Spearman rho (R² for an unrescored run) with its 95%
# bootstrap CI (paired resampling of the held-out genes; computed upstream into
# xgb_structure_model_ci.csv).
p_headline <- model_ci |>
  filter(metric == PRIMARY) |>
  ggplot(aes(x = value, y = fct_rev(model), colour = model)) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y",
                width = 0.15, linewidth = 0.8) +
  geom_point(size = 4) +
  scale_colour_manual(values = MODEL_COLS, guide = "none") +
  # Fixed 0-1 axis for every response, so the half-life, TE and Gini panels
  # compare directly rather than each zooming to its own CI range. (0-0.8 was
  # enough for R²; TE's rho interval reaches 0.83, and `limits` silently drops
  # anything outside it.)
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(
    title    = paste0("Held-out performance:\n", PRIMARY_LAB, " for ",
                      response_info()$label, " prediction"),
    subtitle = sprintf("%s held-out genes, %s bootstrap replicates, 95%% CI",
                       format(N_TEST, big.mark = ","),
                       format(N_BOOT, big.mark = ",")),
    x = PRIMARY_LAB, y = NULL
  ) +
  theme_xgb() +
  theme(panel.grid.major.y = element_blank())

save_plot(p_headline, PRIMARY_FILE, w = 200, h = 80)


# ----------------------------- 2. Paired slices -----------------------------
# Is a pooled delta broad-based, or carried by one corner of the held-out genes?

# Only the TILT of each line is informative — panel heights differ because some
# slices contain intrinsically harder genes. That belongs in the legend, not on
# the figure.
p_paired <- chunks |>
  plot_metrics_only() |>
  mutate(metric_lab = metric_factor(metric)) |>
  ggplot(aes(x = model, y = value, group = chunk)) +
  geom_line(colour = "grey60", linewidth = 0.6) +
  geom_point(aes(colour = model), size = 2.6, show.legend = FALSE) +
  scale_colour_manual(values = MODEL_COLS) +
  facet_wrap(~ metric_lab, scales = "free_y") +
  labs(
    title    = paste0("Performance across held-out slices:\n",
                        response_info()$label, " prediction"),
    subtitle = sprintf("%d family-blocked slices of the held-out set, one line each",
                       n_distinct(chunks$chunk)),
    x = NULL, y = NULL
  ) +
  theme_xgb()

save_plot(p_paired, "xgb_structure_paired_slices", w = 190, h = 110)


# ----------------------------- 3. Observed vs predicted ---------------------

# The headline metric with its 95% percentile bootstrap CI, from the same
# table as figure 1, reported as a bracketed interval, not "±": percentile
# intervals are asymmetric about the estimate. Only the headline metric is
# shown (no R²): R² and RMSE stay in the tables for anyone asking about
# calibration.
obspred_stats <- model_ci |>
  filter(metric == PRIMARY) |>
  mutate(label = sprintf("%s = %.3f\n95%% CI %.3f\u2013%.3f",
                         sub("^Spearman ", "", PRIMARY_LAB),
                         value, ci_low, ci_high))

lims <- range(c(preds$observed, preds$predicted))

# The stats block stays: it is data, not commentary. Kept compact — the symbols
# are defined in the legend rather than spelled out in the panel.
# Prediction on x, observation on y (Pineiro et al. 2008): observed is the
# response the model is judged against. Points above y = x are under-predicted.
p_obspred <- preds |>
  ggplot(aes(predicted, observed)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = "dashed") +
  geom_point(aes(colour = model), alpha = 0.25, size = 0.7, show.legend = FALSE) +
  geom_text(data = obspred_stats, inherit.aes = FALSE,
            aes(x = lims[1], y = lims[2], label = label),
            hjust = 0, vjust = 1, size = 2.9, lineheight = 1.15,
            colour = "grey15") +
  scale_colour_manual(values = MODEL_COLS) +
  coord_equal(xlim = lims, ylim = lims) +
  facet_wrap(~ model) +
  labs(title = paste("Observed vs predicted", response_info()$label),
       subtitle = sprintf("%s held-out genes",
                          format(N_TEST, big.mark = ",")),
       x = sprintf("Predicted (%s)", response_info()$axis),
       y = sprintf("Observed (%s)", response_info()$axis)) +
  theme_xgb()

save_plot(p_obspred, "xgb_structure_observed_vs_predicted", w = 190, h = 115)


# ----------------------------- 4. Gain importance ---------------------------
# Exploratory context only, drawn for the Structure model. The gain values are
# computed upstream from the fitted models; this only draws them.

# Correlated predictors share and redistribute gain, so this is not an effect
# estimate and does not rank independent contributions — a caveat for the
# legend, not the panel. The block legend stays: which bars are structure is
# the whole point of the figure.
p_imp <- imp |>
  filter(model == STRMOD) |>
  slice_max(Gain, n = 25) |>
  mutate(block = factor(block, levels = c("baseline", "structure"),
                        labels = c("Baseline", "Structure"))) |>
  ggplot(aes(Gain, fct_reorder(Feature, Gain), fill = block)) +
  geom_col() +
  scale_fill_manual(values = setNames(c("grey65", COL_STRUCTURE),
                                      c("Baseline", "Structure"))) +
  scale_y_discrete(labels = function(x) format_col_name(x)) +
  labs(title = paste0("Gain importance for ", response_info()$label,
                  ",\nStructure model (top 25)"),
       subtitle = "Exploratory: gain is shared among correlated predictors",
       x = "Gain", y = NULL, fill = NULL) +
  theme_xgb() +
  theme(legend.position = "top", panel.grid.major.y = element_blank())

save_plot(p_imp, "xgb_structure_gain_importance", w = 190, h = 160)


# ----------------------------- 5. Structure redundancy ----------------------
# The companion to figure 1, and the reason it is a figure rather than a
# buried CSV: the structure block is not length- and GC-neutral, so a positive
# delta has two readings and this is what tells them apart. Each point is one
# structure column; the x-axis is the share of its variance a linear model on
# the whole baseline block already reproduces.

if (nrow(redun) > 0) {

  # The 0.6 reference line is gone. It was a reading aid I chose, it has no
  # statistical standing, and a dashed line invites being read as a threshold
  # or a test. Replaced by each family's MEDIAN R² as a crossbar — the same
  # at-a-glance ordering, but a property of the data rather than of an
  # arbitrary cutoff. Colour now encodes the family, not which side of a line
  # a point fell on.
  redun_fam <- redun |>
    group_by(family) |>
    summarise(median_r2 = median(r2_from_baseline), .groups = "drop")

  p_redun <- redun |>
    left_join(redun_fam, by = "family") |>
    mutate(family_lab = fct_reorder(format_group_name(family, "group"),
                                    median_r2)) |>
    ggplot(aes(r2_from_baseline, family_lab)) +
    geom_crossbar(data = ~ distinct(.x, family_lab, median_r2),
                  aes(x = median_r2, xmin = median_r2, xmax = median_r2),
                  width = 0.55, linewidth = 0.5, colour = "grey35",
                  middle.linewidth = 0.5) +
    geom_point(alpha = 0.75, size = 2.4, colour = COL_STRUCTURE,
               position = position_jitter(height = 0.10, width = 0, seed = 42)) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    labs(
      title    = "Structure features explained by the baseline",
      subtitle = sprintf("One point per structure column (n = %d); bar marks the family median",
                         nrow(redun)),
      x = "R² from the baseline block", y = NULL
    ) +
    theme_xgb() +
    theme(panel.grid.major.y = element_blank())

  save_plot(p_redun, "xgb_structure_redundancy", w = 190, h = 115)
} else {
  message("  skipping the redundancy figure — the regression was not run")
}


# ----------------------------- 6. Repeated nested CV (Gini targets) ---------
# The CV counterparts of figures 1-3, drawn only for a run that did the
# supplementary repeated nested CV (section 13f of the comparison script).
# Every eligible gene is scored out-of-fold once per repeat, so these cover
# all of them rather than the small holdout test set. Intervals are each
# model's mean over the outer folds with a Nadeau-Bengio corrected 95% CI,
# computed upstream into xgb_structure_cv_model_ci.csv.

cv_ci_path <- file.path(TABLE_DIR, "xgb_structure_cv_model_ci.csv")
if (!is.null(manifest$cv) && file.exists(cv_ci_path)) {

  cv_ci    <- read_csv(cv_ci_path, show_col_types = FALSE) |>
    mutate(model = as_model(model))
  cv_folds <- read_csv(need(file.path(TABLE_DIR, "xgb_structure_cv_fold_metrics.csv")),
                       show_col_types = FALSE) |>
    mutate(model = as_model(model), fold_id = paste(repeat_id, fold))
  cv_preds <- read_csv(need(file.path(TABLE_DIR, "xgb_structure_cv_predictions.csv")),
                       show_col_types = FALSE) |> mutate(model = as_model(model))

  N_CV_GENES <- n_distinct(cv_preds$gene_id)
  CV_DESIGN  <- sprintf("%s genes, %d folds x %d repeats",
                        format(N_CV_GENES, big.mark = ","),
                        manifest$cv$v, manifest$cv$repeats)

  # 6a. Headline metric: fold values faint behind, mean and corrected CI on top.
  p_cv_headline <- cv_ci |>
    filter(metric == PRIMARY) |>
    ggplot(aes(x = value, y = fct_rev(model), colour = model)) +
    geom_point(data = cv_folds, aes(x = .data[[PRIMARY]]), colour = "grey70",
               size = 1.4, alpha = 0.7,
               position = position_jitter(height = 0.08, width = 0, seed = 42)) +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y",
                  width = 0.15, linewidth = 0.8) +
    geom_point(size = 4) +
    scale_colour_manual(values = MODEL_COLS, guide = "none") +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    labs(
      title    = paste0("Cross-validated performance:\n", PRIMARY_LAB, " for ",
                        response_info()$label, " prediction"),
      subtitle = sprintf("%s; grey points are single folds, 95%% CI Nadeau-Bengio corrected",
                         CV_DESIGN),
      x = PRIMARY_LAB, y = NULL
    ) +
    theme_xgb() +
    theme(panel.grid.major.y = element_blank())

  save_plot(p_cv_headline, sub("^xgb_structure_", "xgb_structure_cv_", PRIMARY_FILE),
            w = 200, h = 80)

  # 6b. Paired folds: one line per outer fold, as figure 2 is per test slice.
  p_cv_paired <- cv_folds |>
    pivot_longer(any_of(PLOT_METRICS), names_to = "metric") |>
    mutate(metric_lab = metric_factor(metric)) |>
    ggplot(aes(x = model, y = value, group = fold_id)) +
    geom_line(colour = "grey60", linewidth = 0.4, alpha = 0.8) +
    geom_point(aes(colour = model), size = 1.8, show.legend = FALSE) +
    scale_colour_manual(values = MODEL_COLS) +
    facet_wrap(~ metric_lab, scales = "free_y") +
    labs(
      title    = paste0("Performance across cross-validation folds:\n",
                        response_info()$label, " prediction"),
      subtitle = sprintf("%s, one line per outer fold", CV_DESIGN),
      x = NULL, y = NULL
    ) +
    theme_xgb()

  save_plot(p_cv_paired, "xgb_structure_cv_paired_folds", w = 190, h = 110)

  # 6c. Observed vs predicted: every out-of-fold prediction from every repeat,
  # so each gene appears once per repeat (same observed value, slightly
  # different predictions). Same axes and conventions as figure 3.
  cv_stats <- cv_ci |>
    filter(metric == PRIMARY) |>
    mutate(label = sprintf("%s = %.3f\n95%% CI %.3f\u2013%.3f",
                           sub("^Spearman ", "", PRIMARY_LAB),
                           value, ci_low, ci_high))
  cv_lims <- range(c(cv_preds$observed, cv_preds$predicted))

  p_cv_obspred <- cv_preds |>
    ggplot(aes(predicted, observed)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey50", linetype = "dashed") +
    geom_point(aes(colour = model), alpha = 0.08, size = 0.6, show.legend = FALSE) +
    geom_text(data = cv_stats, inherit.aes = FALSE,
              aes(x = cv_lims[1], y = cv_lims[2], label = label),
              hjust = 0, vjust = 1, size = 2.9, lineheight = 1.15,
              colour = "grey15") +
    scale_colour_manual(values = MODEL_COLS) +
    coord_equal(xlim = cv_lims, ylim = cv_lims) +
    facet_wrap(~ model) +
    labs(title = paste0("Observed vs predicted ", response_info()$label,
                        ":\ncross-validation"),
         subtitle = sprintf("%s, out-of-fold predictions from every repeat",
                            CV_DESIGN),
         x = sprintf("Predicted (%s)", response_info()$axis),
         y = sprintf("Observed (%s)", response_info()$axis)) +
    theme_xgb()

  save_plot(p_cv_obspred, "xgb_structure_cv_observed_vs_predicted", w = 190, h = 115)
} else if (!is.null(manifest$cv)) {
  message("  skipping the CV figures — no xgb_structure_cv_model_ci.csv; ",
          "rescore with XGB_NO_TUNE=1 Rscript ", MAIN)
}

message("Figures written to ", PLOT_DIR)
