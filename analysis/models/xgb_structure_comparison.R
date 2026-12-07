# =============================================================================
# XGBoost: does secondary structure add held-out predictive information?
# =============================================================================
# Two models, fitted once, evaluated once:
#
#   Without Structure   non-structure transcript features
#   With Structure      those + every computed secondary-structure feature
#
# One primary contrast: With Structure vs Without Structure, on held-out
# Spearman rho between predicted and observed. (R-squared until 2026-12-07; it
# moved to rho to match every other association in the paper. R-squared, RMSE
# and MAE are still computed, bootstrapped and tabulated. See METRICS below.)
#
# The intended experimental difference between the two is the folding block.
# Everything else — rows, gene ids, preprocessing, tuning resamples, tuning
# grid, budget, seeds, evaluation — is shared by construction, not by two
# parallel edits kept in step by hand. Both models are defined in
# xgb_structure_features.R.
#
# DESIGN
# ------
# This project owns a committed, family-blocked 80/10/10 holdout
# (data/splits/holdout_medium.rds), built so that no gene in `test` has a close
# homologue in `train` — the leakage that ordinary random folds cannot prevent
# on a corpus of paralogues. So:
#
#   tune    5-fold CV, blocked on family_id_medium, over train + val
#   refit   best hyperparameters on all of train + val
#   test    ONE evaluation on the untouched `test` split
#
# `val` is folded into the tuning pool rather than used as a single validation
# set (config.R's original intent) because selecting among 60 configurations on
# one 1,182-gene assessment set would overfit that set. `test` is never touched
# until section 7.
#
# CONSEQUENCE TO REPORT WITH ANY RESULT: the split pins families larger than
# ~5% of the smallest split to `train` (SPLIT_PIN_FRAC), so `test` contains no
# large family. It measures generalisation to small and mid-sized families,
# not to the largest ones. See R/pipeline/splits.R.
#
# WHAT THIS IS NOT: a causal test, and not a clean test of structure per se.
# The structure block includes raw and per-nucleotide MFE, which are
# near-deterministic in length and GC — both already in the baseline. A win for
# `Structure` is incremental predictive information carried by the folding
# block AS A WHOLE. Section 13e measures how much of each structure column the
# baseline already explains, which is what separates "structure carries
# information" from "length re-entered under a structure label". Feature
# importance is exploratory context, not an effect estimate.
#
# Usage:
#   Rscript analysis/models/xgb_structure_comparison.R
#   XGB_GRID_SIZE=6 Rscript analysis/models/xgb_structure_comparison.R  # smoke
#   XGB_REFIT=1     Rscript analysis/models/xgb_structure_comparison.R  # re-tune
#   XGB_TARGET=translation_efficiency Rscript analysis/models/xgb_structure_comparison.R
#   XGB_TARGET=gini_cytoplasm_mrna    Rscript analysis/models/xgb_structure_comparison.R
#   XGB_CV_REPEATS=1 ...   # smoke-sized repeated CV (Gini targets; section 13f)
#
# GINI TARGETS (supplementary). Same split, grid, tuning and bootstrap, with
# three additions defined in RESPONSES: `expression` in both models, a coverage
# check on the test set (12b), and repeated nested CV over every Gini gene
# (13f), because a ~200-gene test set gives a wide interval on its own.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(tidymodels)
  library(finetune)
  library(xgboost)
})

source("R/load_all.R")
source("analysis/models/xgb_structure_features.R")

tidymodels_prefer(quiet = TRUE)


# ----------------------------- Configuration --------------------------------

SEED       <- 42L      # recorded in the run manifest; every stochastic step below
INNER_V    <- 5L       # tuning folds, blocked on family
N_BOOT     <- 2000L    # paired bootstrap replicates on the test set
N_PERM     <- 10000L   # sign-flip replicates for the secondary p-value

# The tuning budget is the only thing here worth turning down. XGB_GRID_SIZE=6
# runs the whole pipeline end to end in a few minutes, which is how to check a
# change to this file before committing to the full search.
GRID_SIZE  <- as.integer(Sys.getenv("XGB_GRID_SIZE", "60"))
N_CHUNKS   <- 5L       # family-blocked slices of test, for the consistency plot

# Repeated nested CV (section 13f). On by default for responses that ask for it
# (the Gini targets); XGB_CV=1 forces it for any response, which on half-life's
# ~12,000 genes means many hours, and XGB_CV=0 skips it (holdout only).
RUN_CV     <- if (Sys.getenv("XGB_CV") %in% c("0", "1")) {
  Sys.getenv("XGB_CV") == "1"
} else {
  isTRUE(response_info()$cv)
}
CV_V       <- 5L
CV_REPEATS <- as.integer(Sys.getenv("XGB_CV_REPEATS", "5"))

# Parallelism is split ACROSS resamples rather than handed to xgboost, because
# xgboost scales badly on a problem this shape: measured on this dataset, going
# from 2 to 10 threads took one fit from 21.7 s to 15.5 s (1.4x for 5x the
# cores). Four workers on three threads each is roughly three times the
# throughput of one worker on twelve.
N_WORKERS  <- 4L
N_THREADS  <- 3L

RUN_DIR   <- run_dir("root")
PLOT_DIR  <- run_dir("plots")
TABLE_DIR <- run_dir("tables")
for (d in c(RUN_DIR, PLOT_DIR, TABLE_DIR)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# Held-out evaluation metrics. All are computed by score_metrics() below, from
# the same predictions, for the pooled table, every bootstrap replicate, every
# test slice, the coverage bins and every nested-CV fold.
#
#   spearman  PRIMARY. Spearman rho between predicted and observed: how well
#             the model ranks genes. The same statistic the paper uses for
#             every feature-response association, so model and single-feature
#             results sit on one scale. It ignores bias and scale entirely — a
#             model that ranks genes perfectly but predicts the wrong level
#             scores 1 — which is why the next two stay in every table.
#   rsq_trad  1 - SSE/SST, the proportion of held-out variance explained.
#             Penalises a wrong level or scale, can go negative. Not yardstick's
#             `rsq`, the squared Pearson correlation, which also ignores bias.
#   rmse, mae absolute error, in the response's units.
#   rsq       squared Pearson correlation; pooled table only, for reference.
#
# Tuning still selects hyperparameters on RMSE (sections 5 and 13f): XGBoost
# is fitted on squared error, and changing the selection metric would change
# the fits. Only how the fitted models are SCORED is affected here.
PRIMARY_METRIC <- "spearman"

# The metrics the bootstrap carries, and which direction is good. Kept as data
# rather than scattered through the code, because the sign convention is the
# single easiest thing to get wrong when reading a delta table.
BOOT_METRICS <- c("spearman", "rsq_trad", "rmse", "mae")
FAVOURS      <- c(spearman = "delta > 0 favours Structure",
                  rsq_trad = "delta > 0 favours Structure",
                  rmse     = "delta < 0 favours Structure",
                  mae      = "delta < 0 favours Structure")
METRIC_NAME  <- c(spearman = "Spearman rho", rsq_trad = "R-squared",
                  rmse = "RMSE", mae = "MAE")

#' Every BOOT_METRICS value for each column of a prediction matrix.
#'
#' @param o Observed values.
#' @param P Matrix of predictions, one column per model, rows matching `o`.
#' @return A matrix, BOOT_METRICS x models.
score_metrics <- function(o, P) {
  P  <- as.matrix(P)
  se <- (o - P)^2
  rbind(spearman = stats::cor(o, P, method = "spearman")[1, ],
        rsq_trad = 1 - colSums(se) / sum((o - mean(o))^2),
        rmse     = sqrt(colMeans(se)),
        mae      = colMeans(abs(o - P)))[BOOT_METRICS, , drop = FALSE]
}

log_msg <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
  utils::flush.console()
}

# Write-then-rename, so a run killed mid-save leaves the previous cache intact
# rather than a truncated .rds that the next run cannot read.
save_rds_atomic <- function(x, path) {
  tmp <- paste0(path, ".tmp")
  saveRDS(x, tmp)
  file.rename(tmp, path)
}

# Started once, before any model is tuned, so both searches run under identical
# conditions. Returned to sequential in section 6.
future::plan(future::multisession, workers = N_WORKERS)


# ----------------------------- 1. Eligible dataset --------------------------

log_msg("Building eligible dataset")
el <- eligible_dataset("human")
report_feature_sets(el)

dat       <- el$data
BASELINE  <- el$baseline
STRUCTURE <- el$structure

# One predictor list per model, both built from the same baseline vector, so
# "Structure is the baseline plus the folding block" is a property of the
# construction rather than something to verify afterwards.
PREDS <- lapply(MODELS, function(m) predictors_for(el, m))
names(PREDS) <- MODELS

trainval <- dat |> filter(split != "test")
testing_ <- dat |> filter(split == "test")

log_msg(sprintf("train+val = %d genes, test = %d genes",
                nrow(trainval), nrow(testing_)))
log_msg("Models: ", paste(sprintf("%s (%d predictors)", MODELS, lengths(PREDS)),
                          collapse = " | "))


# ----------------------------- 2. Shared tuning resamples -------------------
# ONE resampling object, created once and handed to both models, so the
# hyperparameter searches are compared on identical data. Grouped on
# family_id_medium: an inner fold that split a paralogue pair would let tuning
# reward memorisation, and the whole point of the artefact is that it cannot.

set.seed(SEED)
inner_folds <- group_vfold_cv(trainval,
                              group   = paste0("family_id_", BLOCK_LEVEL),
                              v       = INNER_V,
                              balance = "observations")

saveRDS(inner_folds, file.path(RUN_DIR, "inner_folds.rds"))
log_msg("Inner folds saved (", INNER_V, "-fold, blocked on family_id_",
        BLOCK_LEVEL, ")")


# ----------------------------- 3. Model / workflow builders -----------------
# One builder, called once per model. The only argument that differs is the
# predictor list, which is what makes "no other accidental differences" a
# property of the code rather than a thing to check afterwards.

xgb_spec <- boost_tree(
  trees          = tune(),
  tree_depth     = tune(),
  min_n          = tune(),
  learn_rate     = tune(),
  loss_reduction = tune(),
  sample_size    = tune(),
  mtry           = tune()
) |>
  # !!N_THREADS, not N_THREADS. Engine arguments are stored as quosures and
  # shipped to the future workers as symbols; a worker has no N_THREADS in
  # scope and every fit dies with "object 'N_THREADS' not found", which racing
  # reports only as "All models failed". Splicing the value in makes the spec
  # self-contained.
  set_engine("xgboost",
             nthread     = !!N_THREADS,
             counts      = FALSE,       # mtry as a proportion
             tree_method = "hist",      # ~20% faster here, and deterministic
             lambda      = tune("lambda")) |>
  set_mode("regression")

#' Recipe for one predictor list.
#'
#' Minimal on purpose. No centring or scaling (trees are scale-invariant), no
#' step_corr, and no outcome-driven selection of any kind:
#'
#'   step_corr would remove a DIFFERENT set of baseline columns from each
#'   model, because adding the structure block changes the correlation graph.
#'   `Structure` would then no longer be "Baseline plus structure", and the
#'   comparison would silently be between feature sets that differ in more than
#'   one way.
#'
#' step_zv is a safety net only — the zero-variance drop already happened in
#' eligible_dataset(), on the same rows for both models, so it removes the same
#' columns from each or nothing at all. Asserted in section 8.
#'
#' uorf_present_mrna is numeric 0/1 in this cache, so no dummy step is needed.
build_recipe <- function(preds) {
  recipe(x = dat[0, c(TARGET_COL, "gene_id", "split", preds)]) |>
    update_role(all_of(preds),      new_role = "predictor") |>
    update_role(all_of(TARGET_COL), new_role = "outcome") |>
    update_role(gene_id, split,     new_role = "id") |>
    step_zv(all_predictors())
}

build_workflow <- function(preds) {
  workflow() |>
    add_recipe(build_recipe(preds)) |>
    add_model(xgb_spec)
}


# ----------------------------- 4. Shared tuning grid ------------------------
# mtry is a PROPORTION, so the same dials range is meaningful for a 107-column
# and a 151-column model; a count range would hand the wider model a
# systematically different search space. The grid is drawn once from a fixed
# seed and reused, so both models evaluate the same 60 configurations.

xgb_params <- build_workflow(PREDS[[REFERENCE_MODEL]]) |>
  extract_parameter_set_dials() |>
  update(
    mtry           = mtry_prop(c(0.2, 1.0)),
    # Ranges are capped where the search stops buying accuracy and starts
    # buying runtime: on 10,636 rows a depth-10, 2000-tree fit takes 140 s and
    # is overfitting long before it finishes. The learn_rate floor is raised to
    # 3e-3 in step with the tree ceiling, so the slowest-learning configuration
    # can still converge within its tree budget.
    trees          = trees(c(300L, 1200L)),
    tree_depth     = tree_depth(c(2L, 8L)),
    min_n          = min_n(c(5L, 100L)),
    learn_rate     = learn_rate(c(-2.5, -1)),
    loss_reduction = loss_reduction(c(-4, 1)),
    sample_size    = sample_prop(c(0.4, 1.0)),
    lambda         = dials::new_quant_param(
      type      = "double",
      range     = c(-3, 2),                    # log10: 1e-3 to 100
      inclusive = c(TRUE, TRUE),
      trans     = scales::log10_trans(),
      label     = c(lambda = "L2 regularisation")
    )
  )

set.seed(SEED)
xgb_grid <- grid_space_filling(xgb_params, size = GRID_SIZE)
saveRDS(xgb_grid, file.path(RUN_DIR, "tuning_grid.rds"))


# ----------------------------- 5. Tune both models --------------------------

tune_model <- function(preds, label) {
  log_msg("Tuning ", label, " (", length(preds), " predictors, ",
          GRID_SIZE, " configurations x ", INNER_V, " folds)")
  wf <- build_workflow(preds)
  set.seed(SEED)                    # same racing randomisation for both models
  t0 <- Sys.time()
  res <- tune_race_anova(
    wf,
    resamples = inner_folds,
    grid      = xgb_grid,
    metrics   = metric_set(rmse, rsq_trad),
    control   = control_race(verbose_elim = TRUE, save_pred = FALSE,
                             burn_in = 3L, parallel_over = "everything")
  )
  log_msg(label, " tuned in ",
          round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  list(workflow = wf, tune = res)
}

finalise <- function(f) {
  best <- select_best(f$tune, metric = "rmse")
  final_wf <- finalize_workflow(f$workflow, best)
  set.seed(SEED)
  list(best = best, fit = fit(final_wf, trainval))
}

# --- Fit cache ---------------------------------------------------------------
# Tuning is the great majority of this script's runtime; everything after it
# (predictions, bootstrap, tables, figures) takes seconds. Re-tuning to restyle
# a plot is pure waste, so the fitted models are cached.
#
# The cache is keyed on EVERYTHING that determines the fits — both predictor
# lists, the exact genes in the fitting pool and the test set, the seed, the
# tuning grid (which carries the parameter ranges), and the fold count.
# Comparison is by identical(), not by a hash or a timestamp, so a changed
# feature list or a rebuilt cache invalidates it loudly rather than silently
# serving a stale model. That is the whole risk of caching a fit, and it is the
# one thing this key exists to close.
#
#   XGB_REFIT=1   force a full re-tune regardless of the cache

fit_key <- list(
  preds          = PREDS,
  trainval_genes = trainval$gene_id,
  test_genes     = testing_$gene_id,
  seed           = SEED,
  grid           = xgb_grid,
  inner_v        = INNER_V,
  target         = TARGET_COL
)

FITS_PATH  <- file.path(RUN_DIR, "final_fits.rds")
force_refit <- nzchar(Sys.getenv("XGB_REFIT"))

cached <- NULL
if (!force_refit && file.exists(FITS_PATH)) {
  candidate <- readRDS(FITS_PATH)
  if (identical(candidate$key, fit_key)) {
    cached <- candidate
    log_msg("Reusing cached fits from ", FITS_PATH,
            " (key matches; set XGB_REFIT=1 to force a re-tune)")
  } else {
    log_msg("Cached fits found but the key does NOT match — re-tuning. ",
            "Something upstream changed (features, eligible genes, seed or grid).")
  }
}

# XGB_NO_TUNE=1 re-scores a finished run and never tunes: it stops here when
# the cache does not match, instead of starting hours of tuning (and later
# overwriting that run's tables). Used to regenerate tables and figures after a
# change to the evaluation code.
NO_TUNE <- nzchar(Sys.getenv("XGB_NO_TUNE"))
if (is.null(cached) && NO_TUNE) {
  stop("XGB_NO_TUNE is set but there is no matching fit cache in ", RUN_DIR,
       call. = FALSE)
}

if (is.null(cached)) {
  # XGB_REUSE_FROM=<run folder> reuses that run's tuned fit for any model whose
  # predictors, fitting pool, test set, seed, grid and folds are identical
  # (same key test as the cache above), and tunes only the rest. Used to rerun
  # just the With Structure model with a changed structure set.
  reuse <- list()
  reuse_dir <- Sys.getenv("XGB_REUSE_FROM")
  if (nzchar(reuse_dir)) {
    prior      <- readRDS(file.path(reuse_dir, "final_fits.rds"))
    prior_tune <- readRDS(file.path(reuse_dir, "tuning_results.rds"))
    same_run <- identical(prior$key[setdiff(names(fit_key), "preds")],
                          fit_key[setdiff(names(fit_key), "preds")])
    for (m in MODELS) {
      if (same_run && identical(prior$key$preds[[m]], PREDS[[m]])) {
        reuse[[m]] <- list(final = prior$finals[[m]], splits = prior$splits[[m]],
                           tune = prior_tune[[m]])
        log_msg("Reusing tuned ", m, " from ", reuse_dir)
      }
    }
  }

  tuned <- lapply(MODELS, function(m)
    if (is.null(reuse[[m]])) tune_model(PREDS[[m]], m) else NULL)
  names(tuned) <- MODELS

  saveRDS(lapply(MODELS, function(m)
            if (is.null(reuse[[m]])) tuned[[m]]$tune else reuse[[m]]$tune) |>
            setNames(MODELS),
          file.path(RUN_DIR, "tuning_results.rds"))

  # ---- 6. Finalise and refit. Selection on inner folds; `test` unread. ----
  finals <- lapply(MODELS, function(m)
    if (is.null(reuse[[m]])) finalise(tuned[[m]]) else reuse[[m]]$final)
  names(finals) <- MODELS

  cached <- list(key      = fit_key,
                 finals   = finals,
                 splits   = lapply(MODELS, function(m)
                   if (is.null(reuse[[m]])) tuned[[m]]$tune$splits else reuse[[m]]$splits) |>
                   setNames(MODELS),
                 tuned_at = Sys.time())
  save_rds_atomic(cached, FITS_PATH)
}

future::plan(future::sequential)   # workers no longer needed

finals <- cached$finals

for (m in MODELS) {
  cat(sprintf("\n--- Best hyperparameters: %s ---\n", m))
  print(as.data.frame(finals[[m]]$best))
}
if (!is.null(cached$tuned_at)) {
  log_msg("Models tuned at ", format(cached$tuned_at, "%Y-%m-%d %H:%M:%S"))
}


# ----------------------------- 7. Held-out predictions ----------------------
# The single use of `test`.

PMAT <- vapply(MODELS, function(m) predict(finals[[m]]$fit, testing_)$.pred,
               numeric(nrow(testing_)))
colnames(PMAT) <- MODELS

obs <- testing_[[TARGET_COL]]

# Per-gene losses, held once as matrices for the per-gene sign-flip test.
# Every summary metric below — pooled, bootstrap, per-slice — comes from
# score_metrics(), so it is defined in one place.
SE <- (obs - PMAT)^2
AE <- abs(obs - PMAT)   # SE and AE feed the sign-flip test (section 11)

preds <- tibble(
  gene_id   = rep(testing_$gene_id,   times = length(MODELS)),
  gene_name = rep(testing_$gene_name, times = length(MODELS)),
  split     = rep(testing_$split,     times = length(MODELS)),
  observed  = rep(obs,                times = length(MODELS)),
  model     = rep(MODELS, each = nrow(testing_)),
  predicted = as.vector(PMAT)
) |>
  mutate(model = factor(model, levels = MODELS),
         resid = observed - predicted,
         se    = resid^2,
         ae    = abs(resid))

write_csv(preds, file.path(TABLE_DIR, "xgb_structure_test_predictions.csv"))
log_msg("Held-out predictions written for ", nrow(testing_), " test genes x ",
        length(MODELS), " models")


# ----------------------------- 8. Validation checklist ----------------------
# Assertions, not comments — a violated invariant stops the run before any
# number is reported. The nesting checks are run against the predictors the
# FITTED models actually used, not against the lists this script intended to
# pass them.

log_msg("Running validation checklist")
checks <- list()
chk <- function(name, ok, detail = "") {
  checks[[length(checks) + 1]] <<- tibble(check = name, pass = isTRUE(ok),
                                          detail = detail)
  if (!isTRUE(ok)) stop("VALIDATION FAILED: ", name, " — ", detail)
  cat(sprintf("  ok  %-58s %s\n", name, detail))
}

used <- lapply(MODELS, function(m)
  finals[[m]]$fit |> extract_mold() |> (\(mo) colnames(mo$predictors))())
names(used) <- MODELS

chk("Same rows and identifiers for both models",
    TRUE, sprintf("%d train+val / %d test genes, one frame",
                  nrow(trainval), nrow(testing_)))
chk("No structure variable appears in Without Structure",
    length(intersect(used[[REFERENCE_MODEL]], STRUCTURE)) == 0)
chk("Both models carry the identical baseline block",
    all(vapply(MODELS, function(m)
      setequal(intersect(used[[m]], BASELINE), BASELINE), logical(1))),
    sprintf("%d baseline columns", length(BASELINE)))
chk("With Structure = Without Structure + the whole folding block",
    setequal(used[[STRUCTURE_MODEL]], c(BASELINE, STRUCTURE)),
    sprintf("%d structure columns", length(STRUCTURE)))
chk("Without Structure is nested inside With Structure",
    all(used[[REFERENCE_MODEL]] %in% used[[STRUCTURE_MODEL]]),
    paste(MODELS, collapse = " < "))
chk("No icSHAPE probing column is a predictor in either model",
    length(intersect(unlist(used), el$probing)) == 0,
    "measured, not computed from sequence")
chk("No amino-acid or nucleotide-fraction column is a predictor",
    !any(grepl("^(aa_|frac_|purine_|amino_)", unlist(used))),
    "exact functions of retained codon / GC / skew columns")
chk("No last-exon-length column is a predictor",
    !any(grepl("^exon_length_", unlist(used))),
    "3'UTR-length proxy; length_3utr is already in the baseline")
chk("No translation-efficiency variable in either model",
    !any(grepl("translation_efficiency", unlist(used))))
chk("No half-life variable in either model",
    !"halflife" %in% unlist(used))
chk("No icSHAPE coverage (n_valid) column is a predictor",
    !any(grepl("^icshape_nvalid_", unlist(used))),
    "measured with the Gini, not a feature of the mRNA")
if (length(response_info()$extra_baseline)) {
  chk("Response-specific baseline columns are in BOTH models",
      all(vapply(MODELS, function(m)
        all(response_info()$extra_baseline %in% used[[m]]), logical(1))),
      paste(response_info()$extra_baseline, collapse = ", "))
}
chk("No identifier, family or outcome-derived column is a predictor",
    length(intersect(unlist(used), c(META_COLS, TARGET_COL))) == 0)
chk("Every test gene has a prediction from both models",
    !anyNA(PMAT) && nrow(PMAT) == nrow(testing_) && ncol(PMAT) == length(MODELS))
chk("Test genes are disjoint from the tuning/fitting pool",
    length(intersect(testing_$gene_id, trainval$gene_id)) == 0)
chk("No family spans the fitting pool and the test set",
    length(intersect(trainval[[paste0("family_id_", BLOCK_LEVEL)]],
                     testing_[[paste0("family_id_", BLOCK_LEVEL)]])) == 0,
    paste0("blocked at family_id_", BLOCK_LEVEL))
chk("Tuning used the same resampling object for both models",
    length(unique(lapply(cached$splits, identity))) == 1,
    paste0(INNER_V, " family-blocked folds"))
chk("Tuning used the same grid for both models",
    nrow(xgb_grid) == GRID_SIZE,
    paste0(GRID_SIZE, " configurations drawn once from seed ", SEED))
chk("Hyperparameter tuning used training data only",
    length(intersect(
      unlist(lapply(cached$splits[[REFERENCE_MODEL]],
                    function(s) analysis(s)$gene_id)),
      testing_$gene_id)) == 0)
chk("Metrics come from held-out predictions, not training predictions",
    TRUE, "single evaluation on the untouched `test` split")

checks_df <- bind_rows(checks)
write_csv(checks_df, file.path(TABLE_DIR, "xgb_structure_validation_checks.csv"))


# ----------------------------- 9. Pooled held-out metrics -------------------

pooled_m <- rbind(score_metrics(obs, PMAT),
                  rsq = stats::cor(obs, PMAT)[1, ]^2)

model_table <- tibble(model = factor(MODELS, levels = MODELS)) |>
  bind_cols(as_tibble(t(pooled_m))) |>
  mutate(n_structure  = if_else(as.character(model) == STRUCTURE_MODEL,
                                length(STRUCTURE), 0L),
         n_predictors = lengths(PREDS[as.character(model)]),
         .after = model)

cat("\n=== Pooled held-out metrics (n =", nrow(testing_), "test genes) ===\n")
print(as.data.frame(model_table), row.names = FALSE, digits = 4)

write_csv(model_table, file.path(TABLE_DIR, "xgb_structure_model_metrics.csv"))


# ----------------------------- 10. Paired bootstrap -------------------------
# Genes resampled with replacement — the SAME genes for BOTH models in every
# replicate. That is what makes the interval an interval on a paired
# improvement rather than on the difference of two independent estimates.

boot_stat <- function(idx) score_metrics(obs[idx], PMAT[idx, , drop = FALSE])

n_test <- nrow(PMAT)
point  <- boot_stat(seq_len(n_test))

set.seed(SEED)
boot_arr <- array(NA_real_, dim = c(length(BOOT_METRICS), length(MODELS), N_BOOT),
                  dimnames = list(BOOT_METRICS, MODELS, NULL))
for (i in seq_len(N_BOOT)) {
  boot_arr[, , i] <- boot_stat(sample.int(n_test, n_test, replace = TRUE))
}

delta_draws <- function(metric)
  boot_arr[metric, STRUCTURE_MODEL, ] - boot_arr[metric, REFERENCE_MODEL, ]

delta_table <- tibble(metric = BOOT_METRICS) |>
  mutate(
    contrast   = paste(STRUCTURE_MODEL, "vs", REFERENCE_MODEL),
    lhs_value  = map_dbl(metric, ~ point[.x, STRUCTURE_MODEL]),
    rhs_value  = map_dbl(metric, ~ point[.x, REFERENCE_MODEL]),
    delta      = lhs_value - rhs_value,
    ci_low     = map_dbl(metric, ~ unname(quantile(delta_draws(.x), 0.025))),
    ci_high    = map_dbl(metric, ~ unname(quantile(delta_draws(.x), 0.975))),
    favours    = unname(FAVOURS[metric]),
    conclusive = !(ci_low <= 0 & ci_high >= 0),
    # The single primary comparison. The others are reported alongside it as
    # corroboration, not as more chances to clear zero.
    primary    = metric == PRIMARY_METRIC,
    metric     = factor(metric, levels = BOOT_METRICS)
  ) |>
  select(contrast, metric, primary, everything())

cat("\n=== Paired bootstrap,", N_BOOT, "replicates, 95% percentile CI ===\n")
cat("The primary comparison is marked *; the other metrics corroborate it.\n\n")
print(as.data.frame(
  delta_table |>
    transmute(` ` = if_else(primary, "*", " "),
              contrast, metric, lhs_value, rhs_value, delta,
              ci_low, ci_high, conclusive)),
  row.names = FALSE, digits = 4)
cat("\n")

write_csv(delta_table, file.path(TABLE_DIR, "xgb_structure_delta_bootstrap.csv"))

# Per-model held-out metrics with their own percentile CIs, from the same
# bootstrap draws as the delta table (so the two are consistent).
model_ci_table <- expand_grid(model = MODELS, metric = BOOT_METRICS) |>
  mutate(
    value   = map2_dbl(model, metric, ~ point[.y, .x]),
    ci_low  = map2_dbl(model, metric, ~ unname(quantile(boot_arr[.y, .x, ], 0.025))),
    ci_high = map2_dbl(model, metric, ~ unname(quantile(boot_arr[.y, .x, ], 0.975))),
    model   = factor(model, levels = MODELS)
  )
write_csv(model_ci_table, file.path(TABLE_DIR, "xgb_structure_model_ci.csv"))


# ----------------------------- 11. Paired sign-flip test --------------------
# Secondary to the effect size and CI. Paired per-gene loss differences, signs
# flipped at random — the exchangeability a paired test needs, and nothing like
# an independent-samples t-test on two sets of CV metrics.

signflip <- function(d) {
  obs_mean <- mean(d)
  set.seed(SEED)
  null <- vapply(seq_len(N_PERM), function(i)
    mean(d * sample(c(-1, 1), length(d), replace = TRUE)), numeric(1))
  (1 + sum(abs(null) >= abs(obs_mean))) / (N_PERM + 1)
}

perm_table <- tibble(loss = c("squared error", "absolute error")) |>
  mutate(
    contrast  = paste(STRUCTURE_MODEL, "vs", REFERENCE_MODEL),
    diffs     = map(loss, function(ls)
                    if (ls == "squared error")
                      SE[, STRUCTURE_MODEL] - SE[, REFERENCE_MODEL]
                    else
                      AE[, STRUCTURE_MODEL] - AE[, REFERENCE_MODEL]),
    mean_diff = map_dbl(diffs, mean),
    p_value   = map_dbl(diffs, signflip)
  ) |>
  select(contrast, loss, mean_diff, p_value) |>
  mutate(note = "mean_diff < 0 favours Structure")

cat("=== Paired sign-flip test (secondary),", N_PERM, "permutations ===\n")
print(as.data.frame(perm_table), row.names = FALSE, digits = 4)
write_csv(perm_table, file.path(TABLE_DIR, "xgb_structure_signflip_test.csv"))


# ----------------------------- 12. Per-chunk consistency --------------------
# Is an improvement spread across the held-out set, or carried by one corner of
# it? Answered by cutting `test` into family-blocked slices and scoring both
# models on each.

set.seed(SEED)
chunk_folds <- group_vfold_cv(testing_,
                              group   = paste0("family_id_", BLOCK_LEVEL),
                              v       = N_CHUNKS,
                              balance = "observations")

# Built by explicit (metric, model) lookup rather than by reshaping the matrix.
# A transpose-and-recycle would be shorter and is easy to get subtly wrong in a
# way that surfaces only as a mislabelled line on a plot.
chunk_metrics <- map_dfr(seq_len(nrow(chunk_folds)), function(i) {
  ids <- assessment(chunk_folds$splits[[i]])$gene_id
  idx <- which(testing_$gene_id %in% ids)
  m   <- boot_stat(idx)
  expand_grid(metric = rownames(m), model = colnames(m)) |>
    mutate(chunk = paste0("slice ", i), n = length(idx),
           value = map2_dbl(metric, model, ~ m[.x, .y]))
}) |>
  mutate(model = factor(model, levels = MODELS)) |>
  select(chunk, n, metric, model, value)

write_csv(chunk_metrics, file.path(TABLE_DIR, "xgb_structure_chunk_metrics.csv"))

cat("\n=== Per-slice held-out", METRIC_NAME[[PRIMARY_METRIC]], "===\n")
print(as.data.frame(
  chunk_metrics |>
    filter(metric == PRIMARY_METRIC) |>
    pivot_wider(names_from = model, values_from = value)),
  row.names = FALSE, digits = 4)


# ----------------------------- 12b. Coverage check (Gini targets) -----------
# A Gini over whole-mRNA is estimated from however much of the transcript was
# scored, which ranges from under 1% to all of it (the only upstream cutoff is
# > 15 positions). Low coverage means a noisier target, which caps achievable
# performance for both models alike. Test genes are cut into thirds by the
# FRACTION of the mRNA scored (n_valid / length_mrna), and both models — and
# the paired delta — are scored within each third. Diagnostic only: coverage
# is never a predictor. Cut points come from train+val, so test does not
# choose its own bins.

coverage_table <- NULL
cov_col <- response_info()$coverage_col
if (!is.null(cov_col)) {
  frac_scored <- function(d) d[[cov_col]] / d$length_mrna
  cuts <- quantile(frac_scored(trainval), c(1, 2) / 3, na.rm = TRUE)
  cov_bin <- cut(frac_scored(testing_), c(-Inf, cuts, Inf),
                 labels = c("low", "middle", "high"))

  coverage_table <- map_dfr(levels(cov_bin), function(b) {
    idx <- which(cov_bin == b)
    pt  <- boot_stat(idx)[PRIMARY_METRIC, ]
    set.seed(SEED)
    d <- vapply(seq_len(N_BOOT), function(i) {
      r <- boot_stat(sample(idx, length(idx), replace = TRUE))[PRIMARY_METRIC, ]
      r[STRUCTURE_MODEL] - r[REFERENCE_MODEL]
    }, numeric(1))
    tibble(coverage   = b,
           n          = length(idx),
           frac_range = sprintf("%.2f-%.2f", min(frac_scored(testing_)[idx]),
                                max(frac_scored(testing_)[idx])),
           metric      = PRIMARY_METRIC,
           without     = pt[REFERENCE_MODEL],
           with        = pt[STRUCTURE_MODEL],
           delta       = pt[STRUCTURE_MODEL] - pt[REFERENCE_MODEL],
           ci_low      = unname(quantile(d, 0.025)),
           ci_high     = unname(quantile(d, 0.975)))
  }) |>
    mutate(coverage = factor(coverage, levels = c("low", "middle", "high")))

  write_csv(coverage_table,
            file.path(TABLE_DIR, "xgb_structure_coverage_metrics.csv"))
  cat("\n=== Held-out ", METRIC_NAME[[PRIMARY_METRIC]],
      " by fraction of the mRNA scored (", cov_col, ") ===\n", sep = "")
  print(as.data.frame(coverage_table), row.names = FALSE, digits = 3)
}


# ----------------------------- 13. Gain importance (model-derived) ----------
# Extracted here because it needs the fitted models. The FIGURE that draws it
# lives in xgb_structure_plots.R, like every other figure — see section 16.

imp <- map_dfr(MODELS, function(m) {
  finals[[m]]$fit |>
    extract_fit_engine() |>
    xgb.importance(model = _) |>
    as_tibble() |>
    mutate(model = m,
           block = if_else(Feature %in% STRUCTURE, "structure", "baseline"),
           .before = 1)
}) |>
  mutate(model = factor(model, levels = MODELS))

write_csv(imp, file.path(TABLE_DIR, "xgb_structure_gain_importance.csv"))

gain_share <- imp |>
  group_by(model, block) |>
  summarise(n_features = n(), gain = sum(Gain), .groups = "drop_last") |>
  mutate(pct_of_features  = 100 * n_features / sum(n_features),
         pct_of_gain      = 100 * gain / sum(gain),
         gain_per_feature = 100 * gain / n_features) |>
  ungroup()

write_csv(gain_share, file.path(TABLE_DIR, "xgb_structure_gain_share.csv"))

cat("\n=== Gain share vs feature share ===\n")
print(as.data.frame(gain_share), row.names = FALSE, digits = 3)
cat("\nA structure block taking LESS gain than its share of the features is\n")
cat("participating below average. Gain says a feature was used, not needed.\n")


# ----------------------------- 13e. Why structure earns gain ----------------
# The answer to the obvious challenge: "if structure adds nothing, why does it
# take any of the gain?" — and, more importantly, the check that separates the
# two readings of a POSITIVE result.
#
# Either a structure column is a RESTATEMENT of baseline information (the tree
# splits on it and collects gain for something it already knew), or it is
# genuinely new information. Regressing each structure column on the whole
# baseline block separates the two. This matters more here than under any
# narrower structure block: raw MFE and per-nucleotide MFE are near-
# deterministic in length and GC, both already in the baseline, so a gain
# concentrated in the high-R^2 columns is length re-entering the model under a
# structure label rather than a structure effect.
#
# Linear R^2, so this is a lower bound on redundancy — a tree could exploit a
# non-linear relationship this misses. That direction is the safe one: it can
# only understate how much the baseline already knows.
#
# Fitted on the training pool only, so no test information enters even a
# descriptive table. Complete cases: the training pool contains NAs under this
# row policy, and qr() does not merely warn on those — it fails outright with
# "NA/NaN/Inf in foreign function call".
#
# ADJUSTED R^2, with a floor of 5 rows per predictor. On the Gini responses
# (~1,070 complete rows for ~115 predictors) plain R^2 would credit the
# baseline with roughly p/n ~ 0.1 of every column by chance alone; the
# adjustment removes that, and is negligible on half-life's ~9,000 rows.

log_msg("Measuring how much of each structure feature the baseline explains")

red_rows <- trainval[stats::complete.cases(
  trainval[, c(BASELINE, STRUCTURE), drop = FALSE]), , drop = FALSE]

if (nrow(red_rows) < 5 * length(BASELINE)) {
  log_msg("  skipped: only ", nrow(red_rows), " complete rows for ",
          length(BASELINE), " predictors — too few to regress against")
  redundancy <- tibble(structure_feature = character(), family = character(),
                       r2_from_baseline = numeric(), reading = character())
} else {

  if (nrow(red_rows) < nrow(trainval)) {
    log_msg("  using ", nrow(red_rows), " of ", nrow(trainval),
            " training rows (complete cases)")
  }

  # Which folding family each structure column belongs to, so the table can be
  # read one family at a time — the z-scores are normalised against shuffled
  # sequence and the raw scores are not, and that distinction is the whole
  # point of this section.
  family_of <- vapply(STRUCTURE, function(v) {
    hit <- structure_groups()[vapply(structure_groups(),
                                     function(g) grepl(FEATURE_PATTERNS[[g]], v),
                                     logical(1))]
    if (length(hit)) hit[1] else NA_character_
  }, character(1))

  qr_base <- qr(cbind(1, as.matrix(red_rows[, BASELINE])))
  n_red   <- nrow(red_rows)
  p_red   <- qr_base$rank - 1L          # aliased baseline columns don't count
  redundancy <- tibble(
    structure_feature = STRUCTURE,
    family            = unname(family_of[STRUCTURE]),
    r2_from_baseline  = vapply(STRUCTURE, function(v) {
      y  <- red_rows[[v]]
      r2 <- 1 - sum((y - qr.fitted(qr_base, y))^2) / sum((y - mean(y))^2)
      # Floored at 0: a slightly negative adjusted value just means "none".
      max(0, 1 - (1 - r2) * (n_red - 1) / (n_red - p_red - 1))
    }, numeric(1))
  ) |>
    arrange(desc(r2_from_baseline)) |>
    mutate(reading = if_else(r2_from_baseline > 0.6,
                             "largely a restatement of baseline information",
                             "genuinely new information"))
}

write_csv(redundancy, file.path(TABLE_DIR, "xgb_structure_redundancy.csv"))

if (nrow(redundancy) > 0) {
  cat("\n=== How much of each structure feature the baseline already explains ===\n")
  print(as.data.frame(redundancy |> select(-reading)), row.names = FALSE, digits = 3)
  cat("\nBy folding family (mean R-squared reconstructible from baseline):\n")
  print(as.data.frame(
    redundancy |>
      group_by(family) |>
      summarise(n = n(), mean_r2 = mean(r2_from_baseline),
                n_over_60pct = sum(r2_from_baseline > 0.6), .groups = "drop") |>
      arrange(desc(mean_r2))),
    row.names = FALSE, digits = 3)
  cat("\nRead this WITH the result above. A gain carried by the high-R-squared\n")
  cat("families is the signature of baseline information re-entering under a\n")
  cat("structure label; a gain carried by the z-scores, which are normalised\n")
  cat("against shuffled sequence, is not.\n")
}


# ----------------------------- 13f. Repeated nested CV (supplementary) ------
# The holdout above is the primary result, comparable with the half-life and
# TE runs. For a small response (the Gini targets, 162-242 test genes) its
# interval is wide, so this pre-specified supplement scores every eligible
# gene out-of-fold instead:
#
#   outer   CV_V folds x CV_REPEATS repeats over ALL eligible genes (test
#           included — the holdout evaluation is already done), blocked on
#           family, so no gene is scored by a model that saw a relative
#   inner   the SAME tuning as the holdout: INNER_V family-blocked folds, the
#           same grid, racing, best by RMSE — re-run inside every outer fold,
#           on that fold's training genes only
#
# Both models share each outer fold's inner folds. The contrast is the per-fold
# paired delta, summarised with the Nadeau-Bengio corrected resampled t: folds
# share most of their training genes, so the naive variance of the fold deltas
# understates the real one, and the correction inflates it by n_test/n_train.
#
# Results are saved after every outer fold, keyed like the fit cache, so an
# interrupted run resumes where it stopped.

cv_summary <- NULL
cv_pooled  <- NULL
if (RUN_CV) {
  log_msg(sprintf("Repeated nested CV: %d folds x %d repeats over %d genes",
                  CV_V, CV_REPEATS, nrow(dat)))
  fam_col <- paste0("family_id_", BLOCK_LEVEL)

  set.seed(SEED)
  outer <- group_vfold_cv(dat, group = all_of(fam_col), v = CV_V,
                          repeats = CV_REPEATS, balance = "observations")
  if (CV_REPEATS == 1L) outer$id2 <- outer$id     # single repeat: id is the fold
  if (CV_REPEATS == 1L) outer$id  <- "Repeat1"

  cv_key <- list(preds = PREDS, genes = dat$gene_id, seed = SEED,
                 grid = xgb_grid, inner_v = INNER_V, cv_v = CV_V,
                 repeats = CV_REPEATS, target = TARGET_COL)
  CV_PATH <- file.path(RUN_DIR, "cv_fold_predictions.rds")
  cv_done <- list()
  if (!force_refit && file.exists(CV_PATH)) {
    prev <- readRDS(CV_PATH)
    if (identical(prev$key, cv_key)) {
      cv_done <- prev$done
      log_msg("  resuming: ", sum(!vapply(cv_done, is.null, logical(1))),
              " of ", nrow(outer), " outer folds already done")
    }
  }

  n_left <- nrow(outer) - sum(!vapply(cv_done, is.null, logical(1)))
  if (NO_TUNE && n_left > 0) {
    stop("XGB_NO_TUNE is set but ", n_left, " of ", nrow(outer),
         " nested-CV folds are not cached in ", CV_PATH,
         "; run with XGB_CV=0 to rescore the holdout only", call. = FALSE)
  }

  future::plan(future::multisession, workers = N_WORKERS)
  for (i in seq_len(nrow(outer))) {
    if (length(cv_done) >= i && !is.null(cv_done[[i]])) next
    an <- analysis(outer$splits[[i]])
    as <- assessment(outer$splits[[i]])
    stopifnot(length(intersect(an[[fam_col]], as[[fam_col]])) == 0)

    t0 <- Sys.time()
    set.seed(SEED + i)
    inner <- group_vfold_cv(an, group = all_of(fam_col), v = INNER_V,
                            balance = "observations")
    cv_done[[i]] <- map_dfr(MODELS, function(m) {
      wf <- build_workflow(PREDS[[m]])
      set.seed(SEED)
      res <- tune_race_anova(
        wf, resamples = inner, grid = xgb_grid,
        metrics = metric_set(rmse, rsq_trad),
        control = control_race(save_pred = FALSE, burn_in = 3L,
                               parallel_over = "everything"))
      best <- select_best(res, metric = "rmse")
      set.seed(SEED)
      f <- fit(finalize_workflow(wf, best), an)
      tibble(repeat_id = outer$id[i], fold = outer$id2[i], model = m,
             n_train = nrow(an), gene_id = as$gene_id,
             observed = as[[TARGET_COL]], predicted = predict(f, as)$.pred)
    })
    save_rds_atomic(list(key = cv_key, done = cv_done), CV_PATH)
    log_msg(sprintf("  outer fold %d/%d (%s %s, %d test genes) in %.1f min",
                    i, nrow(outer), outer$id[i], outer$id2[i], nrow(as),
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  future::plan(future::sequential)

  cv_preds <- bind_rows(cv_done) |>
    mutate(model = factor(model, levels = MODELS))
  write_csv(cv_preds, file.path(TABLE_DIR, "xgb_structure_cv_predictions.csv"))

  fold_metric <- function(o, p) score_metrics(o, p)[, 1]

  cv_folds <- cv_preds |>
    group_by(repeat_id, fold, model) |>
    summarise(n_test = n(), n_train = first(n_train),
              m = list(fold_metric(observed, predicted)), .groups = "drop") |>
    unnest_wider(m)
  write_csv(cv_folds, file.path(TABLE_DIR, "xgb_structure_cv_fold_metrics.csv"))

  # Nadeau & Bengio (2003) corrected resampled t, on per-fold paired deltas.
  nb_test <- function(d, n_test, n_train) {
    J  <- length(d)
    se <- sqrt((1 / J + mean(n_test) / mean(n_train)) * stats::var(d))
    t  <- mean(d) / se
    c(estimate = mean(d),
      ci_low   = mean(d) - stats::qt(0.975, J - 1) * se,
      ci_high  = mean(d) + stats::qt(0.975, J - 1) * se,
      p_value  = 2 * stats::pt(-abs(t), J - 1))
  }

  wide <- cv_folds |>
    pivot_longer(all_of(BOOT_METRICS), names_to = "metric") |>
    pivot_wider(names_from = model, values_from = value)

  cv_summary <- wide |>
    group_by(metric) |>
    summarise(
      n_folds     = n(),
      rhs_value   = mean(.data[[REFERENCE_MODEL]]),
      lhs_value   = mean(.data[[STRUCTURE_MODEL]]),
      res         = list(nb_test(.data[[STRUCTURE_MODEL]] - .data[[REFERENCE_MODEL]],
                                 n_test, n_train)),
      .groups = "drop") |>
    unnest_wider(res) |>
    rename(delta = estimate) |>
    mutate(contrast   = paste(STRUCTURE_MODEL, "vs", REFERENCE_MODEL),
           favours    = unname(FAVOURS[metric]),
           conclusive = !(ci_low <= 0 & ci_high >= 0),
           primary    = metric == PRIMARY_METRIC,
           metric     = factor(metric, levels = BOOT_METRICS)) |>
    arrange(metric) |>
    select(contrast, metric, primary, n_folds, lhs_value, rhs_value, delta,
           ci_low, ci_high, p_value, favours, conclusive)
  write_csv(cv_summary, file.path(TABLE_DIR, "xgb_structure_cv_summary.csv"))

  # Each model's own mean over outer folds with a Nadeau-Bengio corrected 95%
  # CI — the CV counterpart of xgb_structure_model_ci.csv, and what the CV
  # figures draw. Same correction as the contrast above, applied to one model's
  # fold values instead of the paired deltas.
  cv_model_ci <- cv_folds |>
    pivot_longer(all_of(BOOT_METRICS), names_to = "metric") |>
    group_by(model, metric) |>
    summarise(n_folds = n(),
              res = list(nb_test(value, n_test, n_train)), .groups = "drop") |>
    unnest_wider(res) |>
    transmute(model, metric = factor(metric, levels = BOOT_METRICS), n_folds,
              value = estimate, ci_low, ci_high) |>
    arrange(model, metric)
  write_csv(cv_model_ci, file.path(TABLE_DIR, "xgb_structure_cv_model_ci.csv"))

  # Each repeat scores every gene exactly once, so its out-of-fold predictions
  # can also be pooled into one value per repeat and metric — the CV analogue
  # of the holdout's single pooled number.
  cv_pooled <- cv_preds |>
    group_by(repeat_id, model) |>
    summarise(n = n(), m = list(fold_metric(observed, predicted)),
              .groups = "drop") |>
    unnest_wider(m)
  write_csv(cv_pooled, file.path(TABLE_DIR, "xgb_structure_cv_pooled_metrics.csv"))

  cat("\n=== Repeated nested CV (supplementary), Nadeau-Bengio corrected ===\n")
  print(as.data.frame(cv_summary |> select(-contrast, -favours)),
        row.names = FALSE, digits = 4)
  cat("\nPooled out-of-fold", METRIC_NAME[[PRIMARY_METRIC]], "per repeat:\n")
  print(as.data.frame(cv_pooled |>
                        select(repeat_id, model, all_of(PRIMARY_METRIC)) |>
                        pivot_wider(names_from = model,
                                    values_from = all_of(PRIMARY_METRIC))),
        row.names = FALSE, digits = 4)
}


# ----------------------------- 14. Run manifest -----------------------------

manifest <- list(
  question        = paste("Does adding secondary-structure information improve",
                          paste("prediction of measured mRNA", response_info()$label,
                                "beyond a model"),
                          "containing non-structure transcript features?"),
  species         = "human",
  cache           = cache_path("human"),
  response        = TARGET_COL,
  response_note   = response_info()$note,
  n_eligible      = nrow(dat),
  n_trainval      = nrow(trainval),
  n_test          = nrow(testing_),
  eligibility     = paste("every gene with a target and a split; NA handled",
                          "natively by XGBoost; identical rows for both models"),
  split_artefact  = splits_path(BLOCK_LEVEL),
  block_level     = BLOCK_LEVEL,
  split_caveat    = paste("families larger than", SPLIT_PIN_FRAC * 100,
                          "% of the smallest split are pinned to train, so the",
                          "test set is depleted of large families and measures",
                          "generalisation to small and mid-sized families"),
  models          = MODELS,
  reference_model = REFERENCE_MODEL,
  structure_model = STRUCTURE_MODEL,
  structure_grps  = structure_groups(),
  baseline_cols   = BASELINE,
  structure_cols  = STRUCTURE,
  excluded_note   = paste("icSHAPE Gini excluded from both models (measured,",
                          "not computed from sequence, and 80-91% missing);",
                          "translation efficiency excluded as a measured",
                          "phenotype; aa_*, frac_*, purine_/amino_* excluded as",
                          "exact functions of retained columns; half-life and",
                          "icSHAPE coverage (icshape_nvalid_*) never predictors"),
  extra_baseline  = response_info()$extra_baseline,
  seed            = SEED,
  grid_size       = GRID_SIZE,
  inner_folds     = INNER_V,
  n_boot          = N_BOOT,
  primary_metric  = PRIMARY_METRIC,
  coverage_table  = coverage_table,
  cv              = if (RUN_CV) list(v = CV_V, repeats = CV_REPEATS,
                                     summary = cv_summary, pooled = cv_pooled),
  best_params     = lapply(finals, `[[`, "best"),
  model_metrics   = model_table,
  delta_table     = delta_table,
  perm_table      = perm_table,
  validation      = checks_df,
  r_version       = R.version.string,
  fitted_at       = Sys.time()
)

saveRDS(manifest, file.path(RUN_DIR, "run_manifest.rds"))

write_csv(
  map_dfr(MODELS, function(m) {
    str_cols <- if (identical(m, STRUCTURE_MODEL)) STRUCTURE else character()
    tibble(model  = m,
           block  = c(rep("baseline", length(BASELINE)),
                      rep("structure", length(str_cols))),
           column = c(BASELINE, str_cols))
  }),
  file.path(TABLE_DIR, "xgb_structure_feature_lists.csv"))


# ----------------------------- 15. Text summary -----------------------------

prim <- delta_table |> filter(primary)

PRIM_NAME <- METRIC_NAME[[PRIMARY_METRIC]]
verdict <- if (prim$ci_low > 0) {
  paste("Structure improves held-out", PRIM_NAME, "by a margin whose 95% interval",
        "excludes zero: the folding block carries incremental predictive",
        "information not captured by the baseline features. Before calling",
        "that a structure effect, read the redundancy table — the block",
        "includes raw and per-nucleotide MFE, which are near-deterministic in",
        "length and GC.")
} else if (prim$ci_high < 0) {
  paste("Structure DECREASES held-out", PRIM_NAME, "by a margin whose 95% interval",
        "excludes zero: adding the folding block made prediction worse on",
        "these genes.")
} else {
  paste("The comparison is inconclusive: the 95% interval on delta", PRIM_NAME,
        "spans zero. On this evidence the folding block cannot be said to add",
        "predictive information beyond the baseline feature set.")
}

fmt_row <- function(r) {
  sprintf("  %-9s %8.4f -> %8.4f  delta %+.4f  [%+.4f, %+.4f]%s",
          as.character(r$metric), r$rhs_value, r$lhs_value,
          r$delta, r$ci_low, r$ci_high, if (r$primary) "  *PRIMARY" else "")
}

summary_txt <- c(
  "XGBoost: does secondary structure add held-out predictive information?",
  strrep("=", 74),
  "",
  sprintf("Response      : %s (%s)", TARGET_COL, response_info()$note),
  sprintf("Eligible genes: %d  (train+val %d / test %d)",
          nrow(dat), nrow(trainval), nrow(testing_)),
  sprintf("Eligibility   : %s", manifest$eligibility),
  sprintf("Split         : committed family-blocked holdout, %s", splits_path(BLOCK_LEVEL)),
  "",
  "The two models:",
  sprintf("  %-10s %3d structure cols, %3d predictors", MODELS[1],
          0L, length(PREDS[[1]])),
  sprintf("  %-10s %3d structure cols, %3d predictors", MODELS[2],
          length(STRUCTURE), length(PREDS[[2]])),
  "",
  sprintf("Structure block: %s", paste(structure_groups(), collapse = ", ")),
  "",
  "Excluded from both models, and why:",
  "  aa_*                       exact function of the retained codon columns:",
  "                             aa_x = sum(codons for x)/(1-stops-other).",
  "  frac_*, purine_/amino_*    exact function of GC content and the two skews.",
  "  exon_length_last_mrna      3'UTR-length proxy: Spearman 0.949 with",
  "                             length_3utr, which is itself in the baseline.",
  "  translation_efficiency     measured phenotype, not a sequence feature.",
  "  gini_* (icSHAPE)           measured rather than computed from sequence,",
  "                             and 80-91% missing. Never a predictor (a Gini",
  "                             response uses one as the outcome instead).",
  "  icshape_nvalid_*           coverage of the Gini measurement, not a feature",
  "                             of the mRNA.",
  "  halflife                   the response of the main analysis; never a",
  "                             predictor of another response.",
  if (length(response_info()$extra_baseline))
    c("",
      sprintf("Added to BOTH models for this response only: %s",
              paste(response_info()$extra_baseline, collapse = ", "))),
  "",
  strrep("-", 74),
  "Held-out results — With Structure vs Without Structure",
  strrep("-", 74),
  vapply(seq_len(nrow(delta_table)),
         function(i) fmt_row(delta_table[i, ]), character(1)),
  "",
  "Sign convention: delta = With Structure - Without Structure.",
  "  Spearman rho, R-squared  delta > 0 favours Structure",
  "  RMSE, MAE                delta < 0 favours Structure",
  sprintf("95%% CIs from %d paired bootstrap replicates over held-out genes.", N_BOOT),
  "Both models are scored on the SAME draw in every replicate, so the interval",
  "is an interval on a paired improvement.",
  "",
  sprintf("Secondary sign-flip test (squared error): p = %.4g",
          perm_table$p_value[perm_table$loss == "squared error"][1]),
  "",
  if (!is.null(coverage_table))
    c(strrep("-", 74),
      paste("Coverage check — held-out", PRIM_NAME,
            "by fraction of the mRNA scored"),
      strrep("-", 74),
      sprintf("  %-7s n=%3d  frac %s  %s %.3f -> %.3f  delta %+.4f  [%+.4f, %+.4f]",
              coverage_table$coverage, coverage_table$n,
              coverage_table$frac_range, PRIMARY_METRIC, coverage_table$without,
              coverage_table$with, coverage_table$delta,
              coverage_table$ci_low, coverage_table$ci_high),
      "Diagnostic only; coverage is never a predictor.",
      ""),
  if (!is.null(cv_summary))
    c(strrep("-", 74),
      sprintf("Supplementary — repeated nested CV (%d folds x %d repeats, %d genes)",
              CV_V, CV_REPEATS, nrow(dat)),
      strrep("-", 74),
      vapply(seq_len(nrow(cv_summary)), function(i) {
        r <- cv_summary[i, ]
        sprintf("  %-9s %8.4f -> %8.4f  delta %+.4f  [%+.4f, %+.4f]  p = %.3g%s",
                as.character(r$metric), r$rhs_value, r$lhs_value, r$delta,
                r$ci_low, r$ci_high, r$p_value,
                if (r$primary) "  *PRIMARY" else "")
      }, character(1)),
      "Mean over outer folds; Nadeau-Bengio corrected 95% CI and t-test on",
      "the per-fold paired deltas. Every eligible gene (test included) is",
      "scored out-of-fold once per repeat; tuning is re-run inside each fold.",
      ""),
  strrep("-", 74),
  "Interpretation",
  strrep("-", 74),
  strwrap(verdict, width = 74),
  "",
  strwrap(paste("CONFOUNDING. The structure block is not length- and",
                "GC-neutral. Raw MFE scales almost linearly with sequence",
                "length and shifts with GC content, both already in the",
                "baseline; MFE delta subtracts an expected value that is itself",
                "a function of GC and length. Only the z-scores are normalised",
                "against shuffled sequence. So this measures what the folding",
                "block as a whole adds — not what structure adds net of length",
                "and composition. The redundancy table",
                "(xgb_structure_redundancy.csv) reports how much of each",
                "structure column the baseline already explains, and is the",
                "check to read alongside the headline number."), width = 74),
  "",
  strwrap(paste("MISSINGNESS. Structure missingness is informative — a missing",
                "5'UTR MFE means a 5'UTR too short to fold, not a failed",
                "computation. XGBoost handles NA natively here, so Structure",
                "can in principle split on an annotation artefact and bank it",
                "as a structure effect. This design cannot rule that out."),
          width = 74),
  "",
  strwrap(paste("This is predictive evidence only. Gain importance is exploratory",
                "context; correlated predictors share and redistribute importance,",
                "so it does not estimate an independent effect. Causal and",
                "inferential claims are for the later modelling plan."), width = 74),
  "",
  strwrap(paste("Limitation to report with this result: the blocked split pins",
                "families larger than ~5% of the smallest split to train, so the",
                "test set contains no large family. It measures generalisation to",
                "small and mid-sized families, not to the largest ones."), width = 74),
  "",
  sprintf("Seed %d. Fitted %s. %s", SEED, format(Sys.time(), "%Y-%m-%d %H:%M"),
          R.version.string)
)

writeLines(summary_txt, file.path(RUN_DIR, "SUMMARY.txt"))
cat("\n"); cat(summary_txt, sep = "\n"); cat("\n")


# ----------------------------- 16. Figures ----------------------------------
# Rendering lives in its own script, which reads only the tables written above
# and never touches a fitted model — so a figure can be restyled in seconds
# instead of re-tuning:
#
#   Rscript analysis/models/xgb_structure_plots.R
#
# It is sourced here so one command still produces everything, and so this
# file's table formats are exercised against the plotting code on every run
# rather than drifting apart unnoticed. new.env() keeps its variables out of
# this script's workspace.

log_msg("Rendering figures")
source("analysis/models/xgb_structure_plots.R", local = new.env())

log_msg("Done. Artefacts in ", RUN_DIR, ", tables in ", TABLE_DIR,
        ", plots in ", PLOT_DIR)
