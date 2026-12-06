#!/usr/bin/env bash
# =============================================================================
# Run every XGBoost structure comparison, ordered so an interrupted run still
# leaves complete results behind
# =============================================================================
# Stage 1 is every HOLDOUT comparison (the primary results), Gini first because
# those are minutes rather than hours. Stage 2 is the supplementary repeated
# CV for the two Gini targets, which is most of the runtime.
#
# Safe to kill at any point and rerun with the same command:
#   - a finished holdout fit is reused from its cache (final_fits.rds), so a
#     rerun skips straight to the tables
#   - an interrupted holdout TUNE restarts that one target from scratch
#   - CV resumes from its last saved outer fold (cv_fold_predictions.rds)
# Caches are written write-then-rename, so a kill mid-save cannot corrupt one.
#
# Half-life and TE are refits with the ARE/PBE motifs added; XGB_TAG=motifs
# keeps them beside, not over, the October results.
#
# Usage (from the repo root; detached so closing the terminal doesn't stop it):
#   setsid nohup scripts/run_xgb_structure_all.sh > data/outputs/xgb_structure/run_all.log 2>&1 &
# =============================================================================

set -u
cd "$(dirname "$0")/.."

run() {
  echo "=== $(date '+%F %T') START  $*"
  env "$@" Rscript analysis/models/xgb_structure_comparison.R
  local rc=$?
  echo "=== $(date '+%F %T') END    exit=$rc  $*"
}

# Stage 1: holdout comparisons
run XGB_TARGET=gini_cytoplasm_mrna   XGB_CV=0
run XGB_TARGET=gini_nucleoplasm_mrna XGB_CV=0
run XGB_TARGET=halflife               XGB_TAG=motifs
run XGB_TARGET=translation_efficiency XGB_TAG=motifs

# Stage 2: supplementary repeated nested CV (reuses the stage-1 holdout fits)
run XGB_TARGET=gini_cytoplasm_mrna
run XGB_TARGET=gini_nucleoplasm_mrna

echo "=== $(date '+%F %T') ALL DONE"
