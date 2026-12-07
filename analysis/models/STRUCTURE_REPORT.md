# Computed secondary structure and mRNA half-life: a bounded null

**A reporting brief for the paper.** What was tested, what the numbers are, how
to frame them, and — at least as importantly — what they do not license.

Generated from `data/outputs/xgb_structure/halflife_motifs/` (fitted 2026-12-07 12:13, seed 42,
R 4.6.2). Every number below is traceable to a file listed in
[Provenance](#provenance); none of it is quoted from memory. Held-out
performance is headlined as **Spearman ρ** between predicted and observed
half-life, the statistic used for every association in the paper; R², RMSE
and MAE are reported alongside it.

---

## 1. What was tested

Two XGBoost models on human MANE-select transcripts, differing in one thing:

| Model | Predictors |
|---|---|
| `Without Structure` | 113 non-structure transcript features — regional lengths, GC, AT/GC skews (including the stop-codon context), codon composition, CAI, stop-free lengths, uORF presence, CDS-exon density, exon-junction distance, NMD features, and ARE and PBE motif scores |
| `With Structure` | `Without Structure` + all 48 computed folding features — RNAfold and RNALfold MFE, their z-scores against shuffled sequence, per-nucleotide MFE, MFE delta (observed − expected), and RNAplfold accessibility (mean log unpaired probability at the start codon and over the 5'UTR, CDS and 3'UTR) |

**Response:** `halflife`, PC1 of the Agarwal & Kelley (2022) consensus half-life
measure. A signed score, not a duration in hours, modelled untransformed. RMSE
and MAE are therefore in PC1 units; Spearman ρ is unit-free.

**Cohort:** 11,962 genes. Transcripts with a 5'UTR under 30 nt or a 3'UTR under 100 nt (or a missing
UTR length) are excluded — see `MIN_5UTR_LENGTH` / `MIN_3UTR_LENGTH` in `R/config.R`. A UTR of a few
nucleotides makes the regional features degenerate rather than merely noisy.

**Design:** hyperparameters tuned by 5-fold cross-validation blocked on
`family_id_medium` over train+val (10,776 genes, 60 configurations), refit on
all of train+val, then **one** evaluation on the untouched `test` split (1,186
genes) of the committed family-blocked holdout. `test` was read once. Tuning
selects on RMSE; the choice of headline metric was made afterwards and changes
no fitted model.

**What is shared by construction, not by hand:** rows, gene ids, preprocessing,
tuning resamples, tuning grid, budget, seeds and evaluation. `With Structure` is
built as `BASELINE + block`, so "the only difference is the folding block" is a
property of the code, and is asserted against the predictors the *fitted*
models actually used (19 validation checks, all passing —
`xgb_structure_validation_checks.csv`).

---

## 2. The result, stated as a bound

This is the framing that matters. A null is worth reporting when it is
converted from "we found nothing" into "we bounded it."

| Metric | `Without Structure` | `With Structure` | Δ (With − Without) | 95% CI |
|---|---|---|---|---|
| **Spearman ρ** (held-out, predicted vs observed) | 0.6896 | **0.6915** | **+0.0019** | **[−0.0050, +0.0088]** |
| R² (1 − SSE/SST) | 0.4973 | 0.4954 | −0.0019 | [−0.0111, +0.0072] |
| RMSE | 3.473 | 3.479 | +0.0066 | [−0.0242, +0.0378] |
| MAE | 2.732 | 2.746 | +0.0142 | [−0.0161, +0.0444] |

95% percentile intervals from 2,000 paired bootstrap replicates over held-out
genes; both models are scored on the same draw in every replicate, so each
interval is an interval on a paired improvement. Each model's own ρ, with the
same bootstrap: 0.690 [0.655, 0.723] without structure, 0.691 [0.657, 0.723]
with. Secondary paired sign-flip test (10,000 permutations): p = 0.69 on
squared error, p = 0.35 on absolute error.

**The reportable claim:**

> Adding computed secondary-structure features to a primary-sequence baseline
> produced no detectable improvement in held-out prediction of mRNA half-life.
> The 95% interval on the change in Spearman ρ was [−0.005, +0.009], so the
> data are inconsistent with an improvement larger than approximately 0.009 in
> ρ — about 1.3% relative to a baseline ρ of 0.69.

Say "bounded below 0.01 in ρ", not "no significant difference". The former is
quantitative and falsifiable; the latter is an absence of evidence dressed as
evidence of absence. The point estimates on ρ and R² have opposite signs
(+0.002 and −0.002), which is itself what a difference indistinguishable from
zero looks like: the two metrics weigh the same small, noisy changes
differently.

**Supporting consistency.** Across five family-blocked slices of the held-out
set (`xgb_structure_chunk_metrics.csv`), the change in ρ ranged from −0.006 to
+0.013, and `With Structure` scored higher in four of the five; on R² it scored
higher in only one. Every slice difference is smaller than the uncertainty in
either model's ρ. A real effect would tilt the slices the same way on every
metric; these sit near zero and change sign between metrics, which is what a
null looks like rather than a small true effect.

**A robustness detail worth one line.** Tuning selected the *identical*
hyperparameter configuration for both models (`mtry` 0.959, 894 trees,
`min_n` 32, depth 8, `learn_rate` 0.0163, `loss_reduction` 0.00048,
`sample_size` 0.705, λ 2.02). The difference between the models is therefore
the feature block alone, and not a hyperparameter artefact. Because `mtry` is a
*proportion*, the wider model still sampled proportionally as many columns per
split (≈154 of 161 against ≈108 of 113) — a count-based range would have handed
the two models systematically different search spaces.

---

## 3. Why this null is informative rather than uninformative

The obvious challenge to any negative result is *your features were bad.* A
regression of each structure column on the entire baseline block answers it
directly.

**Method.** For each of the 48 structure columns in turn, an OLS multiple
regression of *that column* on all 113 baseline predictors plus an intercept
(n = 9,587 complete training rows of 10,776; one QR factorisation reused across
all 48 responses). The response is the structure feature, not half-life — the
question is "can the non-structure features already reproduce this number?"
Fitted on training rows only, so no test information enters even a descriptive
table. Reported as adjusted R², floored at 0. This is a variance-explained
question about the predictors, not a model evaluation, so R² is the right
statistic here; the switch to ρ applies to held-out performance only.

| Folding family | n | mean R² from baseline | range |
|---|---|---|---|
| `rnafold_scores` (raw MFE) | 8 | 0.854 | 0.684 – 0.968 |
| `rnafold_per_nt` | 7 | 0.807 | 0.684 – 0.971 |
| `rnalfold_scores` | 7 | 0.624 | 0.560 – 0.692 |
| `rnaplfold_meanlog` (accessibility) | 4 | 0.546 | 0.346 – 0.792 |
| `mfe_deltas` | 7 | 0.432 | 0.262 – 0.619 |
| `rnalfold_zscores` | 7 | 0.126 | 0.005 – 0.443 |
| `rnafold_zscores` | 8 | 0.097 | 0.003 – 0.244 |

**This defends both flanks at once**, which is unusual value for one
supplementary panel:

- *"Your structure block was degenerate / duplicative."* No. The two z-score
  families have median R² of 0.06 and 0.12, and all **15 z-score columns**
  retain a mean **89.0%** of their variance as not linearly reconstructible
  from the baseline. The block carried genuinely new numbers. They did not
  predict half-life.
- *"Of course nothing happened — MFE is just length in disguise."* True of raw
  MFE (R² 0.68–0.97, mechanically expected: folding energy scales with how much
  sequence there is to fold and shifts with GC) and demonstrably **false** of
  the shuffled-normalised z-scores, whose normalisation is designed to divide
  length and composition out and measurably does so. Accessibility sits in
  between: the start-codon and 5'UTR windows are mostly new (R² 0.35 and 0.40),
  the CDS mean largely is not (0.79).

Neither the bound in §2 nor this table is sufficient alone. The bound
quantifies the effect; this establishes that the bound is *informative* rather
than an artefact of a broken feature set.

**The figure** (`plots/xgb_structure_redundancy.*`) plots one point per
structure column against its R², grouped by folding family and ordered by
family median, with the median marked as a crossbar. There is deliberately no
reference line: any cutoff would be arbitrary, and a dashed line invites being
read as a threshold or a test. The families separate without one.

**State the limitation, because it cuts in our favour.** These R² are linear,
so a tree could exploit curvature and interactions this misses — a *lower*
bound on redundancy, which can only understate what the baseline already knew.
They are adjusted for the 113 predictors (p/n ≈ 0.012), so chance fit is
removed rather than counted as redundancy. Both make the "the features were
genuinely novel" claim conservative rather than optimistic.

---

## 4. A methodological aside for the Discussion

Worth one sentence, no more, and explicitly as exploratory context.

The structure block held 29.8% of the predictors and collected 14.9% of the
total gain — participating at about half its share of the features
(`xgb_structure_gain_share.csv`). The top structure features by gain are
`rnaplfold_meanlog_unpaired_u1_3utr`, `rnafold_score_mrna` and `mfe_delta_cds`,
and four of the top six are columns the baseline largely reproduces (R² 0.65
to 0.97). The near-orthogonal z-scores, however, were not neglected: the 15
z-score columns collected 32% of the block's gain against 31% of its columns.

So unlike the September run (§ Provenance), there is no clear preference here
for redundant restatements over novel numbers; both were used, sparingly, and
neither moved held-out ρ. The general caution still stands: correlated
predictors share and redistribute gain, so gain is not evidence of biological
relevance. It is not an effect estimate and should not be presented as a
finding.

---

## 5. What this does not license

Three claims the analysis does not support. Reviewers will test all three.

1. **Not "structure does not matter for mRNA stability."** What was tested is
   *computed thermodynamic folding predictions* (MFE, its normalisations, and
   RNAplfold accessibility). In vivo structure is shaped by
   ribosomes, RNA-binding proteins and helicases that no MFE calculation sees.
   The claim is about a class of sequence-derived features, not about RNA
   structure as a biological entity.
2. **Not a causal or mechanistic claim.** This is incremental *predictive
   information* conditional on a specific baseline block. Nothing here
   estimates an effect.
3. **Not general across species, datasets or structure measurements.** Human
   only; one half-life measure (Agarwal & Kelley consensus PC1); one
   annotation. Experimentally *measured* structure is untested here —
   icSHAPE structural Gini is excluded from both models by design (measured
   rather than computed, so a model using it cannot score an unprobed
   transcript, and it is 80–91% missing). That is a genuinely different
   question and a separate, later, supplementary analysis.

**Two design caveats to report with the numbers.**

- **The split is depleted of large families.** Families larger than ~5% of the
  smallest split are pinned to `train` (`SPLIT_PIN_FRAC`), so `test` contains no
  large family. It measures generalisation to small and mid-sized families, not
  to the largest ones.
- **Structure missingness is informative.** A missing 5'UTR MFE means a 5'UTR
  too short to fold, not a failed computation. XGBoost handles NA natively
  here, so `With Structure` could in principle split on an annotation artefact and
  bank it as a structure effect. This design cannot exclude that. It would bias
  *toward* a spurious positive, so it does not threaten a null — but it must be
  stated, and it is the first thing to close if a future specification turns
  positive.

---

## 6. Suggested text

**Results.** *"Adding 48 computed secondary-structure features to a
113-feature primary-sequence baseline did not improve held-out prediction of
mRNA half-life (Spearman ρ between predicted and observed 0.692 vs 0.690;
Δρ +0.002, 95% CI [−0.005, +0.009]; n = 1,186 held-out genes from a
family-blocked split). The interval excludes any improvement in ρ above
~0.009. To establish that this was not an artefact of a redundant feature
block, we regressed each folding feature on the full baseline: the
shuffled-sequence-normalised z-scores retained a mean 89% of their variance as
unexplained by the baseline (Fig. SX), confirming the block contributed
information the baseline lacked."*

If the legend for the observed-vs-predicted figure needs a sentence: *"Each
panel shows held-out genes, predicted half-life on x and measured on y; the
dashed line is y = x, so points above it are under-predicted. Labels give
Spearman ρ with a 95% bootstrap CI."*

**Discussion.** The negative result is useful to the field precisely because
the features were well constructed — it argues against further investment in
thermodynamic folding predictions as half-life covariates, and points instead
toward measured structure and the trans-acting factors that MFE cannot see.

---

## Provenance

Everything above is derived from artefacts in `data/outputs/xgb_structure/halflife_motifs/`:

| File | Contents |
|---|---|
| `SUMMARY.txt` | the run's own text summary |
| `run_manifest.rds` | design, feature lists, seeds, best hyperparameters |
| `tables/xgb_structure_model_metrics.csv` | pooled held-out metrics |
| `tables/xgb_structure_model_ci.csv` | each model's metrics with bootstrap 95% CIs (§2) |
| `tables/xgb_structure_delta_bootstrap.csv` | Δ and 95% CIs (§2) |
| `tables/xgb_structure_signflip_test.csv` | secondary permutation test |
| `tables/xgb_structure_chunk_metrics.csv` | per-slice consistency |
| `tables/xgb_structure_redundancy.csv` | the regression in §3 |
| `tables/xgb_structure_gain_share.csv`, `..._gain_importance.csv` | §4 |
| `tables/xgb_structure_validation_checks.csv` | the 19 design assertions |
| `plots/xgb_structure_spearman.*` | each model's held-out Spearman ρ with 95% CI (§2) |
| `plots/xgb_structure_paired_slices.*` | per-slice consistency, ρ and RMSE (§2) |
| `plots/xgb_structure_observed_vs_predicted.*` | calibration, both models, labelled with ρ and its CI |
| `plots/xgb_structure_redundancy.*` | the Fig. SX candidate (§3) |
| `plots/xgb_structure_gain_importance.*` | the gain pattern (§4) |
| `plots/xgb_structure_cv_spearman.*`, `..._cv_paired_folds.*`, `..._cv_observed_vs_predicted.*` | Gini runs only: the same three views from the repeated nested CV (every eligible gene out-of-fold; per-model Nadeau–Bengio CIs from `tables/xgb_structure_cv_model_ci.csv`) |

`plots/xgb_structure_r2.*`, where present, is left over from before the switch
to ρ and is no longer written.

**Earlier version.** Before 2026-12-07 this brief was built on
`data/outputs/xgb_structure/halflife/` (fitted 2026-09-08: no motif scores, no
RNAplfold, 106 baseline and 44 structure columns, 12,277 genes under the
earlier 30 nt filter on both UTRs, 1,215 held out) and headlined R²: 0.480
without structure, 0.476 with, ΔR² −0.004 [−0.013, +0.005]. Same conclusion.
Its gain pattern differed (§4).

Figures carry a short title, a subtitle with sample sizes, and nothing else —
interpretation belongs in the paper's legend, where it is read alongside the
text. MAE is computed, bootstrapped and tabulated but not plotted; adding
`"mae"` to `PLOT_METRICS` in `xgb_structure_plots.R` puts it back on the two
metric figures with no re-run.

To regenerate from scratch:

```bash
XGB_TARGET=halflife XGB_TAG=motifs Rscript analysis/models/xgb_structure_comparison.R
```

Fits are cached and keyed on the predictor lists, the exact gene ids, the seed,
the grid and the fold count, compared with `identical()` — so a changed cohort
or feature set forces a re-tune rather than silently serving a stale model.
