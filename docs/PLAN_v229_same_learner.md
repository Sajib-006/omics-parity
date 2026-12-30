# v229: the same learner with and without the extra omics

Date: 2026-12-29. Written before any v229 row was fit or scored.
Status: DESCRIPTIVE. The outside scores of the all-omics rows and of the mRNA logistic row were seen
before this plan (v220, v222). No reading here can be called a confirmatory test.

## Question
The main comparison sets a logistic model on mRNA against late fusion. Elastic net and XGBoost on all
omics score a little higher than late fusion. Is that from the extra omics, or from the learner?
We fit the same learners on mRNA alone, so that only the data differ inside each pair.

## Tasks
- Outside: 30 tasks of v222 (primary set) and 10 T3 tasks of v220 (x_ tasks, reported apart and pooled).
- TCGA: the 41 tasks of paper/numbers/mrna_vs_le.csv, stored outer folds 0 to 9.

## New rows (mRNA block only)
`enet_mrna`, `xgb_mrna`, `l2_mrna`. Code: run_simple_baselines_v193.spaces, unchanged. Same grids, 20
random settings, inner 3-fold CV, same seeds (2026, or 2026 + fold), same prefilter, same mRNA features
after harmonisation. XGBoost runs on cuda.

## Pairs (mRNA alone against all omics)
1. mrna_only_lr against late_equal (stored, both).
2. enet_mrna against enet_concat.
3. xgb_mrna against xgboost.
4. l2_mrna against l2_concat.
5. CV pick among the three new rows against the CV pick among late_equal, enet_concat, xgboost, l2_concat.
   The pick uses the stored inner-CV score on TCGA only.
6. Hindsight best of four against hindsight best of four (mrna_only_lr plus the three new rows, against
   the four all-omics rows). Both sides get the same number of tries, so luck is balanced.

## Readings, fixed now
- A. Mean log ratio of macro-F1, CR2 standard error by cohort, TOST at 5 percent (same code as v222).
- B. Skill = macro-F1 minus 1/K. Ratio of mean skill (mRNA over all omics) with a 90 percent interval,
  and the one-sided CR2 test that mean(skill_mRNA - 0.90 x skill_all) is above 0.
- C. TCGA: mean log ratio per pair over the 41 tasks, and without the tasks whose label an omic defines
  (v222_common.CIRCULAR). Cancer type is the cluster.
All six pairs are printed whatever they show. p values are given without and with Holm over the six pairs.

## What we will write
- Pairs 2 and 3 pass A and B on the outside tasks: the result holds inside each learner, and the paper says so.
- A pair fails: the paper says how much skill mRNA alone keeps for that learner, and does not use
  "equivalent" for that learner.
- The main test (pair 1) and its verdict do not change either way.

## Checks before scoring
- The same script refits enet_concat and xgboost on all omics for one outside task and one TCGA fold.
  Elastic net must match the stored row to 1e-6 in macro-F1 (TCGA) and in probability (outside, 1e-4).
  XGBoost must match to 0.01 in macro-F1.
- Every row file exists, with finite probabilities and the stored patient order. No row is dropped.

## Addendum 1 (2026-12-29, about 20:05, before any new row was scored)
The refit check missed one limit. Elastic net probabilities on the outside task z_paad_kras differed from the
stored file by up to 0.0038 (limit 0.0001). All other checks were exact: elastic net and XGBoost macro-F1 on the
TCGA fold, XGBoost probabilities outside, and every class call outside.
Cause: the elastic net solver (saga) visits rows in random order and the stored code sets no seed for it.
Test: four fresh refits differ from each other by 0.0027 to 0.0033, and from the stored file by 0.0024 to 0.0039,
with the same class calls in every comparison (artifacts/v229/drift.json, job 1222742).
Decision: the limit was set too tight for this solver. It is now 0.01 for elastic net probabilities. The code and
the seeds do not change, and no row is refit.
The scorer (scripts/score_same_learner_v229.py, commit 9952eb1) was dry-run on stored rows only. PAM50 `brca` counts
as a label set by an omic, as in the paper, so the non-circular TCGA set has 33 tasks.
