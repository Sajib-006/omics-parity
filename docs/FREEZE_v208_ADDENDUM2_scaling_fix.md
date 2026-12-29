# FREEZE v208 addendum 2: scaling bug in the deep rows (2026-12-29)

Written and committed before any corrected score existed. The old scores of all rows were known.

## The bug
`minmax()` in `scripts/run_deep_baselines_v193.py` divides by (max + 1e-10 - min). When a feature has one value in all training rows:
- value not 0: in float32 the 1e-10 is lost, so the division is 0/0 and the feature is NaN;
- value 0: the divisor is 1e-10, so a test patient with a value above 0 gets a scaled value of about 1e9 to 1e10.
Such features are miRNAs. They enter when the feature count k is 1000 or 2000, because the sets have 743 miRNAs, and for sarcoma also at k = 500.

## Where it acts (scan of all outer folds, no model fit)
- NaN: f_sarc_hist (6 of 10 folds at k = 500, all folds at k of 1000 or more) and f_sarc_tp53 (8 of 10 and all). No other task.
- Values above 1e3 in some test rows at k of 1000 or more: all 19 task sets built from TCGA. Not the MOGONET release sets (brca, rosmap).
- So item 3 of the first addendum was wrong: the training of MMDynamics did not diverge by itself. Our input was not finite.

## The fix
A feature that is constant in the training rows is divided by 1 (the rule of scikit-learn's MinMaxScaler). Nothing else changes: same model code,
grids, seeds, folds, epochs, selection rule. Code: `scripts/deep_scalefix_v208.py`.

## What is rerun (all of it, whatever the direction of the change)
- MMDynamics on the 19 TCGA task sets with deep rows, same number of folds as before.
- MOGONET on kipan and lgg (25 folds).
- MMDynamics in the training size analysis (kipan, lgg, ucec, f_blca_tp53; five sizes, 10 folds).
The corrected scores replace the old ones in every table, figure and test that uses these rows. The old files are kept. The paper says that these
rows were corrected after the first scoring.

## What is not rerun
- CMGL and TabPFN-Wide (they do not use this function) and the sets brca and rosmap (no such feature).
- Our own stopped designs that had MMDynamics as one member (frozen ensemble of v208). Their verdicts stay as scored, and the paper names this limit.
- The runtime table (time is not affected by the values).
