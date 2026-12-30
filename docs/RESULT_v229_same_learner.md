# v229 result: the same learner with and without the extra omics

Scored once on 2026-12-29 with scripts/score_same_learner_v229.py (9952eb1). Plan 613bdd4, addendum b0b85d7.
120 outside fits and 1230 TCGA fits, none missing. All readings are descriptive (outside scores of the stored rows
had been seen). Ratio = macro-F1 of mRNA alone over all omics. Intervals are 90 percent, cohort clusters.

| Learner | 30 outside tasks: ratio | TOST p (Holm) | Skill kept | TCGA 33 non-circular: ratio | TCGA 41: ratio |
|---|---|---|---|---|---|
| Logistic against late fusion | 1.011 (1.000 to 1.023) | 0.0008 | 1.03 (1.00 to 1.07) | 1.010 | 1.001 |
| Elastic net | 1.001 (0.993 to 1.009) | below 0.0001 | 1.01 (0.98 to 1.03) | 1.001 | 0.992 |
| XGBoost | 1.011 (0.987 to 1.035) | 0.024 | 1.03 (0.95 to 1.10) | 0.995 | 0.982 |
| L2 logistic | 1.027 (0.992 to 1.064) | 0.18 | 1.07 (0.96 to 1.19) | 1.014 | 1.000 |
| CV pick | 1.028 (0.998 to 1.059) | 0.18 | 1.07 (0.98 to 1.16) | 1.000 | 0.991 |
| Hindsight best of four | 0.999 (0.991 to 1.008) | below 0.0001 | 1.00 (0.97 to 1.02) | 1.000 | 0.990 |

- Pairs 2 and 3 pass readings A and B on the 30 outside tasks, as the plan asked.
- L2 logistic and the CV pick do not show equivalence, because the interval runs above the margin in favor of mRNA.
  Both keep more than 0.90 of the skill (Holm p 0.0026 and 0.0014).
- Elastic net on all omics beat the mRNA logistic row by about 5 percent of the skill. Elastic net on mRNA alone
  closes that gap, so the gap came from the learner and not from the extra omics.
- The 10 earlier outside tasks alone (4 cohorts) are too few to settle any pair (no TOST p under 0.05 after Holm):
  elastic net 0.981 (0.923 to 1.044), XGBoost 0.966 (0.912 to 1.022). Pooled over 40 tasks every pair passes A and B.
- On all 41 TCGA tasks the extra omics help XGBoost a little (0.982, 0.970 to 0.994). That comes mostly from labels
  that an omic defines. Without them it is 0.995 (0.984 to 1.007).
- Leaving out one cohort at a time moves the outside elastic net ratio only between 0.999 and 1.004, and XGBoost
  between 1.003 and 1.017.
- The labels set by methylation show the expected loss: elastic net on mRNA alone reaches 0.83 to 0.97 of the
  all-omics score on the four methylation-class tasks. The comparison can see a real gain when there is one.
