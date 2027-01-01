# v231 plan: does expression alone match all omics on clinical labels?

Status: FROZEN, 2026-12-30, on the author's yes, before any data value was read. Hash: docs/PLAN_v231_clinical_test.sha256.
Any later change goes in a dated addendum, committed before scoring.
So far only labels and sample ids were read (docs/COUNTS_v231_clinical.md). Nothing was fit or scored.

## Question
The paper's main outside test uses mostly mutation and copy-number labels. This test asks the same question for labels
that a doctor assigns: tumor type, grade and extent (stage, metastasis, CNS disease).

## Tasks: 20 tasks, 14 cohorts, 12 sources (8 type, 4 grade, 8 extent), 2,890 patients
| Cohort | Type | Grade | Extent |
|---|---|---|---|
| ucsf_mening | | 1 / 2-3 (185) | |
| baylor_mening | | 1 / 2 (110) | |
| berlin_nb | | | stage 4 / other (105) |
| oslo_lung | | | stage I / II-IV (121) |
| lund_lung | adenocarcinoma / other (117) | | |
| target_aml | FAB M1, M2, M4, M5 (215) | | CNS disease (279) |
| target_wt | histology (122) | | stage I-II / III-IV (122) |
| target_nbl | histology (124) | | |
| htmcp_cesc | keratinizing or not (102) | 1-2 / 3 (116) | FIGO I-II / III-IV (119) |
| cptac_skin | | | stage I-II / III-IV (151) |
| magic_mb | histology, 3 classes (586) | | metastasis (573) |
| jgog_ov | serous / other (285) | | |
| oslo_cervix | | | FIGO I-II / III-IV (121) |
| pbta (CBTN) | MB, EPN, ATRT, CRANIO (217) | glioma low / high (248) | |

Label checks done today, labels only:
- TARGET-NBL: histology and stage 4 agree in 117 of 126 patients (93%). The rule was 90%, so stage 4 moves to secondary.
- CBTN: only the stranded RNA library is kept and cell lines are dropped. Classes: MB 99, EPN 66, CRANIO 29, ATRT 23;
  glioma low 193, high 55. Both tasks pass the 100 and 20 rule.
- Smallest classes: 20 (AML CNS disease, Baylor grade). They pass, and calls are pooled over folds before scoring.

METABRIC is kept out of the main set. Its ductal or lobular label was scored before, its patients were used in the
expression-only tier, its methylation is per-gene promoter values, and ER status is close to a one-gene label.
It is reported as its own secondary set.

## Models: the same four learners on each side
L2 logistic (alone, or equal-weight late fusion), elastic net, XGBoost, and L2 on joined features. Same code, same 20 random
settings, inner 3-fold tuning, seed 2026. Only the list of omics differs. For expression alone, L2 on joined features is a
second tuned L2 model on expression (the stored v229 rows mrna_only_lr and l2_mrna).
Outer loop: 5 folds, 5 repeats, stratified. Median fill, top 20,000 variable features, ANOVA top-k and scaling are fit on
training folds only. miRNA is used on the fusion side where it exists (7 tasks).

## Main reading (one test)
Skill = macro-F1 minus 1/K. Each side is the mean over its four learners. Cluster = cohort (CR2, 13 degrees of freedom).
1. Guard: expression keeps more than 0.85 of the all-omic skill (one-sided, 5%).
2. The paper's 5% equivalence test on the macro-F1 ratio, unchanged.
Both must pass. The 90% interval of the skill ratio comes from inverting test 1. A lower bound of 0.90 or more is the strong tier.

Why the guard is needed: with weak labels the 5% test alone is too easy. In simulation it passes 74% of the time when every
label is at chance; the guard passes 5%.
Why 0.85 and not 0.90: this is a choice made for power. At 0.90 the set does not reach 80% power in any noise case below.
The paper must say this.
No task is dropped for a low score, because that would favor lucky tasks.

## What each result means
| Result | What the paper says |
|---|---|
| Mean skill of both sides under 0.10 (read first) | Labels too weak to compare. No claim. |
| Guard and 5% test pass | Equivalent on clinical labels too, with the ratio and its bound |
| Guard passes, 5% test fails | Expression keeps at least 0.85 of the skill; the 5% margin is not shown |
| Guard fails, interval below 1 | Fusion is ahead on clinical labels; the main claim is limited to the molecular labels tested |
| Guard fails, interval covers 1 | Not settled. No equivalence claim for clinical labels |
| Main reading passes, tuned pick under 0.85 | Equivalent on average over learners, but the tuned pick favored fusion |
Every outcome goes in the paper.

## Secondary readings (Holm)
Tuned pick per side; expression L2 against late fusion; each learner; each label family; leave one cohort out; balanced
accuracy; AUROC; expression plus methylation only; METABRIC; TARGET-NBL stage; six earlier CPTAC stage tasks; all tasks pooled.
Described only: CBTN methylation class PA_INF against PA_MID (90 and 20 patients), where fusion should win.
No methylation class is public in GEO for UCSF.

## Power (20,000 simulated runs, real class counts; docs/plan_v231/power_check.py)
| True skill ratio | Low noise | Middle | High noise |
|---|---|---|---|
| 1.00 | 0.95 | 0.87 | 0.68 |
| 0.95 | 0.76 | 0.64 | 0.45 |
| 0.90 | 0.38 | 0.29 | 0.20 |
| 0.85 (false pass) | 0.05 | 0.05 | 0.05 |
Guard only. At bar 0.90 and true ratio 1.00: 0.78, 0.64, 0.45. If skills are 40% lower than assumed: 0.57 (middle noise).
The true skills (mean 0.18) are guesses; the noise comes from stored v229 scores.

## Stop rules, checked before any real clinical label is scored
- K0 size: at least 18 tasks, 8 cohorts, 4 sources. Passes now; checked again after the data are built.
- K1 noise: planted expression-only labels in the real cohorts. The per-task gap at 120 patients must have SD of 0.036 or less
  (power 0.80 at ratio 1.00).
- K2 can the test see a fusion win: planted methylation-only labels (v228 recipe, u = 1, dense) in every main cohort. The upper
  bound of the skill ratio must fall under 0.85. If not, a tie means nothing and the test stops. u = 0.5 is described only.
- K3 sanity: shuffled labels within 0.05 of chance, and one stored TCGA fold refits to the same result.

## Order
Freeze and hash; build data; K0 and K3; planted runs (K1, K2); fit and save probabilities without scoring; score once;
recompute with separate code.

## Cost
Planner's estimate, scaled from TCGA run times and not measured: about 90 A30 GPU-hours (60 to 140). About 25 GB of downloads.

## Limits
- This is cross-validation inside each cohort, not transfer from TCGA like the main test. The paper must say so.
- Fusion may truly win in brain tumors, where methylation is a standard classifier.
- Extent labels may be weak in every omic.
