# v231 addendum 3: how the remaining secondary readings are scored

Date: 2026-12-31. Written after the main reading was scored (docs/RESULT_v231_clinical.md) and before any score of the sets below was
computed. The expression plus methylation fits and the TARGET-NBL stage fits were running or done, with no score read. METABRIC and
the six CPTAC cohorts were not built or fit. The main reading does not change.

## Sets
1. METABRIC, three tasks: grade 1-2 / 3, nodes N0 / N+, ductal / lobular. ER by staining is fit and described only, because it is close
   to a one-gene label and would favor expression. Omics: expression and promoter methylation per gene (RRBS). The ductal or lobular
   label was scored earlier in the expression-only tier, and the paper says so.
2. Six CPTAC stage tasks (stage I-II / III-IV): kidney, uterus, stomach, pancreas, lung adenocarcinoma, lung squamous. Omics:
   expression, methylation, miRNA. Their patients were used in the mutation test.
3. TARGET-NBL stage 4 / other, one task.
4. Expression plus methylation only: the main 20 tasks, with the fusion side refit without miRNA in the 8 tasks that have it.
5. All pooled: the main 20, TARGET-NBL stage, three METABRIC tasks, six CPTAC tasks. 30 tasks, 21 cohorts.
6. Described only, no test: METABRIC ER; CBTN methylation class PA_INF against PA_MID, a label defined by methylation.

Build rules, learners, folds, seeds and settings are those of the plan and addenda 1 and 2. A task needs 100 patients and 20 per class
after the build, or it is dropped and the drop is reported.

## Reading
- Sets with two or more cohorts: the same guard and 5% test as the main reading, CR2 by cohort.
- Sets with one cohort (METABRIC, TARGET-NBL stage): no clustering is possible. Patients are drawn with replacement 5,000 times within
  class (seed 231), with the out-of-fold calls held fixed. For METABRIC one draw of patients serves all tasks, stratified by the
  joint label. The 90% interval is the 5th to 95th percentile. The p value of each one-sided test is (1 + number of draws on the wrong
  side) / 5,001. This covers patient noise only, not a new cohort, and the paper says so.
- Weak labels: the 0.10 gate on mean skill is applied to every set and family here. A set under it supports no claim, whatever its p
  value. This choice was made after the main scores were seen. It can only remove claims: it removes the extent family.

## Holm, once
One p value per reading: the larger of the guard p and the 5% test p, since both must pass. The family has 15 readings: tuned pick, L2
against late fusion, elastic net, XGBoost, L2 on joined features, type, grade, extent, balanced accuracy, AUROC, expression plus
methylation only, METABRIC, CPTAC stage, TARGET-NBL stage, all pooled. Leave one cohort out and the run without AML are given as
ranges, with no p value.
Every result goes in the paper's supplement, whatever its direction.
