# v231 result: expression alone against all omics on clinical labels

Date: 2026-12-31. Plan: docs/PLAN_v231_clinical_test.md (frozen 2026-12-30), addenda 1 and 2. Real labels were scored once, after
stop rules K0 to K3 passed (docs/v231/stop_rules.json). All 4,000 fits were present. A second scorer with separate code
(scripts/v231/recompute_v231.py) gives the same numbers.

## Main reading: equivalent, strong tier
20 tasks, 14 cohorts, 12 sources, 3,003 patients. Four learners per side, 5 folds x 5 repeats, CR2 by cohort, 13 df.

| Reading | Value | 90% interval | Bar | Result |
|---|---|---|---|---|
| Skill kept by expression (skill = macro-F1 minus 1/K) | 0.987 | 0.966 to 1.015 | above 0.85 | pass, p = 0.00007 |
| Macro-F1 ratio, expression over all omics | 0.997 | 0.989 to 1.005 | 0.95 to 1.053 | pass, p < 0.0001 |

Mean skill: expression 0.227, all omics 0.230 (gate 0.10, passed). The lower bound 0.966 is above 0.90, the strong tier.
Leaving out any one cohort keeps the result: skill ratio 0.980 to 0.992, lowest bound 0.960. Without AML: 0.990 (0.967 to 1.023).

## Secondary readings, all 15, scored once on 2026-12-31 (addendum 3)
Holm p uses the larger of the guard p and the 5% test p of each reading. Second code: scripts/v231/recompute_sec_v231.py, MATCH.

| Reading | Mean skill, expression / all | Skill ratio (90% interval) | Macro-F1 ratio (90% interval) | Holm p | Verdict |
|---|---|---|---|---|---|
| Tuned pick per side | 0.230 / 0.235 | 0.977 (0.949 to 1.009) | 0.992 (0.983 to 1.002) | 0.0018 | equivalent |
| L2 against late fusion | 0.234 / 0.240 | 0.977 (0.944 to 1.016) | 0.994 (0.982 to 1.006) | 0.0019 | equivalent |
| Elastic net | 0.229 / 0.229 | 0.998 (0.968 to 1.043) | 1.000 (0.986 to 1.013) | 0.0006 | equivalent |
| XGBoost | 0.210 / 0.215 | 0.980 (0.945 to 1.027) | 0.996 (0.983 to 1.010) | 0.0029 | equivalent |
| L2 on joined features | 0.236 / 0.238 | 0.993 (0.967 to 1.022) | 0.998 (0.988 to 1.008) | 0.0012 | equivalent |
| Type (8 tasks) | 0.348 / 0.354 | 0.982 (0.953 to 1.015) | 0.992 (0.977 to 1.006) | 0.0052 | equivalent |
| Grade (4 tasks) | 0.258 / 0.255 | 1.012 (0.918 to 1.246) | 1.006 (0.966 to 1.047) | 0.1128 | not shown |
| Extent (8 tasks) | 0.092 / 0.095 | 0.970 (0.915 to 1.291) | 0.997 (0.985 to 1.010) | 0.0425 | labels too weak to compare |
| Balanced accuracy | 0.231 / 0.232 | 0.998 (0.975 to 1.032) | 1.000 (0.992 to 1.009) | 0.0004 | equivalent |
| AUROC | 0.258 / 0.262 | 0.983 (0.957 to 1.008) | 0.994 (0.985 to 1.003) | 0.0009 | equivalent |
| Expression plus methylation only (20 tasks) | 0.227 / 0.231 | 0.986 (0.962 to 1.019) | 0.996 (0.987 to 1.006) | 0.0009 | equivalent |
| METABRIC (3 tasks, 1 cohort) | 0.182 / 0.174 | 1.047 (1.019 to 1.077) | 1.013 (1.005 to 1.020) | 0.0018 | equivalent |
| CPTAC stage (6 tasks) | 0.073 / 0.066 | 1.107 (0.887 to 2.905) | 1.013 (0.988 to 1.038) | 0.1128 | labels too weak to compare |
| TARGET-NBL stage (1 task) | 0.418 / 0.444 | 0.943 (0.884 to 1.000) | 0.973 (0.945 to 1.000) | 0.1128 | not shown |
| All pooled (30 tasks, 21 cohorts) | 0.198 / 0.199 | 0.997 (0.974 to 1.030) | 1.001 (0.993 to 1.008) | 0.0000 | equivalent |

- 11 of 15 are equivalent. Grade alone and TARGET-NBL stage are not shown. Extent and CPTAC stage are under the 0.10 skill gate.
- Grade alone: 4 tasks, the point value is 1.012 but the interval is wide. No claim for grade by itself.
- TARGET-NBL stage: fusion scored higher with all four learners on this one task (macro-F1 0.944 against 0.918). The interval reaches 1.000.
- METABRIC: expression scored a little higher (interval above 1). One cohort, so the interval covers patient noise only.
- Dropping miRNA from the fusion side changes nothing (0.986 against 0.987), so the tie is not caused by noise from miRNA.
- All pooled: extent and CPTAC stage tasks are weak, so this reading leans on the type and grade tasks.
- Described only: METABRIC ER by staining, macro-F1 0.907 against 0.906. CBTN methylation class PA_INF against PA_MID (110 patients), 0.976
  against 0.961. The plan expected fusion to win here and it did not: expression separates these two classes almost fully.

## Limits the paper must state
- Extent labels are weak in every omic: mean skill 0.092 (expression) and 0.095 (all omics), under the 0.10 gate used for the main
  reading. This family alone supports no claim. AML CNS disease and Oslo cervix stage are at chance on both sides.
- The result rests on type and grade labels. Grade has only 4 tasks and a wide interval.
- Most point estimates are slightly under 1. In JGOG ovary type, fusion has the higher AUROC (0.693 against 0.637). One task, not tested.
- Cross-validation inside each cohort, not transfer from TCGA.
- The bar 0.85 was chosen for power. The bound also clears 0.90.
- Added after seeing the scores, described only: on the 14 tasks with mean skill of at least 0.10, the skill ratio is 0.986
  (0.964 to 1.015).
