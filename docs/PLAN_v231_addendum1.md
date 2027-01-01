# v231 addendum 1: build rules

Date: 2026-12-30. Written after the plan was frozen (commit 9b1aac2) and before any expression, methylation or miRNA value was
read. Only file lists, array types and labels were known. The tasks, the test, the bars and the stop rules do not change.

## Found in the file lists
TARGET-AML methylation comes from two arrays: 181 patients on 27k and 98 on 450k. FAB class and CNS disease are spread over
both. CPTAC skin has 157 EPIC and 16 EPIC v2 files. 16 AML patients have RNA and methylation from different samples.

## Rules
1. Methylation probes. A cohort keeps only probes present on every array type it uses. EPIC v2 probe names lose their suffix
   and copies are averaged. AML stays in the main set. Because its shared probe set is small and could tilt toward a tie, the
   main reading is also given without AML (18 tasks, 13 cohorts), as a described check.
2. GDC files: docs/v231/gdc_manifest.tsv (rule in scripts/v231/gdc_manifest_v231.py). One file per patient and omic.
3. Expression. TPM where the source gives it, else counts per million, then log2(x + 1). Arrays keep the values of the source;
   log2 only if the largest value is above 50. Rows with the same gene name are averaged. All genes are kept.
4. Methylation: beta values as given by the source. M-values are not used. miRNA: reads per million, log2(x + 1).
5. In every cohort, features missing in more than 20% of patients and features with one value only are dropped. No label is used.
   Other gaps, and patients without miRNA, are filled with the training-fold median.
6. No batch correction. Labels and patient lists are the ones counted in v231. A cohort file holds all labeled patients.
   If a source file lacks a counted patient, the patient is dropped, the loss is reported and K0 is checked again.
7. Folds: 5 folds x 5 repeats, stratified, seed 2026, one split file per task, the same for all rows.
8. Rows and seeds as in v229: settings seed 2026, inner folds seed 2026 + fold number. Late fusion is `late_equal`. The expression
   partner of late fusion is the same function run on expression only (its L2 head).

## Scoring
- Macro-F1 on the pooled out-of-fold calls of each repeat, then the mean over repeats, then the mean over the four learners.
- For the 5% test: log ratio of those means (expression over all omics) per task, CR2 by cohort.
- The gap in every task: skill of expression minus skill of all omics.

## Planted labels (stop rules K1 and K2)
- Recipe: draw_planted and ridge_residual of scripts/v227_lib.py (dual form, penalties 1 to 1e7), run inside each main cohort on
  all its patients, with the 5,000 most variable genes and 5,000 most variable probes, scaled. CBTN uses its 465 labeled patients.
- K1: u = 0, one dense and one sparse draw per cohort (28 labels). At u = 0 the kinds differ only by seed. Gap d, patients n.
  SD at 120 patients = square root of the mean of (d - mean d)^2 x n/120, with the mean removed over all 28. It must be 0.036
  or less.
- K2: u = 1, dense, one per cohort (14 labels). The skill ratio and its 90% interval are read as in the main test. The upper
  bound must be under 0.85. u = 0.5, dense (14 labels), is described only.
- These runs use 5 folds x 2 repeats. Seeds 231000 + running index.
- K3: real labels shuffled once per main task (seed 231), 5 folds x 1 repeat, all 8 rows. The mean skill of each side over
  the 20 tasks must be within 0.05 of 0. The TCGA refit check is the v229 one with its 0.01 limit for elastic net.
- If K1, K2 or K3 fails, no real label is scored, and I report to the author first.

## Guard against early looks
Fit scripts save probabilities only. No script prints or stores a score on a real label before the single scoring run.

## Note added later on 2026-12-30: patient table made, still before any data value was read
scripts/v231/make_labels_v231.py. All 20 main tasks have the class counts of the plan. Every clinical field that both sample
sheets share agrees for all pairs (UCSF, Berlin, Oslo lung, medulloblastoma, JGOG, Oslo cervix). Baylor and Lund share no clinical
field, so those pairs rest on the sample name only. The main set has 3,003 patients: the plan's 2,890 counted only the larger
task of each cohort. TARGET-NBL histology and stage 4 agree in 116 of 124 primary tumors (94%); the plan's 117 of 126 counted two
patients without a primary sample. The table has patient-level labels, so git holds only the script and the hash.
