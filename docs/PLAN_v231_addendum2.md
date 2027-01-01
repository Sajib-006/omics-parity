# v231 addendum 2: after the data build, before any model fit on a planted, shuffled or real label

Date: 2026-12-30. The cohort files are built (docs/v231/build). A few folds of planted labels were fit only to measure time.
The tasks, the main reading, the bars and the stop rules do not change.

1. Tuning scores. The tuned pick, a declared secondary reading, needs the inner tuning score of each row. Addendum 1 said that no
   score is stored. It now reads: the inner score is saved inside each output file, never printed, and opened only by the scoring
   run. The tuned pick takes, in each outer fold and on each side, the row with the best inner score.
2. miRNA is present in 8 main tasks, not 7 as the plan says (AML 2, Wilms 2, HTMCP cervix 3, CPTAC skin 1).
3. CPTAC skin: only 1 of the 151 labeled patients is on EPIC v2.
4. CBTN methylation: the source lists 835,424 probe ids twice, one copy empty for all our patients. The 20% rule drops the empty
   copy. The array type is not given in the source; the probe count fits EPIC.
5. Baylor RNA titles (yy-nn) map to the count columns (yy-01-0nn) one to one, and the same rule holds on the 81 methylation samples
   that carry both names.
6. Source values: Oslo lung and medulloblastoma expression are already on a log scale (largest value under 50), so no log2 was applied.
   log2 comes before averaging rows with the same gene name. Array rows without a gene name are dropped.
7. Pairing check from the data, no label read (scripts/v231/pairing_v231.py). It is a data check, not a stop rule of the plan. If a
   cohort looks no better than chance, I report it to the author before the real fits.
8. The refit check (K3) uses fit_v231.fit_row on TCGA task f_sarc_tp53, fold 0, limit 0.01 on macro-F1 for elastic net and XGBoost.
9. Holm correction is applied once, after all declared secondary readings are done. The main reading has no correction.
10. The mean skill gate uses the average of the two sides.
11. All rows run on CPU (8 cores, XGBoost device cpu), not on A30 cards. Most of the time is CPU work, and the CPU queues were
    faster on 2026-12-30. Every row on both sides uses the same device.
