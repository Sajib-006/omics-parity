# Result: deep rows after the scaling fix (2026-12-29)

Rule: docs/FREEZE_v208_ADDENDUM2_scaling_fix.md (commit 17864b6, before any corrected score). Code: scripts/deep_scalefix_v208.py. ARC falcon jobs
1217460 to 1217470 (V100 and A30 cards). All 21 benchmark runs and all 100 + 100 training size cells finished, and all probabilities are finite.

| Row | Task | Before | Corrected |
|---|---|---|---|
| mmdynamics | brca_tcga | 0.848 | 0.847 |
| mmdynamics | coadread | 0.743 | 0.742 |
| mmdynamics | f_blca_tp53 | 0.803 | 0.796 |
| mmdynamics | f_cesc_grade | 0.586 | 0.579 |
| mmdynamics | f_cesc_pik3ca | 0.620 | 0.632 |
| mmdynamics | f_lihc_cna | 0.680 | 0.681 |
| mmdynamics | f_lihc_grade | 0.400 | 0.400 |
| mmdynamics | f_paad_grade | 0.360 | 0.363 |
| mmdynamics | f_paad_tp53 | 0.773 | 0.768 |
| mmdynamics | f_sarc_hist | 0.351 | 0.679 |
| mmdynamics | f_sarc_tp53 | 0.429 | 0.690 |
| mmdynamics | f_thca_cna | 0.664 | 0.676 |
| mmdynamics | f_thca_hist | 0.503 | 0.511 |
| mmdynamics | hnsc | 0.834 | 0.837 |
| mmdynamics | kipan | 0.952 | 0.952 |
| mmdynamics | lgg | 0.695 | 0.694 |
| mmdynamics | prad | 0.742 | 0.723 |
| mmdynamics | stad | 0.851 | 0.844 |
| mmdynamics | ucec | 0.799 | 0.796 |
| mogonet | kipan | 0.954 | 0.946 |
| mogonet | lgg | 0.670 | 0.675 |

- Best row, tasks marked real, and Holm verdicts of the noise test: the same on all 42 tasks.
- Held-out noise test: observed gap over null mean 0.71 (was 0.68), p 0.95 (was 0.96), still within noise. Without the two MMDynamics rows of the
  frozen ensemble, which keep the old scaling: 0.77, p 0.91, same reading (docs/scalefix_v208/).
- Cross-repeat pick on held-out tasks: ahead of LE on 7 of 11 (was 8), gain 0.003 (was 0.006).
- Deep rows reach the best simple row in 4 of 50 pairs (was 4). MMDynamics: mean regret 0.050 (was 0.078), median ratio 0.948 (was 0.931).
- Training size analysis, MMDynamics over the best simple row at 10, 25, 50, 75 and 100 percent: 0.975, 0.956, 0.965, 0.975, 0.978
  (was 0.936, 0.949, 0.975, 0.974, 0.979).
- Biology test B4 (shared errors) also reads the MMDynamics predictions of the held-out tasks, so it was scored again with the corrected rows
  (scripts_v216/b4_scalefix_v216.py): 25 of 29 testable tasks pass, as before. Four tasks changed slightly (f_blca_tp53, f_sarc_hist, f_sarc_tp53, f_thca_hist).
- Old files: artifacts/stats_v218_before_scalefix/, docs/scalefix_v208/*_before.*, and the old deep rows.
- Not rerun: the MMDynamics member of the frozen ensemble (v208) and of the versions before it. The verdict of the ensemble stays as scored.
