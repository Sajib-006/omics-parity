# v231: counts for the clinical-label test, second round (labels and ids only)

Date: 2026-12-30. No expression or methylation value was read. Nothing was fit or scored.
Script: docs/counts_v231/count_e1_v231.py. Table: docs/counts_v231/counts_v231.json. Replaces COUNTS_v230.
Rule: RNA and methylation on the same patient, at least 100 patients, at least 20 per class, and at most one label
per family (type, grade, extent, receptor) in each cohort, so near copies are not counted twice.

Main set: 25 tasks, 15 cohorts, 13 sources, 4206 patients. K0 (18 tasks, 8 cohorts, 4 sources) passes.
By family: 9 tumor type, 5 grade, 10 extent (stage, nodes, metastasis), 1 receptor.
With stage in six earlier CPTAC cohorts: 31 tasks, 21 cohorts.

New sources found in this round
- Medulloblastoma, 763 pairs (GSE85218). Labels: Table S1 of Cavalli et al. 2017, publisher file mmc2.
- Baylor meningioma, 110 pairs (GSE189672, GSE189521). Labels: clinical table in GEO.
- JGOG ovarian, 285 pairs (GSE263455). Oslo cervix, 121 pairs (GSE68339). Labels in GEO.
- METABRIC, 1412 pairs (cBioPortal; methylation is RRBS promoter values per gene, not an array).
- Pediatric brain tumors, CBTN, 972 patients with both omics on the same tumor (OpenPedCan v15, open bucket).

Points to handle in the plan
- METABRIC patients were used in the mRNA-only tier, and its ductal or lobular label was scored there.
- CBTN has two RNA library types (667 and 305 patients) and 12 cell-line samples, which must go.
- CNS disease in TARGET-AML and grade in Baylor have exactly 20 patients in the small class.
- miRNA exists only in the GDC cohorts, so most tasks have two omics.

Left out
- Toronto meningioma (GSE270375, 362 pairs): grades are not in GEO and the paper's page needs a login.
- Pediatric leukemia GSE49032 (99 pairs), GSE39004 (62), GSE225847 (under 100 pairs): too few pairs.
- Oslo2 breast and ependymoma: no shared public id. Treatment response, risk group and virus labels: not used.
