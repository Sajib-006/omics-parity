# v231 secondary sets: build choices

Date: 2026-12-31, before any score on these sets. All 11 tasks have the class counts of the plan; no patient was lost.
- CPTAC: files picked again from GDC with the rule of gdc_manifest_v231.py. 41 patients and the miRNA quantification files were
  not in the older raw folder and were fetched, md5 checked. Single-cell files that GDC lists under the same type were left out.
  Five patients have no miRNA and get the training-fold median.
- METABRIC: 1,412 patients, those with both omics and a methylation value for at least one of four genes (ESR1, BRCA1, TP53, CDKN2A),
  because the count was made that way. The files hold 1,417 patients with both omics.
- CBTN methylation class: dkfz_v12_methylation_subclass with a class score of 0.9 or more. The plan gives only the counts (90 and 20);
  this cutoff is the one that gives them. Without it the counts are 105 and 30. Described only.
- Pairing check, own methylation ranked against the others (0 is best, 0.5 is chance): 0.036 to 0.107, pancreas 0.189.
