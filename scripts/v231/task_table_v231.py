#!/usr/bin/env python3
"""v231: one row per clinical-label task with cohort, label, class sizes, omics and both scores. Class sizes only, no patient-level value.
Reads docs/v231/labels.tsv and labels_sec.tsv (not in git), scores_v231.json, scores_sec_v231.json. Writes docs/v231/task_table_v231.csv."""
import json
from pathlib import Path
import pandas as pd
R = Path(__file__).resolve().parents[2]; D = R / 'docs/v231'
L = pd.concat([pd.read_csv(D / f, sep='\t', dtype=str) for f in ('labels.tsv', 'labels_sec.tsv')])
M = json.loads((D / 'scores_v231.json').read_text())['tasks']; J = json.loads((D / 'scores_sec_v231.json').read_text())
COH = {'ucsf_mening': ('UCSF meningioma', 'GSE183656'), 'baylor_mening': ('Baylor meningioma', 'GSE189672, GSE189521'), 'berlin_nb': ('Berlin neuroblastoma', 'GSE73517, GSE73515'), 'oslo_lung': ('Oslo lung adenocarcinoma', 'GSE66863, GSE66836'),
       'lund_lung': ('Lund lung cancer', 'GSE60645'), 'target_aml': ('TARGET leukemia (AML)', 'TARGET-AML'), 'target_wt': ('TARGET Wilms tumor', 'TARGET-WT'), 'target_nbl': ('TARGET neuroblastoma', 'TARGET-NBL'), 'htmcp_cesc': ('HTMCP cervical cancer', 'CGCI-HTMCP-CC'),
       'cptac_skin': ('CPTAC melanoma', 'CPTAC-3'), 'magic_mb': ('MAGIC medulloblastoma', 'GSE85217, GSE85212'), 'jgog_ov': ('JGOG ovarian cancer', 'GSE263455'), 'oslo_cervix': ('Oslo cervical cancer', 'GSE68339'), 'pbta': ('CBTN brain tumors', 'OpenPedCan v15'),
       'metabric': ('METABRIC breast cancer', 'cBioPortal brca_metabric'), 'pbta_pa': ('CBTN pilocytic astrocytoma', 'OpenPedCan v15'), 'cptac_kidney': ('CPTAC kidney cancer', 'CPTAC-3'), 'cptac_uterus': ('CPTAC endometrial cancer', 'CPTAC-3'), 'cptac_stomach': ('CPTAC stomach cancer', 'CPTAC-3'),
       'cptac_pancreas': ('CPTAC pancreatic cancer', 'CPTAC-3'), 'cptac_bronchus_adeno': ('CPTAC lung adenocarcinoma', 'CPTAC-3'), 'cptac_bronchus_squam': ('CPTAC lung squamous cancer', 'CPTAC-3')}
LAB = {'ucsf_mening__grade': 'WHO grade 1 or 2 to 3', 'baylor_mening__grade': 'WHO grade 1 or 2', 'berlin_nb__extent': 'stage 4 or other', 'oslo_lung__extent': 'stage I or II to IV', 'lund_lung__type': 'adenocarcinoma or other', 'target_aml__type': 'FAB class M1, M2, M4, M5', 'target_aml__extent': 'spread to the central nervous system',
       'target_wt__type': 'favorable or anaplastic histology', 'target_wt__extent': 'stage I to II or III to IV', 'target_nbl__type': 'favorable or unfavorable histology', 'target_nbl__extent': 'stage 4 or other', 'htmcp_cesc__type': 'keratinizing or not', 'htmcp_cesc__grade': 'grade 1 to 2 or 3', 'htmcp_cesc__extent': 'FIGO stage I to II or III to IV',
       'cptac_skin__extent': 'stage I to II or III to IV', 'magic_mb__type': 'histology, three classes', 'magic_mb__extent': 'metastasis or none', 'jgog_ov__type': 'serous or other carcinoma', 'oslo_cervix__extent': 'FIGO stage I to II or III to IV', 'pbta__type': 'tumor type, four classes', 'pbta__grade': 'glioma of low or high grade',
       'metabric__grade': 'grade 1 to 2 or 3', 'metabric__extent': 'lymph nodes with tumor or none', 'metabric__type': 'ductal or lobular', 'metabric__receptor': 'estrogen receptor by staining', 'pbta_pa__methclass': 'methylation class PA_INF or PA_MID'}
MIR = {'target_aml', 'target_wt', 'htmcp_cesc', 'cptac_skin'} | {c for c in COH if c.startswith('cptac_')}
NICE = {'non': 'non-keratinizing', 'kerat': 'keratinizing', 'classic': 'classic', 'desmo/MBEN': 'desmoplastic or MBEN', 'LCA': 'large cell or anaplastic', 'AC': 'adenocarcinoma', 'unfav': 'unfavorable', 'fav': 'favorable', 'FHWT': 'favorable', 'DAWT': 'anaplastic', 'pos': 'positive', 'neg': 'negative', 'LGG': 'low grade', 'HGG': 'high grade', 'MB': 'medulloblastoma', 'EPN': 'ependymoma', 'ATRT': 'rhabdoid tumor', 'CRANIO': 'craniopharyngioma', '4': 'stage 4', '1': 'grade 1', '2': 'grade 2', '2-3': 'grade 2 to 3', 'I': 'stage I', 'II-IV': 'stage II to IV', 'I-II': 'stage I to II', 'III-IV': 'stage III to IV', 'G1-2': 'grade 1 to 2', 'G3': 'grade 3'}
rows = []
for s, T in (('main', M), ('secondary', J['tasks']), ('described', J['described'])):
    for t, v in T.items():
        if s == 'secondary' and t in J['described']: continue
        c, f = t.split('__'); n = L[L.cohort == c][f].dropna().value_counts(); assert int(n.sum()) == v['n'] and len(n) == v['K'], (t, n.to_dict(), v['n'])
        lab = LAB.get(t, 'stage I to II or III to IV'); rows.append(dict(set=s, task=t, cohort=COH[c][0], source=COH[c][1], family={'extent': 'extent', 'type': 'type', 'grade': 'grade', 'receptor': 'receptor', 'methclass': 'methylation class'}[f], label=lab, patients=v['n'], classes=', '.join(f'{NICE.get(k, k)} ({x})' for k, x in n.items()),
                                       omics='expression, methylation' + (', miRNA' if c in MIR else ''), f1_expression=v['f1_mrna'], f1_all=v['f1_all'], skill_expression=v['f1_mrna'] - 1 / v['K'], skill_all=v['f1_all'] - 1 / v['K'], bacc_expression=v['bacc_mrna'], bacc_all=v['bacc_all'], auroc_expression=v['auc_mrna'], auroc_all=v['auc_all']))
A = pd.read_csv(D / 'labels.tsv', sep='\t', dtype=str); P = int((A[['main_type', 'main_grade', 'main_extent']] == '1').any(axis=1).sum()); (D / 'patients_v231.json').write_text(json.dumps(dict(main_patients=P)) + '\n'); print('main patients', P)
d = pd.DataFrame(rows); d.to_csv(D / 'task_table_v231.csv', index=False); print(d.groupby('set').size().to_dict()); print(d[['task', 'cohort', 'label', 'patients', 'classes', 'omics']].to_string())
