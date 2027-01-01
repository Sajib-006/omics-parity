#!/usr/bin/env python3
"""v231 secondary sets: task files and folds from docs/v231/labels_sec.tsv, in the format of the main tasks. No feature value is read.
Checks: class counts against docs/counts_v231/counts_v231.json, no repeated patient, every class in every training fold, 100 patients and 20 per class.
Usage at the project root: python tasks_sec_v231.py COUNTS.json  ->  data/v231/tasks/real/, docs/v231/folds/real/, docs/v231/tasks_sec_v231.json"""
import sys, json, collections
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import common_v231 as C

root = C.ROOT; DOC = root / 'docs/v231'
lab = pd.read_csv(DOC / 'labels_sec.tsv', sep='\t', dtype=str, keep_default_na=False)
exp = {(t['cohort'], t['family']): t['classes'] for t in json.load(open(sys.argv[1]))}
cbtn = 'pbta_pa' if (lab.cohort == 'pbta_pa').any() else 'pbta'
CPT = ['cptac_kidney', 'cptac_uterus', 'cptac_stomach', 'cptac_pancreas', 'cptac_bronchus_adeno', 'cptac_bronchus_squam']
TASKS = [(f'{c}__extent', c, 'extent') for c in CPT] + [(f'metabric__{f}', 'metabric', f) for f in ('grade', 'extent', 'type', 'receptor')] + [(f'{cbtn}__methclass', cbtn, 'methclass')]
exp_pa = {'PA_INF': 90, 'PA_MID': 20}
rep = {'tasks': [], 'described_only': ['metabric__receptor', f'{cbtn}__methclass'], 'dropped': [], 'labels_sha256': C.sha((DOC / 'labels_sec.tsv').read_bytes()), 'real': {}}
for t, c, fam in TASKS:
    g = lab[(lab.cohort == c) & (lab[fam] != '')]; y = g[fam].to_numpy(str); got = dict(collections.Counter(y))
    e = exp_pa if fam == 'methclass' else exp[c, fam]
    assert g.patient.is_unique, t
    with np.load(root / f'data/v231/{c}.npz') as z: have = set(z['patients'])
    assert set(g.patient) <= have, f'{t}: a labeled patient is not in the cohort file'
    print(t, 'n', len(y), got, 'expected', e, 'same' if got == e else 'DIFFERENT', flush=True)
    if len(y) < 100 or min(got.values()) < 20: rep['dropped'].append(t); print(t, 'DROPPED'); continue
    if (root / f'data/v231/tasks/real/{t}.npz').exists(): raise SystemExit(f'{t}: task file is there already')
    h = C.write_task(root, 'real', t, g.patient, y)
    folds = json.loads((DOC / f'folds/real/{t}.json').read_text()); assert len(folds) == 25
    assert all(set(y[tr]) == set(y) for tr, _ in folds), f'{t}: a training fold lacks a class'
    rep['tasks'].append(t); rep['real'][t] = dict(h, classes=got, expected=e, same_as_expected=got == e, cohort_file=f'data/v231/{c}.npz')
(DOC / 'tasks_sec_v231.json').write_text(json.dumps(rep, indent=1)); print(len(rep['tasks']), 'task files, dropped', rep['dropped'])
