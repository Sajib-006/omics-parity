"""v231 shared names, task files and fold files. File formats are fixed, the scoring code reads them."""
import os, json, hashlib
from pathlib import Path
import numpy as np
from sklearn.model_selection import RepeatedStratifiedKFold

ROOT = Path('/projects/apruden_lab/sajib_mosaic'); SEED = 2026
COHORTS = ('ucsf_mening', 'baylor_mening', 'berlin_nb', 'oslo_lung', 'lund_lung', 'target_aml', 'target_wt', 'target_nbl', 'htmcp_cesc', 'cptac_skin', 'magic_mb', 'jgog_ov', 'oslo_cervix', 'pbta')
FAMILIES = ('type', 'grade', 'extent')
REPEATS = {'real': 5, 'planted': 2, 'shuffle': 1}
SECONDARY = ('target_nbl__extent',)


def labels(root):
    import pandas as pd
    return pd.read_csv(Path(root) / 'docs/v231/labels.tsv', sep='\t', dtype=str, keep_default_na=False)


def main_tasks(lab):
    return [f'{c}__{f}' for c in COHORTS for f in FAMILIES if ((lab.cohort == c) & (lab[f'main_{f}'] == '1')).any()]


def sha(b): return hashlib.sha256(b).hexdigest()


def write_task(root, kind, task, patients, y):
    """data/v231/tasks/<kind>/<task>.npz and docs/v231/folds/<kind>/<task>.json (list of [train, test] in order repeat*5 + fold). Returns the two hashes."""
    patients = np.asarray(patients, dtype=str); y = np.asarray(y, dtype=str)
    f = Path(root) / f'data/v231/tasks/{kind}/{task}.npz'; f.parent.mkdir(parents=True, exist_ok=True); t = f.parent / f'{task}.{os.getpid()}.tmp.npz'; np.savez(t, patients=patients, y=y); os.replace(t, f)
    sp = [[a.tolist(), b.tolist()] for a, b in RepeatedStratifiedKFold(n_splits=5, n_repeats=REPEATS[kind], random_state=SEED).split(np.zeros(len(y)), y)]
    g = Path(root) / f'docs/v231/folds/{kind}/{task}.json'; g.parent.mkdir(parents=True, exist_ok=True); s = json.dumps(sp); t = g.parent / f'{task}.{os.getpid()}.tmp'; t.write_text(s); os.replace(t, g)
    return {'n': int(len(y)), 'sha256_task': sha(('\n'.join(patients) + '\n\n' + '\n'.join(y)).encode()), 'sha256_folds': sha(s.encode())}
