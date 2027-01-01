#!/usr/bin/env python3
"""v231 planted labels for stop rules K1 and K2 (addendum 1). Features come from data/v231/<cohort>.npz; no real label is read.
Recipe: ridge_residual (dual form, penalties 1 to 1e7), top_pcs, scale_within and draw_planted of scripts/v227_lib.py, inside each main cohort on all its patients,
with the 5,000 most variable genes and probes, scaled. Seeds 231000 + running index.
Usage: python3 planted_v231.py [COHORT ...]  (default all; docs/v231/planted_v231.json lists every cohort done so far)  ->  data/v231/tasks/planted/, docs/v231/folds/planted/, data/v231/planted_z/, docs/v231/planted/, docs/v231/planted_v231.json"""
import sys, json, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).parent; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent)); import common_v231 as C, v227_lib as L
K = 5000; LAMS = tuple(10.0 ** k for k in range(8))
# running index order: K1 (u = 0, dense then sparse, cohort by cohort), then u = 1 dense, then u = 0.5 dense
SPECS = [(c, 0.0, k) for c in C.COHORTS for k in ('dense', 'sparse')] + [(c, u, 'dense') for u in (1.0, 0.5) for c in C.COHORTS]


def name_of(c, u, kind): return f'{c}__u{int(round(u * 1000)) if u else 0:03d}_{kind}'


def top_var_cols(X, k, chunk=40000):
    v = np.full(X.shape[1], -1.0)
    for c0 in range(0, X.shape[1], chunk): v[c0:c0 + chunk] = np.nan_to_num(np.nanvar(np.asarray(X[:, c0:c0 + chunk], np.float64), 0), nan=-1)
    return np.sort(np.argsort(-v, kind='stable')[:k])


def main(cohorts=C.COHORTS, root=C.ROOT):
    root = Path(root); t0 = time.time(); (root / 'docs/v231/planted').mkdir(parents=True, exist_ok=True); (root / 'data/v231/planted_z').mkdir(parents=True, exist_ok=True)
    for c in cohorts:
        z = np.load(root / f'data/v231/{c}.npz'); patients = z['patients']; g = np.zeros(len(patients), int); M, Z, labs = {}, {}, []
        for o in ('mrna', 'meth'):
            X = z[f'{o}_X']; M[o] = L.scale_within(X[:, top_var_cols(X, K)], g)
        R, r2, lam = L.ridge_residual(M['mrna'], M['meth'], lams=LAMS, dual=True); PM, PR = L.top_pcs(M['mrna'], 10), L.top_pcs(R, 10)
        info = {'n': int(len(patients)), 'genes': int(M['mrna'].shape[1]), 'probes': int(M['meth'].shape[1]), 'ridge_penalty': lam, 'mean_oof_r2': float(r2.mean()), 'median_oof_r2': float(np.median(r2))}
        for i, (cc, u, kind) in enumerate(SPECS):
            if cc != c: continue
            seed = 231000 + i; y, zM, zR = L.draw_planted(PM, PR, R, g, u, kind, seed); name = name_of(c, u, kind); Z[name + '__zM'] = zM.astype(np.float32); Z[name + '__zR'] = zR.astype(np.float32)
            h = C.write_task(root, 'planted', name, patients, y.astype(str))
            labs.append(dict(h, name=name, cohort=c, u=u, kind=kind, index=i, seed=seed, share_positive=float(y.mean()), corr_zM_zR=float(np.corrcoef(zM, zR)[0, 1]), corr_y_zM=float(np.corrcoef(y, zM)[0, 1]), corr_y_zR=float(np.corrcoef(y, zR)[0, 1])))
        np.savez(root / f'data/v231/planted_z/{c}.npz', **Z); (root / f'docs/v231/planted/{c}.json').write_text(json.dumps({'cohort': info, 'labels': labs}, indent=1)); print(c, info, f'{time.time() - t0:.0f}s', flush=True)
    done = {c: json.loads((root / f'docs/v231/planted/{c}.json').read_text()) for c in C.COHORTS if (root / f'docs/v231/planted/{c}.json').exists()}
    rep = {'seed_base': 231000, 'cohorts': {c: d['cohort'] for c, d in done.items()}, 'labels': sorted((l for d in done.values() for l in d['labels']), key=lambda d: d['index'])}
    (root / 'docs/v231/planted_v231.json').write_text(json.dumps(rep, indent=1)); print(len(rep['labels']), 'planted labels on record')


if __name__ == '__main__':
    main(tuple(sys.argv[1:]) or C.COHORTS)
