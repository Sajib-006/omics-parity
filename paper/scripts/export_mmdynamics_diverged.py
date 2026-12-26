#!/usr/bin/env python3
"""Counts the folds in which MMDynamics diverged (non-finite test probabilities, or rows replaced by the training class
frequencies and logged in nan_rows) and scores the other folds. Reads artifacts/bench_v193/deep/mmdynamics of the folder given
as the first argument (default: this repository). Writes paper/numbers/mmdynamics_diverged.csv."""
from pathlib import Path
import sys, numpy as np, pandas as pd
P = Path(__file__).resolve().parents[1]; R = Path(sys.argv[1]) if len(sys.argv) > 1 else P.parent; out = []
for d in sorted((R / 'artifacts/bench_v193/deep/mmdynamics').iterdir()):
    f = pd.read_csv(d / 'folds.csv').set_index('fold'); bad = f['nan_rows'].fillna(0).gt(0) if 'nan_rows' in f else pd.Series(False, index=f.index)
    for p in d.glob('pred_fold*.csv'):
        q = pd.read_csv(p); k = int(p.stem.replace('pred_fold', '')); bad[k] = bad[k] or not np.isfinite(q[[c for c in q if c.startswith('p_')]].to_numpy(float)).all()
    if bad.any(): out.append(dict(task=d.name, folds=len(f), diverged=int(bad.sum()), f1_all=f.f1_macro.mean(), f1_finite=f.f1_macro[~bad].mean(), f1_diverged=f.f1_macro[bad].mean()))
pd.DataFrame(out).to_csv(P / 'numbers/mmdynamics_diverged.csv', index=False); print(pd.DataFrame(out).round(3).to_string())
