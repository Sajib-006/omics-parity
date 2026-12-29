#!/usr/bin/env python3
"""Old and corrected mean macro-F1 of the deep rows that were rerun after the scaling fix (docs/FREEZE_v208_ADDENDUM2_scaling_fix.md).
usage: export_scaling_fix.py OLD_DEEP_DIR NEW_DEEP_DIR. Writes paper/numbers/scaling_fix.csv. An old fold counts as non-finite when its stored test
probabilities are not finite, or when its rows were replaced by the training class frequencies (column nan_rows)."""
from pathlib import Path
import sys, numpy as np, pandas as pd
OLD, NEW = Path(sys.argv[1]), Path(sys.argv[2]); out = []
def pf(p): return pd.read_csv(p).filter(like='p_').to_numpy(float)
for m, ts in dict(mmdynamics=None, mogonet=['kipan', 'lgg']).items():
    for d in sorted(p for p in (NEW / m).iterdir() if p.is_dir() and p.name not in ('brca', 'rosmap')):
        if ts and d.name not in ts: continue
        n = pd.read_csv(d / 'folds.csv').set_index('fold').sort_index(); o = pd.read_csv(OLD / m / d.name / 'folds.csv').set_index('fold').sort_index(); assert list(n.index) == list(o.index), d
        bad = o['nan_rows'].fillna(0).gt(0) if 'nan_rows' in o else pd.Series(False, index=o.index)
        for k in o.index: bad[k] = bad[k] or not np.isfinite(pf(OLD / m / d.name / f'pred_fold{k}.csv')).all(); assert np.isfinite(pf(d / f'pred_fold{k}.csv')).all(), (d, k)
        out.append(dict(task=d.name, method=m, folds=len(n), nonfinite_folds_before=int(bad.sum()), f1_before=o.f1_macro.mean(), f1_corrected=n.f1_macro.mean()))
pd.DataFrame(out).to_csv(Path(__file__).resolve().parents[1] / 'numbers/scaling_fix.csv', index=False); print(pd.DataFrame(out).round(4).to_string())
