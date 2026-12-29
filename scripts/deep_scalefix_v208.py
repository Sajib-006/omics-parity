#!/usr/bin/env python3
"""Rerun of the deep rows that use minmax() of run_deep_baselines_v193.py, with one change: a feature that is constant in the training rows is
divided by 1 and not by 1e-10 (the rule of scikit-learn's MinMaxScaler). Every other line, seed, grid, fold and setting is the original code.
Rule and reasons: docs/FREEZE_v208_ADDENDUM2_scaling_fix.md. Output goes to artifacts/bench_v193_scalefix (the old files are kept).
  python deep_scalefix_v208.py bench  --method mmdynamics --dataset NAME --max-folds 10
  python deep_scalefix_v208.py curves --task NAME --deep --folds 10 --methods mmdynamics
  python deep_scalefix_v208.py test"""
import sys, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent)); import run_deep_baselines_v193 as D
OLD = D.minmax; BIG = [0.0]


def minmax(Xtr, Xother):
    lo, mx = Xtr.min(0, keepdims=True), Xtr.max(0, keepdims=True); rng = np.where(mx == lo, np.float32(1), (mx + 1e-10) - lo).astype(Xtr.dtype)
    a, b = (Xtr - lo) / rng, [(x - lo) / rng for x in Xother]; assert np.isfinite(a).all() and all(np.isfinite(x).all() for x in b)
    BIG[0] = max([BIG[0]] + [float(np.abs(x).max()) for x in b if x.size]); return a, b


if __name__ == '__main__':
    mode = sys.argv.pop(1)
    if mode == 'test':
        r = np.random.default_rng(0); X = r.normal(5, 2, (60, 40)).astype(np.float32); a, (b,) = minmax(X[:40], [X[40:]]); c, (d,) = OLD(X[:40], [X[40:]])
        assert np.array_equal(a, c) and np.array_equal(b, d), 'must equal the old scaling when no feature is constant'
        X[:40, 3] = 7.3; X[:40, 5] = 0; X[45, 5] = 2; a, (b,) = minmax(X[:40], [X[40:]]); c, (d,) = OLD(X[:40], [X[40:]])
        assert np.isfinite(b).all() and np.abs(b).max() < 50 and (a[:, [3, 5]] == 0).all() and (not np.isfinite(d).all()) and np.nanmax(np.abs(d[np.isfinite(d)])) > 1e9; print('test passed'); sys.exit()
    D.minmax = minmax
    if mode == 'bench': D.OUT = D.ROOT / 'artifacts/bench_v193_scalefix/deep'; D.main()
    elif mode == 'curves':
        import curves_v222 as C; sys.argv += ['--out', str(D.ROOT / 'artifacts/bench_v193_scalefix/curves')]; C.main()
    print('largest scaled value', BIG[0])
