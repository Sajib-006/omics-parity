#!/usr/bin/env python3
"""v231 fits: eight rows, probabilities only. No score is computed here for reporting, and none is printed. The inner tuning score of each row is
saved in its file, never printed, and read only by the single scoring run (addendum 2: the tuned pick needs it).
Usage: python3 fit_v231.py --kind real|planted|shuffle --tasks NAME ... [--device cuda] [--max-folds N] [--out DIR]
Rows: late_equal, enet_concat, xgboost, l2_concat (all omics); le_mrna, enet_mrna, xgb_mrna, l2_mrna (expression only). Finished files are skipped."""
import sys, os, json, time, argparse, platform, warnings
from pathlib import Path
import numpy as np
from sklearn.model_selection import RandomizedSearchCV, StratifiedKFold
from sklearn.preprocessing import LabelEncoder
warnings.filterwarnings('ignore'); os.environ['PYTHONWARNINGS'] = 'ignore'
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import bench_data_v193 as BD, run_simple_baselines_v193 as S, common_v231 as C

OMICS = ('mrna', 'meth', 'mirna')
# row -> (learner, expression only)
ROWS = {'late_equal': ('late_equal', False), 'enet_concat': ('enet_concat', False), 'xgboost': ('xgboost', False), 'l2_concat': ('l2_concat', False),
        'le_mrna': ('late_equal', True), 'enet_mrna': ('enet_concat', True), 'xgb_mrna': ('xgboost', True), 'l2_mrna': ('l2_concat', True)}


def fit_row(row, pf, y, tr, te, ncls, device, k):
    """One row on one outer fold. pf: prefiltered blocks. Returns (probabilities on te, inner score of the picked setting)."""
    learner, expr = ROWS[row]; use = {'mrna': pf['mrna']} if expr else pf
    widths = {o: v.shape[1] for o, v in use.items()}; X = np.hstack([use[o] for o in widths]); inner = StratifiedKFold(3, shuffle=True, random_state=C.SEED + k)
    if learner == 'late_equal':
        p, s = S.per_omic_stack(X, y, tr, te, widths, ncls, inner)['late_equal']; return p, float(s)
    pipe, space = S.spaces(widths, ncls, device)[learner]
    rs = RandomizedSearchCV(pipe, space, n_iter=S.NITER, cv=inner, scoring='f1_macro', random_state=C.SEED, n_jobs=6 if learner != 'xgboost' else 3, error_score=0)
    rs.fit(X[tr], y[tr]); return rs.predict_proba(X[te]), float(rs.best_score_)


def save(f, **k):
    f.parent.mkdir(parents=True, exist_ok=True); t = f.parent / f'{f.stem}.{platform.node()}.{os.getpid()}.tmp.npz'; np.savez(t, **k); os.replace(t, f)


def load(root, kind, task):
    z = np.load(root / f'data/v231/tasks/{kind}/{task}.npz'); patients, ystr = z['patients'], z['y']
    d = np.load(root / f'data/v231/{task.split("__")[0]}.npz'); pos = {p: i for i, p in enumerate(d['patients'])}
    assert len(pos) == len(d['patients']) and len(set(patients)) == len(patients), 'repeated patient'; rows = np.array([pos[p] for p in patients])
    blocks = {o: d[f'{o}_X'][rows] for o in OMICS if f'{o}_X' in d.files}
    folds = [(np.array(a), np.array(b)) for a, b in json.loads((root / f'docs/v231/folds/{kind}/{task}.json').read_text())]
    return blocks, ystr, folds


def run_task(root, kind, task, device, out=None, max_folds=None, rows=tuple(ROWS)):
    root = Path(root); od = (Path(out) if out else root / 'artifacts/v231') / kind / task
    path = lambda row, k: od / f'{row}_r{k // 5}_f{k % 5}.npz'
    n = 5 * C.REPEATS[kind]; todo_all = [(k, [r for r in rows if not path(r, k).exists()]) for k in range(n)][:max_folds]
    if not any(t for _, t in todo_all): print(task, 'all done', flush=True); return
    blocks, ystr, folds = load(root, kind, task); le = LabelEncoder().fit(ystr); y = le.transform(ystr); ncls = len(le.classes_); assert len(folds) == n
    for k, todo in todo_all:
        if not todo: continue
        tr, te = folds[k]; t0 = time.time(); pf = BD.prefilter(blocks, tr); times = [('prefilter', time.time() - t0)]
        for row in todo:
            if path(row, k).exists(): continue
            t = time.time(); p, inner = fit_row(row, pf, y, tr, te, ncls, device, k)
            save(path(row, k), idx=te, proba=p, classes=np.array(le.classes_, dtype=str), device=device, host=platform.node(), inner=inner); times.append((row, time.time() - t))
        print(task, 'fold', k, {a: round(b, 1) for a, b in times}, 'total', round(time.time() - t0), 's', flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--kind', required=True, choices=list(C.REPEATS)); ap.add_argument('--tasks', nargs='+', required=True); ap.add_argument('--device', default='cuda')
    ap.add_argument('--max-folds', type=int, default=None); ap.add_argument('--out', default=None); a = ap.parse_args()
    for t in a.tasks: run_task(C.ROOT, a.kind, t, a.device, a.out, a.max_folds)
