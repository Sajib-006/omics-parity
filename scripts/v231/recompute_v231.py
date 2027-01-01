#!/usr/bin/env python3
"""v231: second, separate computation of the main reading. Shares no code with score_v231.py: F1 from raw counts, CR2 from the full matrix form, interval by root search.
planted: K2 labels (u = 1), compared with docs/v231/stop_rules.json. real: refuses until docs/v231/scores_v231.json exists, then compares with it."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.linalg import fractional_matrix_power
from scipy.optimize import brentq
from scipy.stats import t as tdist
R = Path(__file__).resolve().parents[2]; mode = sys.argv[1]
if mode == 'real' and not (R / 'docs/v231/scores_v231.json').exists(): sys.exit('the single scoring run comes first')
FUS, EXP = ('late_equal', 'enet_concat', 'xgboost', 'l2_concat'), ('le_mrna', 'enet_mrna', 'xgb_mrna', 'l2_mrna')
tj = json.loads((R / 'docs/v231/tasks_v231.json').read_text())['main_tasks']
tasks = list(tj) if mode == 'real' else sorted({t.split('__')[0] + '__u1000_dense' for t in tj}); reps = 5 if mode == 'real' else 2


def macro_f1(y, p, K):
    C = np.zeros((K, K)); np.add.at(C, (y, p), 1); tp = np.diag(C); return float(np.mean(2 * tp / np.maximum(C.sum(0) + C.sum(1), 1)))


def score(task, row):
    y0 = np.load(R / f'data/v231/tasks/{mode}/{task}.npz', allow_pickle=True)['y'].astype(str); lab, y = np.unique(y0, return_inverse=True); out = []
    for r in range(reps):
        call = np.full(len(y), -1)
        for f in range(5):
            z = np.load(R / f'artifacts/v231/{mode}/{task}/{row}_r{r}_f{f}.npz', allow_pickle=True); assert list(z['classes'].astype(str)) == list(lab) and (call[z['idx']] == -1).all(); call[z['idx']] = np.argmax(z['proba'], 1)
        assert (call >= 0).all(); out.append(macro_f1(y, call, len(lab)))
    return np.mean(out), 1 / len(lab)


def mean_se(v, g):
    n = len(v); X = np.ones((n, 1)); H = X @ X.T / n; e = v - v.mean(); meat = 0.
    for k in sorted(set(g)):
        i = np.flatnonzero(g == k); A = np.real(fractional_matrix_power(np.eye(len(i)) - H[np.ix_(i, i)], -.5)); meat += (np.ones(len(i)) @ A @ e[i]) ** 2
    return v.mean(), np.sqrt(meat) / n, len(set(g)) - 1


g = np.array([t.split('__')[0] for t in tasks]); fm, fa, ch = [], [], []
for t in tasks: m = [score(t, r) for r in EXP]; a = [score(t, r) for r in FUS]; fm.append(np.mean([x[0] for x in m])); fa.append(np.mean([x[0] for x in a])); ch.append(m[0][1])
fm, fa, ch = map(np.array, (fm, fa, ch)); sm, sa = fm - ch, fa - ch
def T(b): m, s, d = mean_se(sm - b * sa, g); return m / s, d
t0, df = T(.85); q = tdist.ppf(.95, df); mid = sm.mean() / sa.mean()
def edge(sign):
    x = mid
    while (T(x)[0] * -sign) < q and abs(x - mid) < 20: x += sign * .01
    return brentq(lambda b: T(b)[0] * -sign - q, mid, x)
lo, hi = edge(-1), edge(1); m, s, _ = mean_se(np.log(fm / fa), g); D = -np.log(.95)
new = dict(ratio=mid, lo=lo, hi=hi, p_guard=tdist.sf(t0, df), skill_mrna=sm.mean(), skill_all=sa.mean())
if mode == 'real':
    o = json.loads((R / 'docs/v231/scores_v231.json').read_text())['main']; new.update(f1_ratio=np.exp(m), f1_lo=np.exp(m - q * s), f1_hi=np.exp(m + q * s), p_tost=max(tdist.sf((m + D) / s, df), tdist.cdf((m - D) / s, df))); k, w = o['skill'], o['tost']
    old = dict(f1_ratio=w['ratio'], f1_lo=w['ci90'][0], f1_hi=w['ci90'][1], p_tost=w['p'])
else: k = json.loads((R / 'docs/v231/stop_rules.json').read_text())['K2']; old = {}
old.update(ratio=k['ratio'], lo=k['ci90'][0], hi=k['ci90'][1], p_guard=k['p_guard'], skill_mrna=k['skill_mrna'], skill_all=k['skill_all'])
for x in new: print(f'{x:11s} second {new[x]:.6f}  first {old[x]:.6f}  diff {new[x] - old[x]:+.1e}')
print('MATCH' if all(abs(new[x] - old[x]) < 1e-6 for x in new) else 'NO MATCH')
