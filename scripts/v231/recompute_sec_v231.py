#!/usr/bin/env python3
"""v231: second, separate computation of the secondary readings scored by score_sec_v231.py. Shares no code with it.
Pooled, CPTAC stage and expression plus methylation: same numbers expected. METABRIC and TARGET-NBL: resampling written another way with another seed, so close numbers expected. Holm redone from the stored p values."""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import fractional_matrix_power
from scipy.optimize import brentq
from scipy.stats import t as tdist
R = Path(__file__).resolve().parents[2]; A = R / 'artifacts'; J = json.loads((R / 'docs/v231/scores_sec_v231.json').read_text())['readings']
FUS, EXP = ('late_equal', 'enet_concat', 'xgboost', 'l2_concat'), ('le_mrna', 'enet_mrna', 'xgb_mrna', 'l2_mrna')
MAIN = list(json.loads((R / 'docs/v231/tasks_v231.json').read_text())['main_tasks']); EMT = sorted(p.name for p in (A / 'v231_em/real').iterdir())
CPT = [f'cptac_{x}__extent' for x in ('kidney', 'uterus', 'stomach', 'pancreas', 'bronchus_adeno', 'bronchus_squam')]; MB = [f'metabric__{x}' for x in ('grade', 'extent', 'type')]; NB = ['target_nbl__extent']


def labels(task): z = np.load(R / f'data/v231/tasks/real/{task}.npz', allow_pickle=True); lab, y = np.unique(z['y'].astype(str), return_inverse=True); return z['patients'].astype(str), lab, y


def pred(root, task, row, lab, n):
    out = []
    for r in range(5):
        c = np.full(n, -1)
        for f in range(5): z = np.load(A / root / 'real' / task / f'{row}_r{r}_f{f}.npz', allow_pickle=True); assert list(z['classes'].astype(str)) == list(lab) and (c[z['idx']] == -1).all(); c[z['idx']] = np.argmax(z['proba'], 1)
        assert (c >= 0).all(); out.append(c)
    return out


def mf1(y, p, K): C = np.bincount(y * K + p, minlength=K * K).reshape(K, K); return float(np.mean(2 * np.diag(C) / np.maximum(C.sum(0) + C.sum(1), 1)))


def side(task, rows, root='v231'): _, lab, y = labels(task); return np.mean([np.mean([mf1(y, p, len(lab)) for p in pred(root, task, r, lab, len(y))]) for r in rows])


def mean_se(v, g):
    n = len(v); H = np.ones((n, n)) / n; e = v - v.mean(); meat = 0.
    for k in sorted(set(g)): i = np.flatnonzero(g == k); meat += (np.ones(len(i)) @ np.real(fractional_matrix_power(np.eye(len(i)) - H[np.ix_(i, i)], -.5)) @ e[i]) ** 2
    return v.mean(), np.sqrt(meat) / n, len(set(g)) - 1


F = {t: (side(t, EXP), side(t, FUS), 1 / len(labels(t)[1])) for t in MAIN + CPT + MB + NB}; FE = {t: (F[t][0], side(t, FUS, 'v231_em') if t in EMT else F[t][1], F[t][2]) for t in MAIN}; D = -np.log(.95); ok = True


def show(name, new, tol):
    global ok; s, w = J[name]['skill'], J[name]['tost']; old = [s['skill_mrna'], s['skill_all'], s['ratio'], *s['ci90'], w['ratio'], *w['ci90'], J[name]['p_both']]
    d = max(abs(a - b) for a, b in zip(new, old)); ok &= d < tol; print(f'{name:15s} largest gap {d:.1e} (allowed {tol:g})', np.round(new, 4))


for name, T, V in (('all_pooled', MAIN + CPT + MB + NB, F), ('cptac_stage', CPT, F), ('expr_meth_only', MAIN, FE)):
    m, a, c = np.array([V[t] for t in T]).T; g = np.array([t.split('__')[0] for t in T]); sm, sa = m - c, a - c
    def tv(b): x, s, _ = mean_se(sm - b * sa, g); return x / s
    x, s, df = mean_se(np.log(m / a), g); q = tdist.ppf(.95, df); mid = sm.mean() / sa.mean(); ends = []
    for sg in (-1, 1):
        b = mid
        while -sg * tv(b) < q and abs(b - mid) < 20: b += sg * .01
        ends.append(brentq(lambda b: -sg * tv(b) - q, mid, b))
    p = max(tdist.sf(tv(.85), df), tdist.sf((x + D) / s, df), tdist.cdf((x - D) / s, df)); show(name, [sm.mean(), sa.mean(), mid, *ends, np.exp(x), np.exp(x - q * s), np.exp(x + q * s), p], 1e-6)
for name, T in (('metabric', MB), ('nbl_stage', NB)):
    L = {t: labels(t) for t in T}; P = {t: [[pred('v231', t, r, L[t][1], len(L[t][2])) for r in side_] for side_ in (EXP, FUS)] for t in T}; allp = sorted({p for t in T for p in L[t][0]}); where = {t: {p: i for i, p in enumerate(L[t][0])} for t in T}; group = {}
    for p in allp: group.setdefault(tuple(int(L[t][2][where[t][p]]) if p in where[t] else -1 for t in T), []).append(p)
    rg = np.random.default_rng(777)
    def stat(draw):
        out = []
        for t in T: i = np.array([where[t][p] for p in draw if p in where[t]]); y = L[t][2][i]; K = len(L[t][1]); out.append([np.mean([mf1(y, c[i], K) for row in s for c in row]) for s in P[t]] + [1 / K])
        m, a, c = np.array(out).T; return (m - c).mean(), (a - c).mean(), np.log(m / a).mean()
    m, a, l = stat(allp); X = np.array([stat([p for v in group.values() for p in rg.choice(v, len(v))]) for _ in range(2000)]); r = X[:, 0] / X[:, 1]; Q = lambda v: list(np.quantile(v, [.05, .95]))
    p = max(np.mean(X[:, 0] <= .85 * X[:, 1]), np.mean(X[:, 2] <= -D), np.mean(X[:, 2] >= D)); show(name, [m, a, m / a, *Q(r), np.exp(l), *np.exp(Q(X[:, 2])), p], .012)
k = sorted(J, key=lambda x: J[x]['p_both']); run = 0
for i, x in enumerate(k): run = max(run, min(1, (len(k) - i) * J[x]['p_both'])); ok &= abs(run - J[x]['p_holm']) < 1e-12
print('MATCH' if ok else 'NO MATCH')
