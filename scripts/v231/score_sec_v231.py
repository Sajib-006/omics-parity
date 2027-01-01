#!/usr/bin/env python3
"""v231 scoring of the remaining secondary readings (docs/PLAN_v231_addendum3.md) and the one Holm correction. Uses the frozen functions of score_v231.py.
Usage from the project root: python score_sec_v231.py test   (planted labels only, checks the bootstrap)
                             python score_sec_v231.py real   (once; writes docs/v231/scores_sec_v231.json)"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); import score_v231 as S
B, SEED, GATE = 5000, 231, 0.10; EM = S.ROOT / 'artifacts/v231_em'; CPT = ['cptac_kidney', 'cptac_uterus', 'cptac_stomach', 'cptac_pancreas', 'cptac_bronchus_adeno', 'cptac_bronchus_squam']


def calls(kind, task):
    """Patients, true class index and the out-of-fold call of every row and repeat (rows: 4 expression then 4 all omics)."""
    z = np.load(S.TK / kind / f'{task}.npz', allow_pickle=True); lab, y = np.unique(z['y'].astype(str), return_inverse=True); R = S.REPS[kind]; C = np.full((8, R, len(y)), -1, dtype=np.int16)
    for a, r in enumerate(S.MR + S.ALL):
        for i in range(R):
            for f in range(5): q = np.load(S.ART / kind / task / f'{r}_r{i}_f{f}.npz', allow_pickle=True); C[a, i, q['idx']] = q['proba'].argmax(1)
    assert (C >= 0).all(); return z['patients'].astype(str), y, len(lab), C


def f1w(y, K, C, w):
    """Macro-F1 of each side with patient weights w: mean over repeats, then over the four learners."""
    ok = C == y; s = 0
    for k in range(K): t = y == k; s = s + 2 * (w * t * ok).sum(-1) / ((w * t).sum() + (w * (C == k)).sum(-1))
    m = (s / K).mean(1); return m[:4].mean(), m[4:].mean()


def boot(kind, tasks):
    """Guard and 5% test for tasks of one cohort: patients drawn within the joint label, out-of-fold calls held fixed."""
    D = [calls(kind, t) for t in tasks]; P = sorted(set().union(*[d[0] for d in D])); pos = {p: i for i, p in enumerate(P)}; key = np.full((len(P), len(D)), -1)
    for j, d in enumerate(D): key[[pos[p] for p in d[0]], j] = d[1]
    G = np.unique(key, axis=0, return_inverse=True)[1].ravel(); ix = [np.array([pos[p] for p in d[0]]) for d in D]; rg = np.random.default_rng(SEED)
    def stat(w): F = np.array([f1w(d[1], d[2], d[3], w[i]) for d, i in zip(D, ix)]); ch = np.array([1 / d[2] for d in D]); return (F[:, 0] - ch).mean(), (F[:, 1] - ch).mean(), np.log(F[:, 0] / F[:, 1]).mean()
    m, a, l = stat(np.ones(len(P))); X = []
    for _ in range(B):
        w = np.zeros(len(P))
        for g in range(G.max() + 1): i = np.flatnonzero(G == g); w[i] = rg.multinomial(len(i), np.full(len(i), 1 / len(i)))
        X.append(stat(w))
    X = np.array(X); one = lambda bad: float((1 + bad.sum()) / (B + 1)); pg = one(X[:, 0] - S.BAR * X[:, 1] <= 0); pt = max(one(X[:, 2] <= -S.DELTA), one(X[:, 2] >= S.DELTA)); q = lambda v: [float(np.quantile(v, .05)), float(np.quantile(v, .95))]
    rt = np.where(X[:, 1] > 0, X[:, 0] / np.where(X[:, 1] > 0, X[:, 1], 1), np.nan); ci = q(rt) if np.isfinite(rt).all() else [None, None]
    return dict(skill=dict(ratio=float(m / a), ci90=ci, p_guard=pg, guard_pass=pg < .05, skill_mrna=float(m), skill_all=float(a), n_tasks=len(tasks), n_cohorts=1), tost=dict(ratio=float(np.exp(l)), ci90=[float(np.exp(v)) for v in q(X[:, 2])], p=pt, tost_pass=pt < .05), method='patient bootstrap')


def real():
    out = S.DOC / 'scores_sec_v231.json'
    if out.exists(): sys.exit('already scored; this script scores once')
    main = json.loads((S.DOC / 'scores_v231.json').read_text()); T = main['tasks']; MB = ['metabric__grade', 'metabric__extent', 'metabric__type']; CP = [c + '__extent' for c in CPT]; NB = ['target_nbl__extent']; DE = ['metabric__receptor', 'pbta__methclass']
    if not (S.TK / 'real/pbta__methclass.npz').exists(): DE[1] = 'pbta_pa__methclass'
    dropped = json.loads((S.DOC / 'tasks_sec_v231.json').read_text()).get('dropped', []); CP = [t for t in CP if t not in dropped]; DE = [t for t in DE if t not in dropped]
    em = [t for t in S.main_tasks() if (EM / 'real' / t).exists()]; assert len(em) == 8, em
    miss = S.missing('real', NB + MB + CP + DE) + [f'{t}/{r}_r{i}_f{f}' for t in em for r in S.ALL for i in range(5) for f in range(5) if not (EM / 'real' / t / f'{r}_r{i}_f{f}.npz').exists()]
    if miss: sys.exit(f'{len(miss)} files missing, first {miss[:3]}')
    N = S.table('real', NB + MB + CP + DE); keep = S.ART; S.ART = EM_VIEW(em); E = dict(T, **{t: dict(S.task_scores('real', t), cohort=T[t]['cohort'], family=T[t]['family']) for t in em}); S.ART = keep
    for t in em: assert abs(E[t]['f1_mrna'] - T[t]['f1_mrna']) < 1e-12, t
    R = {k: v for k, v in main['secondary'].items()}; pool = dict(T, **{t: N[t] for t in NB + MB + CP}); R['expr_meth_only'] = S.read(E); R['cptac_stage'] = S.read(N, CP); R['all_pooled'] = S.read(pool); R['metabric'] = boot('real', MB); R['nbl_stage'] = boot('real', NB); assert len(R) == 15, list(R)
    p = {k: max(v['skill']['p_guard'], v['tost']['p']) for k, v in R.items()}; h = S.holm(p)
    for k, v in R.items(): weak = (v['skill']['skill_mrna'] + v['skill']['skill_all']) / 2 < GATE; v.update(p_both=p[k], p_holm=h[k], weak=bool(weak), verdict='labels too weak to compare' if weak else 'equivalent' if h[k] < .05 else 'not shown')
    out.write_text(json.dumps(dict(readings=R, tasks=N, em_tasks={t: E[t] for t in em}, described={t: N[t] for t in DE}, pooled_n=[len(pool), len({pool[t]['cohort'] for t in pool})]), indent=1))
    for k, v in R.items(): s, t = v['skill'], v['tost']; print(f"{k:16s} skill {s['skill_mrna']:.3f} / {s['skill_all']:.3f} ratio {s['ratio']:.3f} {np.round(np.array(s['ci90'], float), 3)} | F1 {t['ratio']:.4f} {np.round(t['ci90'], 4)} | Holm {v['p_holm']:.4f} | {v['verdict']}")
    for t in N: print(t, N[t]['n'], N[t]['K'], round(N[t]['f1_mrna'], 3), round(N[t]['f1_all'], 3), 'auc', round(N[t]['auc_mrna'], 3), round(N[t]['auc_all'], 3))


class EM_VIEW:
    """Path view: all-omic rows come from the expression plus methylation fits, expression rows from the main fits."""
    def __init__(s, em, parts=()): s.em, s.parts = em, parts
    def __truediv__(s, x):
        p = s.parts + (x,)
        if len(p) < 3: return EM_VIEW(s.em, p)
        return (EM if any(x.startswith(r + '_r') for r in S.ALL) else S.ROOT / 'artifacts/v231') / p[0] / p[1] / p[2]


def test():
    c = [f'{x}__u000_dense' for x in ('magic_mb',)]; r = boot('planted', c); t = S.task_scores('planted', c[0]); print('point values equal the frozen scorer', abs(r['skill']['skill_mrna'] - t['f1_mrna'] + 1 / t['K']) < 1e-9, abs(r['skill']['skill_all'] - t['f1_all'] + 1 / t['K']) < 1e-9); print(json.dumps(r))
    r = boot('planted', ['jgog_ov__u1000_dense']); print('methylation-only labels, guard must fail', r['skill']['guard_pass'], r['skill'])
    r = boot('planted', ['pbta__u000_dense', 'pbta__u000_sparse']); print('two tasks share patients', r['skill'])


if __name__ == '__main__': {'test': test, 'real': real}[sys.argv[1]]()
