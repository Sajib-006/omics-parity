#!/usr/bin/env python3
"""v231 scoring (docs/PLAN_v231_clinical_test.md, addendum 1). Two modes.
rules: planted and shuffled labels only, decides K1, K2, K3 and writes docs/v231/stop_rules.json.
real:  the single scoring run on real labels. It refuses to start unless every stop rule passed, every file is there, and no real score exists yet.
Usage from the project root: python score_v231.py rules|real"""
import json, sys, hashlib
from pathlib import Path
import numpy as np
from scipy import stats
from sklearn.metrics import f1_score, balanced_accuracy_score, roc_auc_score
ROOT = Path(__file__).resolve().parents[2]; ART = ROOT / 'artifacts/v231'; DOC = ROOT / 'docs/v231'; TK = ROOT / 'data/v231/tasks'
ALL = ['late_equal', 'enet_concat', 'xgboost', 'l2_concat']; MR = ['le_mrna', 'enet_mrna', 'xgb_mrna', 'l2_mrna']; BAR = 0.85; DELTA = float(np.log(1 / 0.95)); REPS = {'real': 5, 'planted': 2, 'shuffle': 1}


def pieces(y, clusters):
    """Centred cluster sums and leverage factors of the CR2 variance of a mean."""
    y = np.asarray(y, float); c = np.asarray(clusters); G = np.unique(c); N = len(y); r = y - y.mean()
    return np.array([r[c == g].sum() for g in G]), np.array([1 - (c == g).sum() / N for g in G]), N, len(G) - 1


def cr2(y, c): s, h, N, df = pieces(y, c); return float(np.mean(y)), float(np.sqrt((s ** 2 / h).sum()) / N), df


def skill_test(sm, sa, c, bar=BAR):
    """One-sided test of mean(sm - bar * sa) > 0, and the 90% interval of the skill ratio from the same test turned around: all R with |mean(sm - R sa)| <= q se(R)."""
    sm, sa = np.asarray(sm, float), np.asarray(sa, float); mu, se, df = cr2(sm - bar * sa, c); q = stats.t.ppf(.95, df); p = float(stats.t.sf(mu / se, df))
    x, h, N, _ = pieces(sm, c); y = pieces(sa, c)[0]; k = q * q / N ** 2; mx, my = sm.mean(), sa.mean()
    a = my ** 2 - k * (y ** 2 / h).sum(); b = -2 * (mx * my - k * (x * y / h).sum()); d = mx ** 2 - k * (x ** 2 / h).sum(); D = b * b - 4 * a * d   # a R^2 + b R + d <= 0
    ci = [float((-b - np.sqrt(D)) / (2 * a)), float((-b + np.sqrt(D)) / (2 * a))] if a > 0 and D >= 0 and my > 0 else [None, None]
    return dict(ratio=float(mx / my), ci90=ci, p_guard=p, bar=bar, guard_pass=bool(p < .05), skill_mrna=float(mx), skill_all=float(my), df=df, n_tasks=len(sm), n_cohorts=df + 1)


def tost(fm, fa, c):
    mu, se, df = cr2(np.log(np.asarray(fm) / np.asarray(fa)), c); q = stats.t.ppf(.95, df); p = max(stats.t.sf((mu + DELTA) / se, df), stats.t.cdf((mu - DELTA) / se, df))
    return dict(ratio=float(np.exp(mu)), ci90=[float(np.exp(mu - q * se)), float(np.exp(mu + q * se))], p=float(p), tost_pass=bool(p < .05), df=df)


def truth(kind, task): z = np.load(TK / kind / f'{task}.npz', allow_pickle=True); return z['y'].astype(str)


def missing(kind, tasks): return [f'{kind}/{t}/{r}_r{i}_f{f}' for t in tasks for r in ALL + MR for i in range(REPS[kind]) for f in range(5) if not (ART / kind / t / f'{r}_r{i}_f{f}.npz').exists()]


def task_scores(kind, task):
    """Macro-F1, balanced accuracy and AUROC (one against the rest) on the pooled out-of-fold calls of each repeat, then the mean over repeats, for each row."""
    y = truth(kind, task); lab = np.unique(y); K = len(lab); out = {'K': K, 'n': len(y)}
    for r in ALL + MR:
        v = []
        for i in range(REPS[kind]):
            P = np.full((len(y), K), np.nan)
            for f in range(5):
                z = np.load(ART / kind / task / f'{r}_r{i}_f{f}.npz', allow_pickle=True); assert (z['classes'].astype(str) == lab).all(); assert np.isnan(P[z['idx'], 0]).all(); P[z['idx']] = z['proba']
            assert np.isfinite(P).all(), (task, r, i); call = lab[P.argmax(1)]
            v.append((f1_score(y, call, average='macro', labels=lab), balanced_accuracy_score(y, call), np.mean([roc_auc_score(y == l, P[:, j]) for j, l in enumerate(lab)])))
        out[r] = [float(q) for q in np.mean(v, 0)]
    for s, R in (('pick_mrna', MR), ('pick_all', ALL)):   # tuned pick: in each outer fold the row with the best inner score (first row on a tie)
        v = []
        for i in range(REPS[kind]):
            P = np.full((len(y), K), np.nan)
            for f in range(5): Z = [np.load(ART / kind / task / f'{r}_r{i}_f{f}.npz', allow_pickle=True) for r in R]; z = Z[int(np.argmax([float(q['inner']) for q in Z]))]; P[z['idx']] = z['proba']
            v.append(f1_score(y, lab[P.argmax(1)], average='macro', labels=lab))
        out[s] = [float(np.mean(v))]
    for s, R in (('mrna', MR), ('all', ALL)): out['f1_' + s], out['bacc_' + s], out['auc_' + s] = [float(np.mean([out[r][k] for r in R])) for k in range(3)]
    return out


def table(kind, tasks): return {t: dict(task_scores(kind, t), cohort=t.split('__')[0], family=t.split('__')[1]) for t in tasks}


def read(S, tasks=None, m='f1_mrna', a='f1_all', rows=None):
    T = [t for t in S if tasks is None or t in tasks]; c = [S[t]['cohort'] for t in T]; g = lambda k: np.array([S[t][k][0] if isinstance(S[t][k], list) else S[t][k] for t in T]); fm, fa = (g(m), g(a)) if rows is None else (g(rows[0]), g(rows[1]))
    ch = np.array([.5 if m.startswith('auc') else 1 / S[t]['K'] for t in T]); return dict(skill=skill_test(fm - ch, fa - ch, c), tost=tost(fm, fa, c))


def verdict(r):
    s, t = r['skill'], r['tost']; hi = s['ci90'][1]
    if (s['skill_mrna'] + s['skill_all']) / 2 < 0.10: return 'labels too weak to compare'
    if s['guard_pass']: return 'equivalent' + (', strong tier' if s['ci90'][0] >= .90 else '') if t['tost_pass'] else 'expression keeps at least 0.85 of the skill, 5% margin not shown'
    return 'fusion ahead' if hi is not None and hi < 1 else 'not settled'


def holm(p):
    k = sorted(p, key=p.get); out = {}; m = 0
    for i, x in enumerate(k): m = max(m, min(1, p[x] * (len(k) - i))); out[x] = m
    return out


def main_tasks(): return sorted(json.loads((DOC / 'tasks_v231.json').read_text())['main_tasks'])   # the secondary TARGET-NBL stage task is not in this list


def rules():
    T = main_tasks(); coh = sorted({t.split('__')[0] for t in T}); src = {'ucsf_mening': 'UCSF', 'target_aml': 'TARGET', 'target_wt': 'TARGET', 'target_nbl': 'TARGET'}; n = {t: np.unique(truth('real', t), return_counts=True)[1] for t in T}
    K0 = dict(tasks=len(T), cohorts=len(coh), sources=len({src.get(c, c) for c in coh}), min_n=int(min(v.sum() for v in n.values())), min_class=int(min(v.min() for v in n.values()))); K0['pass'] = bool(K0['tasks'] >= 18 and K0['cohorts'] >= 8 and K0['sources'] >= 4 and K0['min_n'] >= 100 and K0['min_class'] >= 20)
    k1 = [f'{c}__{k}' for c in coh for k in ('u000_dense', 'u000_sparse')]; k2 = [f'{c}__u1000_dense' for c in coh]; k2h = [f'{c}__u500_dense' for c in coh]; miss = missing('planted', k1 + k2 + k2h) + missing('shuffle', T)
    if miss: sys.exit(f'{len(miss)} files missing, first {miss[:3]}')
    S1, S2, S2h, S3 = table('planted', k1), table('planted', k2), table('planted', k2h), table('shuffle', T)
    d = np.array([S1[t]['f1_mrna'] - S1[t]['f1_all'] for t in k1]); nn = np.array([S1[t]['n'] for t in k1]); sd = float(np.sqrt(np.mean((d - d.mean()) ** 2 * nn / 120)))
    r2, r2h = read(S2), read(S2h); m3 = {s: float(np.mean([S3[t]['f1_' + s] - 1 / S3[t]['K'] for t in T])) for s in ('mrna', 'all')}; ck = json.loads((ART / 'check.json').read_text()); lim = 0.01
    out = dict(K0=K0, K1=dict(sd_at_120=sd, limit=.036, mean_gap=float(d.mean()), **{'pass': bool(sd <= .036)}), K2=dict(r2['skill'], **{'pass': bool(r2['skill']['ci90'][1] is not None and r2['skill']['ci90'][1] < BAR)}), K2_u500_described=r2h['skill'],
               K3=dict(shuffled_skill=m3, refit=ck, **{'pass': bool(max(abs(v) for v in m3.values()) <= .05 and all(abs(ck[k]) <= lim for k in ('tcga_enet_concat_f1_diff', 'tcga_xgboost_f1_diff')))}), planted=dict(S1, **S2, **S2h), shuffled=S3)
    out['all_pass'] = all(out[k]['pass'] for k in ('K0', 'K1', 'K2', 'K3')); (DOC / 'stop_rules.json').write_text(json.dumps(out, indent=1)); print(json.dumps({k: v for k, v in out.items() if k not in ('planted', 'shuffled')}, indent=1))


def real():
    f = DOC / 'scores_v231.json'
    if f.exists(): sys.exit('real labels were already scored; this script scores once')
    if not json.loads((DOC / 'stop_rules.json').read_text())['all_pass']: sys.exit('a stop rule failed; no real label is scored')
    T = main_tasks(); miss = missing('real', T)
    if miss: sys.exit(f'{len(miss)} files missing, first {miss[:3]}')
    S = table('real', T); main = read(S); main['verdict'] = verdict(main); sec = {}
    for k, (a, b) in {'l2_vs_late': ('le_mrna', 'late_equal'), 'enet': ('enet_mrna', 'enet_concat'), 'xgb': ('xgb_mrna', 'xgboost'), 'l2_joined': ('l2_mrna', 'l2_concat'), 'tuned_pick': ('pick_mrna', 'pick_all')}.items(): sec[k] = read(S, rows=(a, b))
    for fam in ('type', 'grade', 'extent'): sec['family_' + fam] = read(S, [t for t in T if S[t]['family'] == fam])
    for m in ('bacc', 'auc'): sec[m] = read(S, m=f'{m}_mrna', a=f'{m}_all')
    main['note'] = 'equivalent on average over learners, but the tuned pick favored fusion' if main['verdict'].startswith('equivalent') and sec['tuned_pick']['skill']['ratio'] < BAR else ''
    loo = {c: read(S, [t for t in T if S[t]['cohort'] != c]) for c in sorted({S[t]['cohort'] for t in T})}
    f.write_text(json.dumps(dict(main=main, secondary=sec, leave_one_cohort_out=loo, without_aml=loo.get('target_aml'), tasks=S, script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()), indent=1)); print(json.dumps(main, indent=1))
    for k, v in sec.items(): print(k, round(v['skill']['ratio'], 3), v['skill']['ci90'], 'guard p', round(v['skill']['p_guard'], 4), '| F1 ratio', round(v['tost']['ratio'], 4), v['tost']['ci90'], 'p', round(v['tost']['p'], 4), '(no Holm yet)')
    for t in T: print(t, S[t]['n'], S[t]['K'], round(S[t]['f1_mrna'], 3), round(S[t]['f1_all'], 3))


if __name__ == '__main__': {'rules': rules, 'real': real}[sys.argv[1]]()
