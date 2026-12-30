#!/usr/bin/env python3
"""v229 scorer (docs/PLAN_v229_same_learner.md). Written before any v229 row was scored. All readings are descriptive.
Refuses unless every new file exists, probabilities are finite, patient order matches the stored rows, and the stored rows give back their stored scores.
Usage: python3 score_same_learner_v229.py [--dry]   (--dry puts the stored all-omics rows in place of the new rows: pairs 2 to 4 must give ratio 1)"""
import sys, json, argparse, zipfile
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import f1_score
sys.path.insert(0, str(Path(__file__).parent))
import bench_data_v193 as BD, tasks_v220 as T20
from score_transfer_v220 import collapse_probs
from v222_common import cr2_mean, tost, CIRCULAR, cancer
ROOT = BD.ROOT; A = ROOT / 'artifacts/v229'; ALL = ['late_equal', 'enet_concat', 'xgboost', 'l2_concat']; NEW = {'enet_mrna': 'enet_concat', 'xgb_mrna': 'xgboost', 'l2_mrna': 'l2_concat'}
ap = argparse.ArgumentParser(); ap.add_argument('--dry', action='store_true'); a = ap.parse_args(); log = np.log; cl = lambda x: np.maximum(x, 0.01)


def f1_out(path, lab, labs, collapse):
    z = np.load(path, allow_pickle=True); P, c = collapse_probs(z['proba_mm'], [str(x) for x in z['classes']], collapse); assert np.isfinite(P).all(), path
    d = pd.DataFrame({'patient': z['patients'].astype(str), 'h': np.array(c)[P.argmax(1)]}).merge(lab, on='patient'); d = d[d.label.isin(labs)]
    return float(f1_score(d.label, d.h, labels=labs, average='macro', zero_division=0)), float(z['inner']), list(z['patients'].astype(str))


def outside():
    S22 = json.load(open(ROOT / 'artifacts/transfer_v222_scored/scored_v222.json')) if (ROOT / 'artifacts/transfer_v222_scored/scored_v222.json').exists() else json.load(open(ROOT / 'docs/transfer_v222/scored_v222.json'))
    L = [(t['task'], t['cohort'], t['classes_scored'], None, ROOT / 'artifacts/transfer_v222', ROOT / 'data/transfer_v222/labels', S22['S10'][t['task']]['f1']) for t in json.load(open(ROOT / 'docs/transfer_v222/tasklist_v222.json'))['tasks']]
    for t, s in T20.T.items():
        if s['tier'] == 'T3': L.append((t, s['cohort'], None, s['collapse'], ROOT / 'artifacts/transfer_v220', ROOT / 'data/transfer_v220/labels', None))
    rows = []
    for t, coh, labs, col, art, ld, stored in L:
        lab = pd.read_csv(ld / f'{t}.tsv', sep='\t', dtype=str)
        if labs is None: labs = sorted(set(np.load(art / t / 'late_equal.npz', allow_pickle=True)['classes'].astype(str))) if col is None else sorted(set(col.values())); labs = [x for x in labs if x in set(lab.label)]
        r = {'task': t, 'cohort': coh, 'set': 'v222' if t[0] == 'z' else 'v220', 'K': len(labs)}; inn = {}
        for m in ALL + ['mrna_only_lr']:
            r[m], inn[m], pat = f1_out(art / t / f'{m}.npz', lab, labs, col)
            if stored is not None: assert abs(r[m] - stored[m]) < 1e-9, (t, m, r[m], stored[m])
        for m, src in NEW.items():
            r[m], inn[m], p2 = f1_out(art / t / f'{src}.npz' if a.dry else A / 'outside' / t / f'{m}.npz', lab, labs, col); assert p2 == pat, t
        r['pick_all'] = r[max(ALL, key=lambda m: inn[m])]; r['pick_mrna'] = r[max(NEW, key=lambda m: inn[m])]; r['best_all'] = max(r[m] for m in ALL); r['best_mrna'] = max(r[m] for m in ['mrna_only_lr', *NEW]); rows.append(r)
    return pd.DataFrame(rows)


def labels_only(t):
    if t in ('brca', 'rosmap'): r = lambda f: np.loadtxt(BD.MOG / t.upper() / f, delimiter=','); return np.r_[r('labels_tr.csv'), r('labels_te.csv')].astype(int).astype(str)
    return np.lib.format.read_array(zipfile.ZipFile(BD.B / f'sets/{t}.npz').open('y.npy'), allow_pickle=True).astype(str)


def tcga():
    rows = []
    for t in pd.read_csv(ROOT / 'docs/v229_tcga_tasks.csv').task:
        y = labels_only(t); fo = pd.read_csv(ROOT / f'artifacts/bench_v193/simple/{t}/folds.csv'); m1 = pd.read_csv(ROOT / f'artifacts/bench_v204/mrna_only_lr/{t}/folds.csv').set_index('fold').f1_macro; F = []; sp = BD.folds(t, y)
        for fi in range(10):
            g = fo[fo.fold == fi].set_index('method'); r = {m: g.f1_macro[m] for m in ALL}; inn = {m: g.inner_f1[m] for m in ALL}; r['mrna_only_lr'] = m1[fi]
            for m, src in NEW.items():
                if a.dry: r[m], inn[m] = r[src], inn[src]; continue
                z = np.load(A / 'tcga' / t / f'{m}_f{fi}.npz', allow_pickle=True); assert np.isfinite(z['proba']).all() and (z['idx'] == sp[fi][1]).all(), (t, fi)
                r[m] = f1_score(y[z['idx']], z['classes'].astype(str)[z['proba'].argmax(1)], average='macro'); inn[m] = float(z['inner'])
            r['pick_all'] = r[max(ALL, key=lambda m: inn[m])]; r['pick_mrna'] = r[max(NEW, key=lambda m: inn[m])]; F.append(r)
        d = pd.DataFrame(F).mean().to_dict(); d['best_all'] = max(d[m] for m in ALL); d['best_mrna'] = max(d[m] for m in ['mrna_only_lr', *NEW]); rows.append({'task': t, 'cohort': cancer(t), 'set': 'tcga', 'K': len(set(y)), 'circular': t in CIRCULAR or t == 'brca',   # brca labels are PAM50, set from expression
                      **d})
    return pd.DataFrame(rows)


PAIRS = [('logistic_vs_late', 'mrna_only_lr', 'late_equal'), ('elastic_net', 'enet_mrna', 'enet_concat'), ('xgboost', 'xgb_mrna', 'xgboost'), ('l2_logistic', 'l2_mrna', 'l2_concat'), ('cv_pick', 'pick_mrna', 'pick_all'), ('hindsight_best', 'best_mrna', 'best_all')]


def read(D):
    out = {}; c = D.cohort.values; ch = 1 / D.K.values
    for nm, x, y in PAIRS:
        fx, fy = D[x].values, D[y].values; t = tost(log(cl(fx) / cl(fy)), c); sx, sy = fx - ch, fy - ch; R = sx.mean() / sy.mean()
        _, se, df = cr2_mean((sx - R * sy) / sy.mean(), c); q = stats.t.ppf(.95, df); mu, s2, df = cr2_mean(sx - 0.90 * sy, c)
        out[nm] = {'f1_mrna': fx.mean(), 'f1_all': fy.mean(), 'ratio': t['ratio'], 'ci90': [t.get('lo90'), t.get('hi90')], 'p_tost': t['p'], 'skill_mrna': sx.mean(), 'skill_all': sy.mean(), 'skill_ratio': R, 'skill_ci90': [R - q * se, R + q * se], 'p_skill90': float(stats.t.sf(mu / s2, df)) if s2 > 0 else float('nan'), 'n': len(D), 'clusters': len(set(c))}
    for k in ('p_tost', 'p_skill90'):
        ps = sorted((v[k], n) for n, v in out.items() if v[k] == v[k]); run = 0
        for i, (p, n) in enumerate(ps): run = max(run, min(1, p * (len(ps) - i))); out[n][k + '_holm'] = run
    return out


O, C = outside(), tcga(); SETS = {'outside30': O[O.set == 'v222'], 'outside10': O[O.set == 'v220'], 'outside40': O, 'tcga41': C, 'tcga_noncircular': C[~C.circular]}
R = {k: read(v) for k, v in SETS.items()}; out = A / ('scored_dry' if a.dry else 'scored'); out.mkdir(parents=True, exist_ok=True)
O.to_csv(out / 'outside.csv', index=False); C.to_csv(out / 'tcga.csv', index=False); (out / 'summary_v229.json').write_text(json.dumps(R, indent=1, default=float))
for k, v in R.items():
    print('##', k, 'tasks', v['elastic_net']['n'], 'clusters', v['elastic_net']['clusters'])
    for n, d in v.items(): print(f"  {n:17s} F1 {d['f1_mrna']:.3f} / {d['f1_all']:.3f} ratio {d['ratio']:.4f} [{d['ci90'][0] or 0:.4f}, {d['ci90'][1] or 0:.4f}] TOST p {d['p_tost']:.4f} Holm {d.get('p_tost_holm', float('nan')):.4f} | skill kept {d['skill_ratio']:.3f} [{d['skill_ci90'][0]:.3f}, {d['skill_ci90'][1]:.3f}] p(>0.90) {d['p_skill90']:.4f} Holm {d.get('p_skill90_holm', float('nan')):.4f}")
