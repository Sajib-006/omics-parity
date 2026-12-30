#!/usr/bin/env python3
"""v229: elastic net, XGBoost and L2 logistic on mRNA only (docs/PLAN_v229_same_learner.md). Saves probabilities only, never scores.
Usage: python3 fit_same_learner_v229.py --mode out|tcga|check --tasks t1 ... [--device cuda]"""
import sys, os, json, time, argparse, platform, warnings
from pathlib import Path
import numpy as np
from sklearn.model_selection import RandomizedSearchCV, StratifiedKFold
from sklearn.preprocessing import LabelEncoder
warnings.filterwarnings('ignore'); sys.path.insert(0, str(Path(__file__).parent))
import bench_data_v193 as BD, run_simple_baselines_v193 as S
from transfer_fit_v222 import load_set, prefilter_keep
ROOT = BD.ROOT; OUT = ROOT / 'artifacts/v229'; SEED = 2026
NEW = {'enet_mrna': 'enet_concat', 'xgb_mrna': 'xgboost', 'l2_mrna': 'l2_concat'}
X10 = {'x_hnsc_ccnd1', 'x_hnsc_cdkn2a', 'x_hnsc_grade', 'x_hnsc_sox2', 'x_paad_cdkn2a', 'x_paad_grade', 'x_stad_grade', 'x_stad_msi', 'x_ucec_grade', 'x_ucec_sub'}


def fit(name, pf, y, tr, te, ncls, device, seed):
    widths = {o: v.shape[1] for o, v in pf.items()}; X = np.hstack([pf[o] for o in widths]); inner = StratifiedKFold(3, shuffle=True, random_state=seed)
    pipe, space = S.spaces(widths, ncls, device)[name]
    rs = RandomizedSearchCV(pipe, space, n_iter=S.NITER, cv=inner, scoring='f1_macro', random_state=SEED, n_jobs=6 if name != 'xgboost' else 3, error_score=0)
    rs.fit(X[tr], y[tr]); return rs.predict_proba(X[te]), float(rs.best_score_)


def save(f, **k):
    f.parent.mkdir(parents=True, exist_ok=True); t = f.with_suffix('.tmp.npz'); np.savez(t, **k); os.replace(t, f)


def spec(task):
    if task in X10:
        import tasks_v220 as T; s = T.T[task]; return s['tcga'], s['cohort'], ROOT / 'data/transfer_v220/harm', ROOT / 'artifacts/transfer_v220'
    s = {t['task']: t for t in json.load(open(ROOT / 'docs/transfer_v222/tasklist_v222.json'))['tasks']}[task]
    return s['tcga_set'], s['cohort'], ROOT / 'data/transfer_v222/harm', ROOT / 'artifacts/transfer_v222'


def outside(task, device, omics=('mrna',), rows=None, od=None):
    s, k, H, _ = spec(task); hz = np.load(H / f'{k}__{s}.npz', allow_pickle=True); blocks, ystr = load_set(s, list(omics)); le = LabelEncoder().fit(ystr); y = le.transform(ystr)
    n, m = len(y), len(hz['patients']); tr = np.arange(n); te = np.arange(n, n + 2 * m); pf = {}
    for o in omics:
        T = blocks[o][:, hz[f'{o}_idx']]; med, keep = prefilter_keep(T, tr); f = lambda A: np.where(np.isnan(A), med, A)[:, keep]
        pf[o] = np.vstack([f(T), f(hz[f'{o}_mm']), f(hz[f'{o}_qm'])]).astype(np.float32)
    od = od or OUT / 'outside' / task
    for r, name in (rows or NEW).items():
        f = od / f'{r}.npz'
        if f.exists(): continue
        t0 = time.time(); p, inner = fit(name, pf, y, tr, te, len(le.classes_), device, SEED)
        save(f, patients=hz['patients'], proba_mm=p[:m], proba_qm=p[m:], classes=np.array(le.classes_), inner=inner, device=device, host=platform.node()); print(task, r, round(time.time() - t0), 's', flush=True)


def tcga(task, device, omics=('mrna',), rows=None, folds=range(10), od=None):
    blocks, ystr, _ = BD.load(task); ystr = np.asarray(ystr).astype(str); le = LabelEncoder().fit(ystr); y = le.transform(ystr); sp = BD.folds(task, ystr); od = od or OUT / 'tcga' / task
    for fi in folds:
        todo = {r: n for r, n in (rows or NEW).items() if not (od / f'{r}_f{fi}.npz').exists()}
        if not todo: continue
        tr, te = sp[fi]; t0 = time.time(); pf = BD.prefilter({o: blocks[o] for o in omics}, tr)
        for r, name in todo.items():
            p, inner = fit(name, pf, y, tr, te, len(le.classes_), device, SEED + fi)
            save(od / f'{r}_f{fi}.npz', idx=te, proba=p, classes=np.array(le.classes_), inner=inner, device=device, host=platform.node())
        print(task, 'fold', fi, round(time.time() - t0), 's', flush=True)


def check(device):
    """Refit two stored all-omics rows with this script and compare with the stored files."""
    import pandas as pd; from sklearn.metrics import f1_score
    om = ('mrna', 'meth', 'mirna'); R = {'enet_concat': 'enet_concat', 'xgboost': 'xgboost'}; rep = {'host': platform.node(), 'device': device}; od = OUT / 'check'
    outside('z_paad_kras', device, om, R, od / 'z_paad_kras')
    for r in R:
        a = np.load(od / f'z_paad_kras/{r}.npz', allow_pickle=True); b = np.load(ROOT / f'artifacts/transfer_v222/z_paad_kras/{r}.npz', allow_pickle=True)
        assert (a['patients'] == b['patients']).all(); rep[f'outside_{r}_max_abs_prob_diff'] = float(np.abs(a['proba_mm'] - b['proba_mm']).max()); rep[f'outside_{r}_same_calls'] = float((a['proba_mm'].argmax(1) == b['proba_mm'].argmax(1)).mean())
    tcga('f_sarc_tp53', device, om, R, [0], od / 'f_sarc_tp53'); st = pd.read_csv(ROOT / 'artifacts/bench_v193/simple/f_sarc_tp53/folds.csv'); st = st[st.fold == 0].set_index('method').f1_macro; _, ystr, _ = BD.load('f_sarc_tp53'); ystr = np.asarray(ystr).astype(str)
    for r in R:
        a = np.load(od / f'f_sarc_tp53/{r}_f0.npz', allow_pickle=True); rep[f'tcga_{r}_f1_diff'] = float(f1_score(ystr[a['idx']], a['classes'][a['proba'].argmax(1)], average='macro') - st[r])
    rep['pass'] = bool(rep['outside_enet_concat_max_abs_prob_diff'] < 1e-4 and abs(rep['tcga_enet_concat_f1_diff']) < 1e-6 and abs(rep['tcga_xgboost_f1_diff']) <= 0.01)
    (OUT / 'check.json').write_text(json.dumps(rep, indent=1)); print(json.dumps(rep, indent=1))


def drift(device):
    """Is the elastic net gap to the stored file plain run-to-run drift? Four fresh refits of the same row, compared with each other and with the stored file."""
    om = ('mrna', 'meth', 'mirna'); P = []; b = np.load(ROOT / 'artifacts/transfer_v222/z_paad_kras/enet_concat.npz', allow_pickle=True)
    for i in range(4):
        od = OUT / f'check/drift{i}'; outside('z_paad_kras', device, om, {'enet_concat': 'enet_concat'}, od); P.append(np.load(od / 'enet_concat.npz', allow_pickle=True)['proba_mm'])
    d = lambda x, y: float(np.abs(x - y).max()); c = lambda x, y: float((x.argmax(1) == y.argmax(1)).mean()); pr = [(i, j) for i in range(4) for j in range(i)]
    rep = {'between_refits_max_abs': [d(P[i], P[j]) for i, j in pr], 'to_stored_max_abs': [d(p, b['proba_mm']) for p in P], 'same_calls_between': [c(P[i], P[j]) for i, j in pr], 'same_calls_to_stored': [c(p, b['proba_mm']) for p in P]}
    (OUT / 'drift.json').write_text(json.dumps(rep, indent=1)); print(json.dumps(rep, indent=1))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--mode', required=True, choices=['out', 'tcga', 'check', 'drift']); ap.add_argument('--tasks', nargs='*', default=[]); ap.add_argument('--device', default='cuda'); a = ap.parse_args(); OUT.mkdir(parents=True, exist_ok=True)
    if a.mode == 'check': check(a.device)
    if a.mode == 'drift': drift(a.device)
    for t in a.tasks: (outside if a.mode == 'out' else tcga)(t, a.device)
