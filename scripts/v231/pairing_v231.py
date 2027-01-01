#!/usr/bin/env python3
"""v231 pairing check from the data, no label is read. In 5 folds, the 300 gene and probe pairs with the largest correlation are chosen on 80% of the patients
(2,000 most variable genes and probes). In the other 20% each patient's RNA is matched to the methylation of every held-out patient on these pairs. If RNA and methylation belong
to the same patient, the own sample should rank first or near the top. Mean rank share: 0 is perfect, 0.5 is chance. Also: XIST against its best probes, and near-copies among patients."""
import sys, json; from pathlib import Path; import numpy as np; from sklearn.model_selection import KFold
ROOT = Path(__file__).resolve().parents[2]; out = {}
def top(X, k): v = np.nanvar(X, 0); return np.argsort(-v)[:k]
def zs(A, B): m, s = A.mean(0), A.std(0) + 1e-8; return (A - m) / s, (B - m) / s
for c in sys.argv[1:]:
    d = np.load(ROOT / f'data/v231/{c}.npz'); fill = lambda X: np.where(np.isnan(X), np.nanmedian(X, 0), X); R = d['mrna_X']; M = d['meth_X']; r = fill(R[:, top(R, 2000)]).astype(float); m = fill(M[:, top(M, 2000)]).astype(float); n = len(r); rank, first = [], 0
    for a, b in KFold(5, shuffle=True, random_state=231).split(r):
        ra, rb = zs(r[a], r[b]); ma, mb = zs(m[a], m[b]); K = ra.T @ ma / len(a); used = set(); G = []; P = []
        for j in np.argsort(-np.abs(K), axis=None)[:20000]:
            g, p = divmod(int(j), K.shape[1])
            if ('g', g) in used or ('p', p) in used: continue
            used |= {('g', g), ('p', p)}; G.append(g); P.append(p)
            if len(G) == 300: break
        S = (rb[:, G] * np.sign(K[G, P])) @ mb[:, P].T / np.sqrt((mb[:, P] ** 2).sum(1)); o = (S > np.diag(S)[:, None]).sum(1); rank += list(o / (len(b) - 1)); first += (o == 0).sum()
    q = np.corrcoef(zs(r, r)[0]); np.fill_diagonal(q, 0); q2 = np.corrcoef(zs(m, m)[0]); np.fill_diagonal(q2, 0); f = list(d['mrna_f']); out[c] = dict(n=n, mean_rank_share=float(np.mean(rank)), first_share=float(first / n), chance_first=5 / n, max_patient_corr_rna=float(q.max()), max_patient_corr_meth=float(q2.max()), rna_over_95=int((np.triu(q) > .95).sum()), meth_over_95=int((np.triu(q2) > .95).sum()))
    if 'XIST' in f or 'ENSG00000229807' in ''.join(x for x in f if x.startswith('ENSG00000229807')):
        i = f.index('XIST') if 'XIST' in f else next(k for k, x in enumerate(f) if x.startswith('ENSG00000229807')); x = np.nan_to_num(R[:, i].astype(float)); x = (x - x.mean()) / (x.std() + 1e-8); best = 0; 
        for s in range(0, M.shape[1], 50000): A = M[:, s:s + 50000].astype(float); A = np.where(np.isnan(A), np.nanmean(A, 0), A); A = (A - A.mean(0)) / (A.std(0) + 1e-8); best = max(best, float(np.abs(x @ A / n).max()))
        out[c]['xist_best_probe_corr'] = best
    print(c, out[c], flush=True); (ROOT / f'docs/v231/pairing_{c}.json').write_text(json.dumps(out[c], indent=1))
