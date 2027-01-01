import sys, numpy as np; sys.path.insert(0, 'scripts/v231'); import build_v231 as B, pandas as pd
lab = pd.read_csv('docs/v231/labels.tsv', sep='\t', dtype=str, keep_default_na=False)
for c, f, k in (('oslo_lung', 'GSE66863_series_matrix.txt.gz', 'gender'), ('lund_lung', None, None), ('baylor_mening', None, None), ('berlin_nb', None, None), ('ucsf_mening', None, None), ('target_wt', None, None)):
    d = np.load(f'data/v231/{c}.npz'); n = len(d['patients']); g = list(d['mrna_f']); M = d['meth_X']; M = np.where(np.isnan(M), np.nanmean(M, 0), M)
    i = [j for j, x in enumerate(g) if x == 'XIST' or x.startswith('ENSG00000229807')]; Y = [j for j, x in enumerate(g) if x in ('RPS4Y1', 'DDX3Y', 'KDM5D', 'EIF1AY') or x.split('.')[0] in ('ENSG00000129824', 'ENSG00000067048', 'ENSG00000012817', 'ENSG00000198692')]
    R = np.nan_to_num(d['mrna_X']); z = lambda a: (a - a.mean(0)) / (a.std(0) + 1e-8)
    s = -z(R[:, Y]).mean(1) + (z(R[:, i]).mean(1) if i else 0); s = z(s); two = lambda v: v > (np.sort(v)[np.argmax(np.diff(np.sort(v))[n // 10: -n // 10]) + n // 10] + 1e-9)
    A = z(M.astype(float)); r = s @ A / n; top = np.argsort(-np.abs(r))[:50]; m = z((A[:, top] * np.sign(r[top])).mean(1)); a, b = s > 0, m > 0; line = dict(n=n, xist=len(i), ygenes=len(Y), rna_female=int(a.sum()), meth_female=int(b.sum()), disagree=int((a != b).sum()), clear_disagree=int(((a != b) & (np.abs(s) > .5) & (np.abs(m) > .5)).sum()))
    if k:
        meta = B.matrix_meta(B.GEO / f); L = lab[lab.cohort == c]; G = np.array([[x for x in meta[q]['characteristics_ch1'] if x.lower().startswith(k)][0].split(': ')[1] for q in L.rna_gsm]); assert list(L.patient) == list(d['patients']); fem = G == 'Female'; line.update(sheet_female=int(fem.sum()), rna_vs_sheet=int((a != fem).sum()), meth_vs_sheet=int((b != fem).sum()), both_wrong=int(((a != fem) & (b != fem)).sum()))
    print(c, line, flush=True)
