#!/usr/bin/env python3
"""v231 tests on made-up data (under a minute on 8 cores). Usage: python3 test_v231.py"""
import sys, json, time, tempfile, warnings
from pathlib import Path
import numpy as np
import joblib
warnings.filterwarnings('ignore')
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import fit_v231 as F, common_v231 as C, planted_v231 as P, v227_lib as L, run_simple_baselines_v193 as S, bench_data_v193 as BD
S.NITER = 2; BD.PREFILTER = 200; t0 = time.time()
rng = np.random.RandomState(0); n = 75
blocks = {o: rng.normal(size=(n, p)).astype(np.float32) for o, p in (('mrna', 300), ('meth', 320), ('mirna', 40))}
for v in blocks.values(): v[rng.random(v.shape) < 0.02] = np.nan
blocks['mirna'][3] = np.nan
y = np.arange(n) % 3


def run(bl, yy, tr, te, rows=tuple(F.ROWS)):
    with joblib.parallel_backend('sequential'):
        pf = BD.prefilter(bl, tr); out = {}
        for r in rows: np.random.seed(0); out[r] = F.fit_row(r, pf, yy, tr, te, 3, 'cpu', 0)[0]
    return pf, out


tr, te = np.arange(0, 55), np.arange(55, n); pf0, a = run(blocks, y, tr, te)
# 1. no leakage: change one test row and all test labels; fill, prefilter and the other test rows must not move
bl2 = {o: v.copy() for o, v in blocks.items()}
for v in bl2.values(): v[te[0]] = 1e3 * rng.normal(size=v.shape[1]); v[te[0], ::7] = np.nan
y2 = y.copy(); y2[te] = (y[te] + 1) % 3; pf1, b = run(bl2, y2, tr, te)
for o in pf0: assert np.array_equal(pf0[o][tr], pf1[o][tr]) and np.array_equal(pf0[o][te[1:]], pf1[o][te[1:]]), f'prefilter leak {o}'
for r in F.ROWS: assert np.abs(a[r][1:] - b[r][1:]).max() < 1e-6, f'test rows leak into {r}'
print('ok 1 no test-row leakage (fill, prefilter, selection, scaling), 8 rows')
# 2. expression-only rows see expression only; the all-omic rows do react to the other omics
bl3 = {'mrna': blocks['mrna'], 'meth': rng.normal(size=(n, 320)).astype(np.float32), 'mirna': rng.normal(size=(n, 40)).astype(np.float32)}
_, c = run(bl3, y, tr, te)
for r, (_, expr) in F.ROWS.items(): assert (np.abs(a[r] - c[r]).max() < 1e-6) == expr, f'omics used by {r} are wrong'
print('ok 2 expression-only rows get only expression')
# 3. folds identical across rows, fixed file format, skip logic, inner score saved in the file
with tempfile.TemporaryDirectory() as d:
    d = Path(d); (d / 'data/v231').mkdir(parents=True); pts = np.array([f'p{i}' for i in range(n)])
    np.savez(d / 'data/v231/toy.npz', patients=pts, **{f'{o}_X': v for o, v in blocks.items()})
    for kind in ('real', 'planted'): C.write_task(d, kind, 'toy__type', pts[::-1], np.array(['a', 'b', 'c'])[y])
    rows = ('le_mrna', 'l2_concat', 'l2_mrna')
    with joblib.parallel_backend('sequential'):
        for kind in ('real', 'planted'): F.run_task(d, kind, 'toy__type', 'cpu', max_folds=2, rows=rows)
        files = sorted((d / 'artifacts/v231').rglob('*.npz')); assert len(files) == 12, files; stamp = {f: f.stat().st_mtime_ns for f in files}
        for kind in ('real', 'planted'): F.run_task(d, kind, 'toy__type', 'cpu', max_folds=2, rows=rows)
    assert stamp == {f: f.stat().st_mtime_ns for f in files}, 'finished file was rewritten'
    sp = json.loads((d / 'docs/v231/folds/real/toy__type.json').read_text()); assert len(sp) == 25 and len(json.loads((d / 'docs/v231/folds/planted/toy__type.json').read_text())) == 10
    for f in files:
        z = np.load(f); kind = f.parts[-3]; k = int(f.stem.split('_f')[1]); assert np.array_equal(z['idx'], np.array(sp[k][1]) if kind == 'real' else z['idx'])
        assert set(z.files) == {'idx', 'proba', 'classes', 'device', 'host', 'inner'}, z.files
        assert z['proba'].shape == (len(z['idx']), 3) and list(z['classes']) == ['a', 'b', 'c']
    for kind in ('real', 'planted'):
        for k in range(2):
            ids = [np.load(d / f'artifacts/v231/{kind}/toy__type/{r}_r0_f{k}.npz')['idx'] for r in rows]; assert all(np.array_equal(ids[0], i) for i in ids)
    bl, ys, _ = F.load(d, 'real', 'toy__type'); assert np.array_equal(np.nan_to_num(bl['mrna']), np.nan_to_num(blocks['mrna'][::-1])), 'patients not matched by id'
print('ok 3 same folds across rows, rows matched by patient id, skip logic, inner score saved in the file')
# 4. planted recipe
m = 400; g = np.zeros(m, int); Xm = L.scale_within(rng.normal(size=(m, 500)), g); Xr = L.scale_within(0.5 * Xm[:, :300] + rng.normal(size=(m, 300)), g)
R = L.ridge_residual(Xm, Xr, lams=P.LAMS, dual=True)[0]; PM, PR = L.top_pcs(Xm, 10), L.top_pcs(R, 10)
for u, kind in ((0.0, 'dense'), (0.0, 'sparse'), (0.5, 'dense'), (1.0, 'dense')):
    yy, zM, zR = L.draw_planted(PM, PR, R, g, u, kind, 231000); cm, cr = np.corrcoef(yy, zM)[0, 1], np.corrcoef(yy, zR)[0, 1]
    assert abs(np.corrcoef(zM, zR)[0, 1]) < 1e-8 and abs(yy.mean() - 0.3) < 0.01
    if u == 0: assert cm > 0.4 and abs(cr) < 0.15, (u, cm, cr)
    if u == 1: assert cr > 0.4 and abs(cm) < 0.15, (u, cm, cr)
    if u == 0.5: assert cm > 0.25 and cr > 0.25, (u, cm, cr)
assert len(P.SPECS) == 56 and len({P.name_of(*s) for s in P.SPECS}) == 56 and P.name_of('x', 1.0, 'dense') == 'x__u1000_dense' and P.name_of('x', 0.5, 'dense') == 'x__u500_dense' and P.name_of('x', 0.0, 'sparse') == 'x__u000_sparse'
print('ok 4 planted recipes: z_M and z_R uncorrelated; u=1 label follows z_R only, u=0 label follows z_M only')
# 5. real and shuffle task files
if (C.ROOT / 'docs/v231/labels.tsv').exists():
    lab = C.labels(C.ROOT); assert len(C.main_tasks(lab)) == 20; print('ok 5 labels.tsv gives 20 main tasks')
print(f'ALL PASS in {time.time() - t0:.0f} s')
