#!/usr/bin/env python3
"""Post hoc check of the noise test of stats_v218.py (2026-12-29, after review). The noise test permutes the row labels within each fold, so real
differences between rows widen its null. Here every row is first shifted to the mean of LE on the task (fold scores minus the row mean plus the LE mean),
then the same within-fold permutation is applied. No model is fit. usage: null_centred_v218.py IN OUT.csv (IN as in stats_v218.py)"""
import os, sys, tempfile, types, numpy as np, pandas as pd
IN, OUT = sys.argv[1], sys.argv[2]; sys.argv = ['stats_v218.py', IN, tempfile.mkdtemp()]
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'stats_v218.py')).read().rstrip(); assert src.endswith('\nmain()')
V = types.ModuleType('stats_v218'); exec(compile(src[:-len('main()')], 'stats_v218.py', 'exec'), V.__dict__)  # the functions only, without its main run
rng = np.random.default_rng(V.SEED); G = {}
for t in sorted(V.GROUP):
    if not os.path.exists(f'{IN}/bench_v193/simple/{t}/folds.csv'): continue
    try: S, _, _, _ = V.load_task(t)
    except Exception as e: print('FAIL', t, e); continue
    names = list(S); Sm = np.stack([S[n] for n in names]); le = names.index('LE'); m = Sm.mean(1); obs = m.max() - m[le]; C = Sm - m[:, None] + m[le]
    ng = np.empty(V.NPERM)
    for a in range(0, V.NPERM, 1000):
        r = rng.random((1000,) + C.shape).argsort(1); pm = np.take_along_axis(np.broadcast_to(C, (1000,) + C.shape), r, 1).mean(2); ng[a:a + 1000] = pm.max(1) - pm[:, le]
    G.setdefault(V.GROUP[t], []).append((obs, ng)); print(t, round(obs, 4), round(ng.mean(), 4), flush=True)
out = [dict(group=g, n_tasks=len(v), obs_mean_gap=np.mean([o for o, _ in v]), null_mean_gap=np.mean([n for _, n in v], 0).mean(), null_p95=np.quantile(np.mean([n for _, n in v], 0), .95),
            null_p=(1 + (np.mean([n for _, n in v], 0) >= np.mean([o for o, _ in v]) - 1e-12).sum()) / (V.NPERM + 1)) for g, v in G.items()]
pd.DataFrame(out).to_csv(OUT, index=False); print(pd.DataFrame(out).round(4).to_string())
