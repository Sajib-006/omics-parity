#!/usr/bin/env python3
"""Power of the clinical-label test by simulation. No model is fit. Inputs: task counts (counts_v231.json) and
noise levels read from stored v229 scores (see var_est.py). Assumed true skills per task are the planner's guesses."""
import numpy as np, json, time
from scipy import stats
t0 = time.time(); rng = np.random.default_rng(231)
C = json.load(open("docs/counts_v231/counts_v231.json"))  # run from the project root
# assumed true all-omic skill (macro-F1 minus 1/K), by task; guesses from stored TCGA and outside clinical tasks
SK = {('ucsf_mening', 'grade'): .20, ('berlin_nb', 'extent'): .22, ('oslo_lung', 'extent'): .04, ('lund_lung', 'type'): .38, ('target_aml', 'type'): .28,
      ('target_aml', 'extent'): .02, ('target_wt', 'type'): .22, ('target_wt', 'extent'): .03, ('target_nbl', 'type'): .22, ('target_nbl', 'extent'): .22,
      ('htmcp_cesc', 'type'): .10, ('htmcp_cesc', 'grade'): .08, ('htmcp_cesc', 'extent'): .03, ('cptac_skin', 'extent'): .03, ('baylor_mening', 'grade'): .15,
      ('magic_mb', 'type'): .22, ('magic_mb', 'extent'): .04, ('jgog_ov', 'type'): .22, ('oslo_cervix', 'extent'): .03, ('metabric', 'grade'): .22,
      ('metabric', 'extent'): .05, ('metabric', 'receptor'): .43, ('metabric', 'type'): .30, ('pbta', 'type'): .70, ('pbta', 'grade'): .36}
rows = []
for i, t in enumerate(C):
    n = t['n']; cl = sorted(t['classes'].values()); K = len(cl); nmin = cl[0]
    neff = 4 * nmin * (n - nmin) / n if K == 2 else K * K / (K - 1) * nmin * (1 - 1 / K) * 1.0   # two-class contrast size; K>2: K*nmin as a rough size
    if K > 2: neff = min(n, K * nmin)
    sk = SK.get((t['cohort'], t['family']), .03)   # six earlier CPTAC stage tasks: .03
    rows.append(dict(i=i, cohort=t['cohort'], fam=t['family'], n=n, K=K, neff=neff, sk=sk, old=i >= 25))
def pick(f): return [r for r in rows if f(r)]
lob = lambda r: r['cohort'] == 'metabric' and r['fam'] == 'type'
nbl_dup = lambda r: r['cohort'] == 'target_nbl' and r['fam'] == 'extent'
SETS = {
 'A main20 (no METABRIC, no NBL stage)': pick(lambda r: not r['old'] and r['cohort'] != 'metabric' and not nbl_dup(r)),
 'B main20 without extent (12)': pick(lambda r: not r['old'] and r['cohort'] != 'metabric' and r['fam'] != 'extent'),
 'C A + METABRIC grade, nodes, ER (23)': pick(lambda r: not r['old'] and not lob(r) and not nbl_dup(r)),
 'E A + METABRIC grade and nodes (22)': pick(lambda r: not r['old'] and not lob(r) and not nbl_dup(r) and not (r['cohort']=='metabric' and r['fam']=='receptor')),
 'F A with NBL stage kept (21)': pick(lambda r: not r['old'] and r['cohort'] != 'metabric'),
 'D C + six earlier CPTAC stage (29)': pick(lambda r: not lob(r) and not nbl_dup(r)),
}
def pbta_one_lib(S):   # CBTN kept at the larger RNA library only (667 of 972), assumed proportional
    return [dict(r, neff=r['neff'] * 667 / 972) if r['cohort'] == 'pbta' else r for r in S]
SETS = {k: pbta_one_lib(v) for k, v in SETS.items()}
TAU, KAP = 0.012, 0.008   # true task-level and cohort-level spread of the gap (macro-F1 units)
def sim(S, R, c, nrep=20000, scale=1.0):
    N = len(S); coh = np.array([r['cohort'] for r in S]); G = np.unique(coh); Z = (coh[None, :] == G[:, None]).astype(float)   # G x N
    th_a = np.array([r['sk'] for r in S]) * scale; th_m = R * th_a; ne = np.array([r['neff'] for r in S]); K = np.array([r['K'] for r in S])
    u = rng.normal(0, 0.45 / np.sqrt(ne), (nrep, N))                       # noise shared by both sides (same test patients)
    dl = rng.normal(0, np.sqrt(TAU ** 2 + c ** 2 / ne), (nrep, N)) + rng.normal(0, KAP, (nrep, len(G))) @ Z
    sa = th_a + u; sm = th_m + u + dl
    def cr2(y):
        mu = y.mean(1, keepdims=True); S_g = (y - mu) @ Z.T; h = 1 - Z.sum(1) / N; se = np.sqrt((S_g ** 2 / h).sum(1)) / N; return mu[:, 0], se
    df = len(G) - 1; q = stats.t.ppf(.95, df); out = {}
    for mg in (0.90, 0.85):
        mu, se = cr2(sm - mg * sa); out[f'NI{mg}'] = np.mean(mu / se > q)
    mu, se = cr2(sm - 0.90 * sa); mu2, se2 = cr2(sa - 0.90 * sm); out['band'] = np.mean((mu / se > q) & (mu2 / se2 > q))
    fa, fm = np.maximum(sa + 1 / K, .01), np.maximum(sm + 1 / K, .01); mu, se = cr2(np.log(fm / fa)); dlt = np.log(1 / .95)
    out['tost5'] = np.mean(((mu + dlt) / se > q) & ((mu - dlt) / se < -q)); out['seR'] = np.std(sm.mean(1) / sa.mean(1)); out['skill'] = th_a.mean(); out['G'] = len(G); out['N'] = N
    return out
print('noise c: 0.22 = like TCGA CV (SD of gap .021 at n 190), 0.30 = middle, 0.45 = like outside single pairs (SD .037 at n 180)')
for nm, S in SETS.items():
    print(f'\n## {nm}: tasks {len(S)}, cohorts {len(set(r["cohort"] for r in S))}, mean assumed skill {np.mean([r["sk"] for r in S]):.3f}')
    print(' c     R    pass NI 0.90  NI 0.85  two-sided band  paper 5% TOST  SD of skill ratio')
    for c in (0.22, 0.30, 0.45):
        for R in (1.00, 0.95, 0.90, 0.85, 0.80):
            o = sim(S, R, c); print(f' {c:.2f}  {R:.2f}   {o["NI0.9"]:.3f}        {o["NI0.85"]:.3f}    {o["band"]:.3f}           {o["tost5"]:.3f}          {o["seR"]:.3f}')
print('\n## weaker labels than assumed (all skills x 0.6), set A, noise 0.30')
for R in (1.00, 0.95, 0.90): o = sim(SETS['A main20 (no METABRIC, no NBL stage)'], R, 0.30, scale=0.6); print(f' R {R:.2f}  NI0.90 {o["NI0.9"]:.3f}  NI0.85 {o["NI0.85"]:.3f}  TOST5 {o["tost5"]:.3f} mean skill {o["skill"]:.3f}')
print('\n## every label at chance (skills 0), set A, noise 0.30: pass rate of each test')
o = sim(SETS['A main20 (no METABRIC, no NBL stage)'], 1.0, 0.30, scale=0.0); print(f'  NI0.90 {o["NI0.9"]:.3f}  band {o["band"]:.3f}  paper 5% TOST {o["tost5"]:.3f}')
print('\n## set A, mean skill gate: share of runs with mean skill of both sides under 0.10')
for sc in (1.0, 0.6, 0.0):
    S = SETS['A main20 (no METABRIC, no NBL stage)']; ne = np.array([r['neff'] for r in S]); th = np.array([r['sk'] for r in S]) * sc
    m = (th + rng.normal(0, 0.45 / np.sqrt(ne), (20000, len(S)))).mean(1); print(f'  skills x {sc}: true mean {th.mean():.3f}, gate fails in {np.mean(m < 0.10):.3f}')
print('seconds', round(time.time() - t0, 1))
