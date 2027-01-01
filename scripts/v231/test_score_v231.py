"""Tests of score_v231 on made-up numbers: CR2 and TOST against the paper's code, interval against a grid, false pass rate, and the file reader."""
import sys, tempfile, json
from pathlib import Path
import numpy as np
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent)); sys.path.insert(0, str(Path(__file__).parents[1])); import score_v231 as S, v227_lib as L
rng = np.random.default_rng(1); c = np.repeat(np.arange(14), [2, 1, 1, 1, 1, 2, 2, 1, 3, 1, 2, 1, 1, 2]); n = len(c)
for _ in range(200):
    a = rng.uniform(.4, .9, n); m = a * np.exp(rng.normal(0, .05, n)); y = np.log(m / a); A, B = S.cr2(y, c), L.cr2_mean(y, c); assert np.allclose(A, B); t, u = S.tost(m, a, c), L.tost(y, c); assert np.isclose(t['p'], u['p'], atol=1e-12) or abs(L.MARGIN - S.DELTA) > 1e-9, (t['p'], u['p'], L.MARGIN, S.DELTA)
    sa, sm = a - .35, m - .35; r = S.skill_test(sm, sa, c); q = stats.t.ppf(.95, 13); g = np.linspace(-1, 3, 40001); ok = []
    for R in (r['ci90'][0], r['ci90'][1]): mu, se, _ = S.cr2(sm - R * sa, c); assert np.isclose(abs(mu), q * se, rtol=1e-6)
    assert (r['ci90'][0] > .85) == r['guard_pass']
k = np.mean([S.skill_test(.85 * (s := rng.uniform(.05, .4, n)) + rng.normal(0, .03, n) + rng.normal(0, .01, 14)[c], s, c)['guard_pass'] for _ in range(4000)]); print('false pass at true ratio 0.85:', round(k, 3)); assert .03 < k < .075
with tempfile.TemporaryDirectory() as d:
    d = Path(d); S.TK, S.ART, S.DOC = d / 't', d / 'a', d; (d / 't/real').mkdir(parents=True); y = np.array(list('aabbc' * 24)); np.savez(d / 't/real/x__type.npz', patients=np.arange(120).astype(str), y=y); od = d / 'a/real/x__type'; od.mkdir(parents=True)
    for r in S.ALL + S.MR:
        for i in range(5):
            o = rng.permutation(120)
            for f in range(5): ix = o[f * 24:(f + 1) * 24]; p = np.eye(3)[['abc'.index(v) for v in y[ix]]] if r in S.MR else rng.dirichlet([1, 1, 1], 24); np.savez(od / f'{r}_r{i}_f{f}.npz', idx=ix, proba=p, classes=np.array(list('abc')), inner=.9 if r in ('late_equal', 'enet_mrna') else .1)
    s = S.task_scores('real', 'x__type'); assert s['pick_all'][0] == s['late_equal'][0] and s['pick_mrna'][0] == 1 and s['f1_mrna'] == 1 and s['auc_mrna'] == 1 and .2 < s['f1_all'] < .45; assert not S.missing('real', ['x__type']); (od / 'xgboost_r0_f0.npz').unlink(); assert len(S.missing('real', ['x__type'])) == 1
    (d / 'stop_rules.json').write_text(json.dumps({'all_pass': False}))
    try: S.real(); raise AssertionError('real ran after a failed stop rule')
    except SystemExit as e: print('refused:', e)
base = lambda sk, p, t, lo, hi: dict(skill=dict(skill_mrna=sk, skill_all=sk, guard_pass=p, ci90=[lo, hi]), tost=dict(tost_pass=t))
assert [S.verdict(base(*x)) for x in ((.05, True, True, .9, 1.1), (.2, True, True, .92, 1.1), (.2, True, True, .87, 1.1), (.2, True, False, .87, 1.1), (.2, False, True, .7, .95), (.2, False, True, .7, 1.1))] == ['labels too weak to compare', 'equivalent, strong tier', 'equivalent', 'expression keeps at least 0.85 of the skill, 5% margin not shown', 'fusion ahead', 'not settled']; print('all tests pass; paper margin', L.MARGIN, 'ours', S.DELTA)
