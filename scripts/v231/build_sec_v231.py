#!/usr/bin/env python3
"""v231 data build for the secondary sets, same rules and file format as build_v231.py. One cohort per run. No model is fit and no label is compared with a feature.
Usage: python3 build_sec_v231.py COHORT  ->  data/v231/<cohort>.npz and docs/v231/build/<cohort>.json  (cohort: cptac_*, metabric, pbta_pa)"""
import sys, io, json, time, hashlib, platform, tarfile
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import build_v231 as B

ROOT, OUT, DOC = B.ROOT, B.OUT, B.DOC
SEC = ROOT / 'data/v231_sec'; MB = ROOT / 'data/transfer_v220/raw/metabric'


def m_cptac(g, cohort):
    B.ROOT = SEC   # m_gdc reads docs/v231/gdc_manifest.tsv under ROOT: here it is the list of the secondary cohorts
    return B.m_gdc(g, cohort)


def m_metabric(g):
    ids = list(g.patient); out = {}
    f = MB / 'data_mrna_illumina_microarray.txt'
    t = pd.read_csv(f, sep='\t', usecols=['Hugo_Symbol'] + ids, dtype={**{i: np.float32 for i in ids}, 'Hugo_Symbol': str})
    a = {'file': f.name, 'platform': ['Illumina HT-12 array']}; a['range_all_rows'] = B.rng_of(t[ids])
    d = B.collapse(t[ids], t.Hugo_Symbol.to_numpy(), a); d = B.log_rule(d, a); out['mrna'] = (B.pts(d, ids), a)
    name = 'data_methylation_promoters_rrbs.txt'
    with tarfile.open(MB / 'brca_metabric.tar.gz') as z: raw = z.extractfile(f'brca_metabric/{name}').read()
    t = pd.read_csv(io.BytesIO(raw), sep='\t', usecols=['Hugo_Symbol'] + ids, dtype={**{i: np.float32 for i in ids}, 'Hugo_Symbol': str})
    b = {'file': name, 'platform': ['RRBS, one promoter value per gene'], 'sha256_source': hashlib.sha256(raw).hexdigest()}; b['range_source'] = B.rng_of(t[ids])
    e = B.collapse(t[ids], t.Hugo_Symbol.to_numpy(), b); out['meth'] = (B.pts(e, ids), b)
    return out


def m_pbta_pa(g):
    B.OUT = OUT / 'tmp_pbta_pa'   # own folder for the R extract, so the files of the main CBTN build are not reused
    return B.m_pbta(g)


def main(cohort):
    t0 = time.time(); lab = pd.read_csv(ROOT / 'docs/v231/labels_sec.tsv', sep='\t', dtype=str, keep_default_na=False); g = lab[lab.cohort == cohort].reset_index(drop=True)
    B.check(len(g) > 0, f'no rows for {cohort} in labels_sec.tsv')
    for c in ('patient', 'rna_key', 'meth_key'): B.check(g[c].is_unique and (g[c] != '').all(), f'labels_sec.tsv: blank or repeated {c}')
    blocks = m_cptac(g, cohort) if cohort.startswith('cptac_') else {'metabric': m_metabric, 'pbta_pa': m_pbta_pa}[cohort](g)
    store = {'patients': np.asarray(g.patient, dtype=str)}; rep = {'cohort': cohort, 'patients_asked': int(len(g)), 'patients_found': int(len(g)), 'omics': {}}
    for o, (df, info) in blocks.items():
        B.check(list(df.index) == list(g.patient), f'{o}: patient order'); X, f = B.final_rules(df, info)
        if o != 'mirna': B.check(info['patients_all_missing'] == 0, f'{o}: a patient has no value at all')
        if o == 'meth': B.check(info['value_range'][0] >= 0 and info['value_range'][1] <= 1, f'meth values outside 0 to 1: {info["value_range"]}')
        info['sha256_X'] = B.sha(X); info['sha256_f'] = hashlib.sha256('\n'.join(f).encode()).hexdigest(); store[f'{o}_X'] = X; store[f'{o}_f'] = f; rep['omics'][o] = info
        print(cohort, o, X.shape, info['value_range'], round(info['share_missing'], 4), flush=True)
    rep['labels_sha256'] = hashlib.sha256((ROOT / 'docs/v231/labels_sec.tsv').read_bytes()).hexdigest()
    rep['host'] = platform.node(); rep['seconds'] = round(time.time() - t0)
    tmp = OUT / f'{cohort}.tmp.npz'; B.check(not (OUT / f'{cohort}.npz').exists(), f'{cohort}.npz is there already'); np.savez(tmp, **store); tmp.replace(OUT / f'{cohort}.npz')
    (DOC / f'{cohort}.json').write_text(json.dumps(rep, indent=1, default=str)); print(cohort, 'done', rep['seconds'], 's', flush=True)


if __name__ == '__main__':
    main(sys.argv[1])
