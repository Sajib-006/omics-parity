#!/usr/bin/env python3
"""v231 data build (docs/PLAN_v231_clinical_test.md and addendum 1). One cohort per run. No model is fit and no label is compared with a feature.
Usage: python3 build_v231.py COHORT  ->  data/v231/<cohort>.npz and docs/v231/build/<cohort>.json
Samples are found by the keys in docs/v231/labels.tsv and checked against the source ids. Nothing is paired by position."""
import sys, re, gzip, json, time, hashlib, platform, subprocess
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path('/projects/apruden_lab/sajib_mosaic'); RAW = ROOT / 'data/raw/v231'; GEO = RAW / 'geo'; META = RAW / 'meta'; OUT = ROOT / 'data/v231'; DOC = ROOT / 'docs/v231/build'
MISS = 0.20
RMOD = 'R/4.5.2-gfbf-2025b'
GDC = ('target_aml', 'target_wt', 'target_nbl', 'htmcp_cesc', 'cptac_skin')


def check(cond, msg):
    if not cond: raise SystemExit('FAIL: ' + msg)


def sha(a): return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def rng_of(df):
    v = df.to_numpy(dtype=np.float32); return [float(np.nanmin(v)), float(np.nanmax(v))]


# ------------------------------------------------------------------ GEO metadata and tables
def matrix_meta(path):
    """Sample metadata of a series matrix file: {gsm: {title: [..], platform_id: [..], description: [..]}}."""
    rows = []
    with gzip.open(path, 'rt', errors='replace') as f:
        for l in f:
            if l.startswith('!series_matrix_table_begin'): break
            if l.startswith('!Sample_'): p = l.rstrip('\n').split('\t'); rows.append((p[0][8:], [x.strip('"') for x in p[1:]]))
    gsm = next(v for k, v in rows if k == 'geo_accession'); S = [{} for _ in gsm]
    for k, v in rows:
        if len(v) == len(S):
            for s, x in zip(S, v): s.setdefault(k, []).append(x)
    return dict(zip(gsm, S))


def soft_meta(path):
    """Sample metadata from the GEO text view (acc.cgi, targ=gsm, view=brief)."""
    S = {}; cur = None
    for l in open(path, errors='replace'):
        l = l.rstrip('\r\n')
        if l.startswith('^SAMPLE'): cur = S.setdefault(l.split(' = ')[1], {})
        elif cur is not None and l.startswith('!Sample_') and ' = ' in l: k, v = l[8:].split(' = ', 1); cur.setdefault(k, []).append(v)
    return S


def matrix_table(path, gsms):
    f = gzip.open(path, 'rt', errors='replace')
    for l in f:
        if l.startswith('!series_matrix_table_begin'): break
    head = [x.strip('"') for x in f.readline().rstrip('\n').split('\t')]
    miss = [g for g in gsms if g not in head]; check(not miss, f'{path.name}: {len(miss)} samples not in table, e.g. {miss[:3]}')
    df = pd.read_csv(f, sep='\t', names=head, usecols=[head[0]] + list(gsms), dtype={head[0]: str, **{g: np.float32 for g in gsms}}, comment='!'); f.close()
    return df.set_index(head[0])[list(gsms)]


def by_names(path, cols, sep):
    """Read the id column (the first one) and the named sample columns of a delimited file."""
    with gzip.open(path, 'rt', errors='replace') as f: head = [x.strip().strip('"') for x in f.readline().rstrip('\n\r').split(sep)]; first = f.readline().rstrip('\n\r').split(sep)
    miss = [c for c in cols if c not in head]; check(not miss, f'{path.name}: {len(miss)} columns not found, e.g. {miss[:3]}')
    check(all(head.count(c) == 1 for c in cols), f'{path.name}: a sample column appears twice')
    check(len(first) in (len(head), len(head) - 1), f'{path.name}: header has {len(head)} fields, first row {len(first)}')   # a trailing tab in the header is the second case
    pos = [head.index(c) for c in cols]
    df = pd.read_csv(path, sep=sep, header=None, skiprows=1, usecols=sorted(set([0] + pos)), dtype={0: str, **{p: np.float32 for p in pos}})
    d = df[pos]; d.columns = list(cols); d.index = df[0].astype(str); return d


def platform_genes(gpl, symcol):
    L = [l for l in open(META / f'{gpl}.txt', errors='replace') if l[:1] not in '!#^']
    head = L[0].rstrip('\r\n').split('\t'); i, j = head.index('ID'), head.index(symcol); m = {}
    for l in L[1:]:
        p = l.rstrip('\r\n').split('\t')
        if len(p) > j and p[j].strip(): m[p[i]] = p[j].strip()
    return m


def collapse(df, names, info):
    """Average rows that share a gene name. Rows with no name are not genes and are dropped."""
    names = np.asarray(names, dtype=object); ok = np.array([isinstance(n, str) and n.strip() != '' for n in names])
    info['rows_in_source'] = int(len(df)); info['rows_without_gene_name'] = int((~ok).sum())
    d = df[ok]; n = names[ok]
    if len(set(n)) < len(n): d = d.groupby(n, sort=False).mean().astype(np.float32)
    else: d = d.set_axis(n, axis=0)
    info['rows_after_name_average'] = int(len(d)); return d


def log_rule(df, info, always=False):
    lo, hi = rng_of(df); info['range_before_log'] = [lo, hi]; do = always or hi > 50; info['log2_applied'] = bool(do)
    if do:
        check(lo >= 0, f'negative values ({lo}) in data that needs log2(x+1)'); df = np.log2(df + 1.0).astype(np.float32)
    return df


def keys_checked(g, omic, meta):
    """The GSM in labels.tsv must exist in the source and carry the title given as key."""
    pre = 'rna' if omic == 'mrna' else 'meth'; gs = list(g[f'{pre}_gsm']); ks = list(g[f'{pre}_key'])
    for s, k in zip(gs, ks):
        check(s in meta, f'{omic}: {s} not in source metadata'); check(meta[s]['title'][0] == k, f'{omic}: {s} has title {meta[s]["title"][0]!r}, labels.tsv says {k!r}')
    check(len(set(gs)) == len(gs), f'{omic}: a GSM is used twice')
    return gs, sorted({meta[s]['platform_id'][0] for s in gs})


def described(meta, gs, pattern):
    out = []
    for s in gs:
        h = [d for d in meta[s].get('description', []) if re.fullmatch(pattern, d)]; check(len(h) == 1, f'{s}: {len(h)} descriptions match {pattern}'); out.append(h[0])
    check(len(set(out)) == len(out), 'two samples point to one data column'); return out


def pts(df, patients): d = df.T; d.index = list(patients); return d


# ------------------------------------------------------------------ GEO cohorts. Each returns {omic: (patients x features DataFrame, info)}
def geo_matrix(path, g, omic, gpl=None, symcol=None):
    meta = matrix_meta(path); gs, plat = keys_checked(g, omic, meta); info = {'file': path.name, 'platform': plat}
    check(len(plat) == 1, f'{omic}: more than one platform {plat}')
    df = matrix_table(path, gs)
    if omic == 'mrna':
        m = platform_genes(gpl, symcol); info['range_all_rows'] = rng_of(df); info['gene_names_from'] = f'{gpl} {symcol}'
        df = collapse(df, [m.get(str(i)) for i in df.index], info); df = log_rule(df, info)
    else: info['rows_in_source'] = int(len(df)); info['range_source'] = rng_of(df)
    return pts(df, g.patient), info


def m_berlin_nb(g): return {'mrna': geo_matrix(GEO / 'GSE73517_series_matrix.txt.gz', g, 'mrna', 'GPL16876', 'GeneSymbol'), 'meth': geo_matrix(GEO / 'GSE73515_series_matrix.txt.gz', g, 'meth')}


def m_oslo_lung(g): return {'mrna': geo_matrix(GEO / 'GSE66863_series_matrix.txt.gz', g, 'mrna', 'GPL14550', 'GENE_SYMBOL'), 'meth': geo_matrix(GEO / 'GSE66836_series_matrix.txt.gz', g, 'meth')}


def m_lund_lung(g): return {'mrna': geo_matrix(GEO / 'GSE60645-GPL10558_series_matrix.txt.gz', g, 'mrna', 'GPL10558', 'Symbol'), 'meth': geo_matrix(GEO / 'GSE60645-GPL13534_series_matrix.txt.gz', g, 'meth')}


def m_oslo_cervix(g): return {'mrna': geo_matrix(GEO / 'GSE68339-GPL10558_series_matrix.txt.gz', g, 'mrna', 'GPL10558', 'Symbol'), 'meth': geo_matrix(GEO / 'GSE68339-GPL13534_series_matrix.txt.gz', g, 'meth')}


def m_ucsf_mening(g):
    R = soft_meta(META / 'GSE183653.txt'); M = soft_meta(META / 'GSE183647.txt'); rg, rp = keys_checked(g, 'mrna', R); mg, mp = keys_checked(g, 'meth', M)
    rc = described(R, rg, r'M\d+'); mc = described(M, mg, r'\d+_R\d\dC\d\d')
    a = {'file': 'GSE183653_meningioma_tpm.csv.gz', 'platform': rp, 'column_from': 'GSM description M<number>'}; d = by_names(GEO / a['file'], rc, ','); d = collapse(d, d.index, a); d = log_rule(d, a, always=True)
    b = {'file': 'GSE183647_meningioma_betas.csv.gz', 'platform': mp, 'column_from': 'GSM description Sentrix id'}; e = by_names(GEO / b['file'], mc, ','); b['rows_in_source'] = int(len(e)); b['range_source'] = rng_of(e)
    check(e.index.is_unique, 'repeated probe'); return {'mrna': (pts(d, g.patient), a), 'meth': (pts(e, g.patient), b)}


def baylor_long(s):
    m = re.fullmatch(r'(\d\d)-(\d\d)', s); return f'{m[1]}-01-0{m[2]}' if m else s


def m_baylor_mening(g):
    R = soft_meta(META / 'GSE189672.txt'); rg, rp = keys_checked(g, 'mrna', R); f = GEO / 'GSE189672_RNAseq_raw_counts.csv.gz'
    with gzip.open(f, 'rt') as h: cols = [x.strip('"') for x in h.readline().rstrip().split(',')][1:]
    every = [baylor_long(s['title'][0].replace(' (RNA-seq)', '')) for s in R.values()]
    check(sorted(every) == sorted(cols) and len(set(every)) == len(every), 'Baylor RNA titles and count columns are not one to one')
    # the same short to long id rule is checked on the methylation samples, which carry both forms
    M = matrix_meta(GEO / 'GSE189521_series_matrix.txt.gz'); n_both = 0
    for s in M.values():
        short = s['title'][0].replace(' (methylation)', ''); check(baylor_long(short) in s['description'], f'Baylor id rule fails on {short}: {s["description"]}'); n_both += short != baylor_long(short)
    rc = [baylor_long(R[s]['title'][0].replace(' (RNA-seq)', '')) for s in rg]
    a = {'file': f.name, 'platform': rp, 'column_from': f'title yy-nn read as yy-01-0nn; rule holds on {n_both} methylation samples that carry both forms', 'unit': 'counts per million, gene ids are Ensembl ids'}
    d = by_names(f, rc, ','); a['range_counts'] = rng_of(d); d = (d / d.sum(0) * 1e6).astype(np.float32); d = collapse(d, d.index, a); d = log_rule(d, a, always=True)
    return {'mrna': (pts(d, g.patient), a), 'meth': geo_matrix(GEO / 'GSE189521_series_matrix.txt.gz', g, 'meth')}


def m_magic_mb(g):
    R = matrix_meta(GEO / 'GSE85217_series_matrix.txt.gz'); M = matrix_meta(GEO / 'GSE85212_series_matrix.txt.gz'); rg, rp = keys_checked(g, 'mrna', R); mg, mp = keys_checked(g, 'meth', M)
    rc = list(g.rna_key); mc = [k.replace('_methylation', '') for k in g.meth_key]; check(rc == mc, 'MB: RNA and methylation titles name different samples')
    f = GEO / 'GSE85217_M_exp_763_MB_SubtypeStudy_TaylorLab.txt.gz'
    with gzip.open(f, 'rt', errors='replace') as h: head = h.readline().rstrip('\n').split('\t')
    check(all(head.count(c) == 1 for c in rc), 'MB expression: sample column missing or repeated')
    ens, sym = 'EnsemblGeneID_from_ensemblv77', 'HGNC_symbol_from_ensemblv77'
    t = pd.read_csv(f, sep='\t', quoting=3, usecols=[ens, sym] + rc, dtype={**{c: np.float32 for c in rc}, ens: str, sym: str})
    blank = t[sym].fillna('').str.strip() == ''; names = t[sym].where(~blank, t[ens])
    a = {'file': f.name, 'platform': rp, 'gene_names_from': 'HGNC symbol, Ensembl id when blank', 'rows_named_by_ensembl': int(blank.sum())}
    d = collapse(t[rc], names.to_numpy(), a); d = log_rule(d, a)
    f2 = GEO / 'GSE85212_Methylation_763samples_SubtypeStudy_TaylorLab_beta_values.txt.gz'
    with gzip.open(f2, 'rt') as h: head = h.readline().rstrip('\n').split('\t'); first = h.readline().rstrip('\n').split('\t')
    if len(head) == len(first) - 1: head = ['ID_REF'] + head
    check(len(head) == len(first), 'MB methylation: header and row lengths differ'); check(all(head.count(c) == 1 for c in mc), 'MB methylation: sample column missing or repeated')
    e = pd.read_csv(f2, sep='\t', names=head, skiprows=1, usecols=[head[0]] + mc, dtype={head[0]: str, **{c: np.float32 for c in mc}}).set_index(head[0])[mc]
    b = {'file': f2.name, 'platform': mp, 'rows_in_source': int(len(e)), 'range_source': rng_of(e)}
    check(e.index.is_unique, 'repeated probe'); return {'mrna': (pts(d, g.patient), a), 'meth': (pts(e, g.patient), b)}


def m_jgog_ov(g):
    R = matrix_meta(GEO / 'GSE263083_series_matrix.txt.gz'); M = matrix_meta(GEO / 'GSE263434_series_matrix.txt.gz'); rg, rp = keys_checked(g, 'mrna', R); mg, mp = keys_checked(g, 'meth', M)
    rc = described(R, rg, r'P\d+'); mc = described(M, mg, r'P\d+'); check(rc == mc, 'JGOG: RNA and methylation point to different patients')
    a = {'file': 'GSE263083_gene_tpm.txt.gz', 'platform': rp, 'column_from': 'GSM description P<number>'}; d = by_names(GEO / a['file'], rc, '\t'); d = collapse(d, d.index, a); d = log_rule(d, a, always=True)
    b = {'file': 'GSE263434_Matrix_processed_normalized_beta_values.txt.gz', 'platform': mp}; e = by_names(GEO / b['file'], mc, '\t'); b['rows_in_source'] = int(len(e)); b['range_source'] = rng_of(e)
    check(e.index.is_unique, 'repeated probe'); return {'mrna': (pts(d, g.patient), a), 'meth': (pts(e, g.patient), b)}


# ------------------------------------------------------------------ GDC cohorts
def array_name(n): return '27k' if n < 40000 else '450k' if n < 600000 else 'EPIC' if n < 900000 else 'EPICv2'


def m_gdc(g, cohort):
    man = pd.read_csv(ROOT / 'docs/v231/gdc_manifest.tsv', sep='\t', dtype=str, keep_default_na=False); man = man[man.cohort == cohort]
    check(not man.duplicated(['patient', 'omic']).any(), 'two files for one patient and omic')
    F = {(r['patient'], r['omic']): r for r in man.to_dict('records')}

    def path(r):
        p = RAW / 'gdc' / cohort / r['omic'] / r['file_id']; check(p.exists() and Path(str(p) + '.ok').exists(), f'file not downloaded or not checked: {p}'); return p
    for x in g.itertuples():
        for o, key in (('mrna', x.rna_key), ('meth', x.meth_key)):
            check((x.patient, o) in F and F[x.patient, o]['file_id'] == key, f'{x.patient}: the {o} key is not the manifest file')
    out = {}
    # expression
    cols, names, ids = [], None, None
    for x in g.itertuples():
        t = pd.read_csv(path(F[x.patient, 'mrna']), sep='\t', comment='#', usecols=['gene_id', 'gene_name', 'tpm_unstranded']); t = t[~t.gene_id.str.startswith('N_')]
        if ids is None: ids, names = t.gene_id.to_numpy(), t.gene_name.to_numpy()
        check(np.array_equal(ids, t.gene_id.to_numpy()), f'{x.patient}: gene list differs'); cols.append(t.tpm_unstranded.to_numpy(np.float32))
    a = {'file': 'GDC STAR counts, tpm_unstranded', 'platform': ['RNA-seq']}; d = log_rule(pd.DataFrame(np.column_stack(cols), index=ids), a, always=True); d = collapse(d, names, a); out['mrna'] = (pts(d, g.patient), a)
    a['patients_with_rna_and_meth_from_same_sample'] = int(sum(F[p, 'mrna']['sample'] == F[p, 'meth']['sample'] for p in g.patient))
    # methylation: probes present in every file of the cohort, so on every array type used
    S, shared, union, types, n_suffix = [], None, set(), [], 0
    for x in g.itertuples():
        t = pd.read_csv(path(F[x.patient, 'meth']), sep='\t', header=None, names=['p', 'b'], dtype={'p': str, 'b': np.float32}); kind = array_name(len(t))
        v2 = bool(t.p.str.match(r'^(?:cg|ch)\d+_[A-Z]{2}\d+$').any()); check(kind == 'EPICv2' or not v2, f'{x.patient}: probe suffixes in a file of {len(t)} lines')   # GDC may give EPIC v2 files with suffixes already removed
        n_suffix += v2
        if v2: t['p'] = t.p.str.replace(r'_[A-Z]{2}\d+$', '', regex=True); s = t.groupby('p', sort=False).b.mean().astype(np.float32)
        else: check(t.p.is_unique, f'{x.patient}: repeated probe'); s = t.set_index('p').b
        types.append(kind); S.append(s); union |= set(s.index); shared = s.index if shared is None else shared.intersection(s.index)
    shared = shared.sort_values(); e = np.column_stack([s.reindex(shared).to_numpy(np.float32) for s in S])
    b = {'file': 'GDC SeSAMe beta values', 'platform': sorted(set(types)), 'array_types': {k: types.count(k) for k in sorted(set(types))}, 'manifest_platform': {str(k): int(v) for k, v in man[man.omic == 'meth'].platform.value_counts().items()},
         'rows_in_source': len(union), 'probes_on_every_array': int(len(shared)), 'files_with_probe_suffixes': int(n_suffix)}
    out['meth'] = (pd.DataFrame(e.T, index=list(g.patient), columns=shared), b)
    # miRNA
    have = [p for p in g.patient if (p, 'mirna') in F]
    if have:
        cols, names = {}, None
        for p in have:
            t = pd.read_csv(path(F[p, 'mirna']), sep='\t', usecols=['miRNA_ID', 'reads_per_million_miRNA_mapped'])
            if names is None: names = t.miRNA_ID.to_numpy()
            check(np.array_equal(names, t.miRNA_ID.to_numpy()), f'{p}: miRNA list differs'); cols[p] = t.reads_per_million_miRNA_mapped.to_numpy(np.float32)
        m = np.column_stack([cols.get(p, np.full(len(names), np.nan, np.float32)) for p in g.patient])
        c = {'file': 'GDC miRNA, reads per million', 'platform': ['miRNA-seq'], 'patients_with_mirna': len(have), 'rows_in_source': int(len(names))}
        d = log_rule(pd.DataFrame(m, index=names, columns=list(g.patient)), c, always=True); out['mirna'] = (pts(d, g.patient), c)
    return out


# ------------------------------------------------------------------ CBTN (R reads the .rds files)
def m_pbta(g):
    P = RAW / 'pbta'; h = pd.read_csv(P / 'histologies.tsv', sep='\t', dtype=str, low_memory=False); check(h.Kids_First_Biospecimen_ID.is_unique, 'histologies: repeated biospecimen id'); h = h.set_index('Kids_First_Biospecimen_ID')
    for x in g.itertuples():
        for key, strat in ((x.rna_key, 'RNA-Seq'), (x.meth_key, 'Methylation')):
            check(key in h.index, f'{key} not in histologies'); r = h.loc[key]; check(r.Kids_First_Participant_ID == x.patient and r.experimental_strategy == strat, f'{key}: patient or strategy does not match {x.patient} {strat}')
    check(g.rna_key.is_unique and g.meth_key.is_unique, 'a biospecimen is used twice')
    R = h.loc[list(g.rna_key)]; M = h.loc[list(g.meth_key)]; cnt = lambda s: {str(k): int(v) for k, v in s.value_counts(dropna=False).items()}
    facts = {'rna_library': cnt(R.RNA_library), 'composition_rna': cnt(R.composition), 'composition_meth': cnt(M.composition), 'same_sample_id': int((R.sample_id.to_numpy() == M.sample_id.to_numpy()).sum())}
    tmp = OUT / 'tmp'; tmp.mkdir(parents=True, exist_ok=True); out = {}
    for omic, rds, keys in (('mrna', 'gene-expression-rsem-tpm-collapsed.rds', list(g.rna_key)), ('meth', 'methyl-beta-values.rds', list(g.meth_key))):
        pre = tmp / f'pbta_{omic}'
        if not Path(f'{pre}.ok').exists():
            Path(f'{pre}.want').write_text('\n'.join(keys) + '\n'); subprocess.run(['bash', '-lc', f'module load {RMOD} && Rscript "$@"', 'r', str(Path(__file__).resolve().parent / 'extract_pbta_v231.R'), str(P / rds), f'{pre}.want', str(pre)], check=True)
        cols = Path(f'{pre}.cols').read_text().rstrip('\n').split('\n'); rows = Path(f'{pre}.rows').read_text().rstrip('\n').split('\n'); check(cols == keys, f'{omic}: R returned other columns')
        v = np.fromfile(f'{pre}.bin', dtype=np.float32).reshape(len(keys), len(rows)).T; d = pd.DataFrame(v, index=rows, columns=keys)
        info = {'file': rds, 'r_object': Path(f'{pre}.info').read_text().strip()}
        if omic == 'mrna': info['platform'] = ['RNA-seq']; info.update(facts); d = collapse(d, d.index, info); d = log_rule(d, info, always=True)
        else:
            # the source table lists most probe ids twice, one copy empty for every wanted sample; the 20% rule drops the empty copy, and final_rules then checks that no id is left twice
            info['probe_ids_listed_twice_in_source'] = int(d.index.value_counts().gt(1).sum()); info['rows_empty_for_every_patient'] = int(np.isnan(v).all(1).sum()); info['rows_in_source'] = int(len(d)); info['platform'] = 'array type not given in histologies.tsv'; info['range_source'] = rng_of(d)
            na = np.isnan(v).mean(0); info['share_missing_per_sample_quantiles_0_25_50_75_100'] = [float(q) for q in np.quantile(na, [0, .25, .5, .75, 1])]
        out[omic] = (pts(d, g.patient), info)
    return out


# ------------------------------------------------------------------ common rules and saving
def final_rules(df, info):
    """Drop features missing in more than 20% of patients and features with one value only. No label is used."""
    X = df.to_numpy(dtype=np.float32); check(not np.isinf(X).any(), 'infinite value'); keep_m = np.zeros(X.shape[1], bool); keep_v = np.zeros(X.shape[1], bool)
    for c0 in range(0, X.shape[1], 50000):
        A = X[:, c0:c0 + 50000]; fin = ~np.isnan(A); keep_m[c0:c0 + 50000] = (1 - fin.mean(0)) <= MISS
        keep_v[c0:c0 + 50000] = np.where(fin, A, -np.inf).max(0) > np.where(fin, A, np.inf).min(0)
    info['features_before_rules'] = int(X.shape[1]); info['dropped_missing_over_20pct'] = int((~keep_m).sum()); info['dropped_one_value'] = int((keep_m & ~keep_v).sum())
    keep = keep_m & keep_v; X = np.ascontiguousarray(X[:, keep]); info['features_after_rules'] = int(keep.sum()); check(keep.sum() > 0, 'no feature left')
    check(df.columns[keep].is_unique, 'a feature name is left twice after the rules')
    info['value_range'] = [float(np.nanmin(X)), float(np.nanmax(X))]; info['share_missing'] = float(np.isnan(X).mean()); info['patients_all_missing'] = int(np.isnan(X).all(1).sum())
    return X, np.asarray(df.columns[keep], dtype=str)


def main(cohort):
    t0 = time.time(); lab = pd.read_csv(ROOT / 'docs/v231/labels.tsv', sep='\t', dtype=str, keep_default_na=False); g = lab[lab.cohort == cohort].reset_index(drop=True)
    check(len(g) > 0, f'no rows for {cohort} in labels.tsv'); g = g[(g.type != '') | (g.grade != '') | (g.extent != '')].reset_index(drop=True)
    for c in ('patient', 'rna_key', 'meth_key'): check(g[c].is_unique and (g[c] != '').all(), f'labels.tsv: blank or repeated {c}')
    blocks = m_gdc(g, cohort) if cohort in GDC else globals()[f'm_{cohort}'](g)
    store = {'patients': np.asarray(g.patient, dtype=str)}; rep = {'cohort': cohort, 'patients_asked': int(len(g)), 'patients_found': int(len(g)), 'omics': {}}
    for o, (df, info) in blocks.items():
        check(list(df.index) == list(g.patient), f'{o}: patient order'); X, f = final_rules(df, info)
        if o != 'mirna': check(info['patients_all_missing'] == 0, f'{o}: a patient has no value at all')
        if o == 'meth': check(info['value_range'][0] >= 0 and info['value_range'][1] <= 1, f'meth values outside 0 to 1: {info["value_range"]}')
        info['sha256_X'] = sha(X); info['sha256_f'] = hashlib.sha256('\n'.join(f).encode()).hexdigest(); store[f'{o}_X'] = X; store[f'{o}_f'] = f; rep['omics'][o] = info
        print(cohort, o, X.shape, info['value_range'], round(info['share_missing'], 4), flush=True)
    rep['labels_sha256'] = hashlib.sha256((ROOT / 'docs/v231/labels.tsv').read_bytes()).hexdigest()
    rep['meta_files_sha256'] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(META.glob('*.txt'))}
    rep['host'] = platform.node(); rep['seconds'] = round(time.time() - t0)
    OUT.mkdir(parents=True, exist_ok=True); DOC.mkdir(parents=True, exist_ok=True); tmp = OUT / f'{cohort}.tmp.npz'; np.savez(tmp, **store); tmp.replace(OUT / f'{cohort}.npz')
    (DOC / f'{cohort}.json').write_text(json.dumps(rep, indent=1, default=str)); print(cohort, 'done', rep['seconds'], 's', flush=True)


if __name__ == '__main__':
    main(sys.argv[1])
