#!/usr/bin/env python3
"""v231: patient label and pairing table. Labels and sample ids only. Same label rules as the count script; class counts are checked against the plan.
Run in the folder that holds geo/, lab/ and clin/. usage: make_labels_v231.py OUT.tsv MANIFEST.tsv"""
import collections, csv, sys, json, warnings; warnings.filterwarnings('ignore')
OUT, MAN = sys.argv[1:3]; import openpyxl, pandas as pd
exec(open('overlap.py').read().split('# Oslo lung')[0].replace("open(f,", "open('geo/' + f,")); exec(open('sup.py').read().split("for p, fs in")[0])
Cc = collections.Counter; rows = []; acc = lambda s: s['geo_accession'][0]; pl = lambda S, g: [s for s in S if s['platform_id'][0] == g]
def uniq(S, key):
    D = {}
    for s in S: k = key(s); assert k not in D, ('duplicate id', k); D[k] = s
    return D
def pair(coh, R, M, lab, same=()):
    b = sorted(set(R) & set(M)); bad = [i for i in b if any(R[i]['c'].get(a) != M[i]['c'].get(c) for a, c in same)]; print(coh, 'pairs', len(b), 'field mismatch', len(bad), 'fields', same)
    assert not bad, (len(bad), bad[:5])
    for i in b: rows.append(dict(cohort=coh, patient=str(i), rna_key=T(R[i]), meth_key=T(M[i]), rna_gsm=acc(R[i]), meth_gsm=acc(M[i]), **lab(i, R[i], M[i])))
G = lambda *f: [s for x in f for s in load(x + '.txt')]; three = lambda v: 'III-IV' if v[0] in '34' else 'I-II'
pair('ucsf_mening', uniq(G('GSE183653'), n), uniq([s for s in G('GSE183647') if T(s).startswith('UCSF')], n), lambda i, r, m: dict(grade={'1': '1', '2': '2-3', '3': '2-3'}.get(r['c']['grade'])), [('grade', 'grade'), ('age', 'age')])
W = list(openpyxl.load_workbook('lab/baylor.xlsx', data_only=True).worksheets[0].iter_rows(values_only=True)); h = W[2]; D = {str(r[0]): dict(zip(h, r)) for r in W[3:] if r[0]}
f0 = lambda s: T(s).split()[0]; pair('baylor_mening', uniq(G('GSE189672'), f0), uniq(G('GSE189521'), f0), lambda i, r, m: dict(grade={'WHO I': '1', 'WHO II': '2'}.get(D.get(i, {}).get('WHO grade'))))
q = ['inss stage', 'current risk category', 'age at diagnosis', 'mycn status', '1p status', '11q status', '17q status']; pair('berlin_nb', uniq(G('GSE73517'), n), uniq(G('GSE73515'), n), lambda i, r, m: dict(extent='4' if r['c']['inss stage'] == '4' else 'other'), [(k, k) for k in q])
pair('oslo_lung', uniq(G('GSE66863'), n), uniq([s for s in G('GSE66836') if s['c'].get('tissue') == 'Tumor'], n), lambda i, r, m: dict(extent='I' if r['c']['Stage'] in ('Ia', 'Ib') else 'II-IV'), [('gender', 'gender')])
u = lambda s: T(s).split('_')[0]; pair('lund_lung', uniq(G('GSE60644'), u), uniq([s for s in pl(G('GSE60645'), 'GPL13534') if s['c'].get('disease state') == 'lung carcinomas'], u), lambda i, r, m: dict(type='AC' if r['c']['histological subtype'] == 'AC' else 'other'))
W = list(openpyxl.load_workbook('lab/cav_mmc2.xlsx', data_only=True, read_only=True).worksheets[0].iter_rows(values_only=True)); h = [str(x) for x in W[1]]; D = {r[0]: dict(zip(h, r)) for r in W[2:]}
pair('magic_mb', uniq(G('GSE85217'), T), uniq(G('GSE85212'), lambda s: T(s).replace('_methylation', '')), lambda i, r, m: dict(type={'Classic': 'classic', 'Desmoplastic': 'desmo/MBEN', 'MBEN': 'desmo/MBEN', 'LCA': 'LCA'}.get(D[i]['histology']), extent={'0': 'M0', '1': 'M+'}.get(str(D[i]['Met status (1 Met, 0 M0)']))) if i in D else {}, [('subgroup', 'subgroup')])
S = G('GSE263455'); hi = 'histology iti'; pair('jgog_ov', uniq(pl(S, 'GPL24676'), T), uniq(pl(S, 'GPL21145'), T), lambda i, r, m: dict(type='serous' if r['c'][hi] == 'Serous carcinoma' else 'other'), [(hi, 'histology_iti'), ('histology cpr', 'histology_cpr'), ('assigned cluster', 'assigned_cluster')])
S = G('GSE68339'); pid = lambda s: re.search(r'P-\d+', T(s)).group(); pair('oslo_cervix', uniq(pl(S, 'GPL10558'), pid), uniq([s for s in pl(S, 'GPL13534')], pid), lambda i, r, m: dict(extent='I-II' if r['c']['figo stage'][0] in '12' else 'III-IV'), [('figo stage', 'figo stage')])
# CBTN: stranded library, no cell lines, RNA and methylation from the same tumor sample, one per patient (lowest ids)
d = pd.read_csv('lab/hist.tsv', sep='\t', dtype=str, low_memory=False); d = d[(d.cohort == 'PBTA') & (d.sample_type == 'Tumor') & d.tumor_descriptor.isin(['Initial CNS Tumor', 'Primary Tumor', 'Diagnosis']) & ~d.composition.fillna('').str.contains('Cell')].sort_values('Kids_First_Biospecimen_ID')
r = d[(d.experimental_strategy == 'RNA-Seq') & (d.RNA_library == 'stranded')]; mm = d[d.experimental_strategy == 'Methylation'].drop_duplicates('sample_id').set_index('sample_id'); r = r[r.sample_id.isin(mm.index)].drop_duplicates('Kids_First_Participant_ID')
ty = {'Medulloblastoma': 'MB', 'Ependymoma': 'EPN', 'Atypical Teratoid Rhabdoid Tumor (ATRT)': 'ATRT', 'Craniopharyngioma': 'CRANIO'}; gr = {'Low-grade glioma/astrocytoma (WHO grade I/II)': 'LGG', 'High-grade glioma/astrocytoma (WHO grade III/IV)': 'HGG'}
for _, x in r.iterrows():
    assert mm.loc[x.sample_id].Kids_First_Participant_ID == x.Kids_First_Participant_ID
    rows.append(dict(cohort='pbta', patient=x.Kids_First_Participant_ID, rna_key=x.Kids_First_Biospecimen_ID, meth_key=mm.loc[x.sample_id].Kids_First_Biospecimen_ID, type=ty.get(x.pathology_diagnosis), grade=gr.get(x.pathology_diagnosis)))
# GDC
X = list(csv.DictReader(open(MAN), delimiter='\t')); H = collections.defaultdict(dict)
for x in X: H[x['cohort'], x['patient']][x['omic']] = x
def clin(fs):
    D = {}
    for f in fs:
        for r in tab(f'clin/{f}.xlsx'): D.setdefault(r['TARGET USI'], r)
    return D
def gdcrows(coh, D, lab, prim=True):
    for (c, p), o in sorted(H.items()):
        if c == coh and p in D and (not prim or 'Primary' in o['mrna']['sample_type']): rows.append(dict(cohort=coh, patient=p, rna_key=o['mrna']['file_id'], meth_key=o['meth']['file_id'], **lab(D[p])))
gdcrows('target_aml', clin(['aml_disc', 'aml_val', 'aml_low', 'aml_1031']), lambda h: dict(type=h.get('FAB Category') if h.get('FAB Category') in ('M1', 'M2', 'M4', 'M5') else None, extent={'Yes': 'yes', 'No': 'no'}.get(h.get('CNS disease'))))
gdcrows('target_wt', clin(['wt_disc', 'wt_val']), lambda h: dict(type=h['Histologic Classification of Primary Tumor'], extent='I-II' if h['Stage'] in ('I', 'II') else 'III-IV'))
gdcrows('target_nbl', clin(['nbl_disc', 'nbl_val']), lambda h: dict(type={'Favorable': 'fav', 'Unfavorable': 'unfav'}.get(h['Histology']), extent='4' if h['INSS Stage'] == 'Stage 4' else 'other'))
F = 'primary_diagnosis tumor_grade ajcc_pathologic_stage figo_stage'.split()
def gclin(p): return {h['submitter_id']: (h.get('diagnoses') or [{}])[0] for h in post('cases', {'filters': {'op': 'in', 'content': {'field': 'project.project_id', 'value': [p]}}, 'fields': 'submitter_id,' + ','.join('diagnoses.' + f for f in F), 'size': 4000, 'format': 'json'})['data']['hits']}
rom = lambda s: None if not s or not s.startswith('Stage ') else ('IV' if s[6:].startswith('IV') else 'III' if s[6:].startswith('III') else 'II' if s[6:].startswith('II') else 'I' if s[6:].startswith('I') else None); st = lambda s: {'I': 'I-II', 'II': 'I-II', 'III': 'III-IV', 'IV': 'III-IV'}.get(rom(s))
gdcrows('htmcp_cesc', gclin('CGCI-HTMCP-CC'), lambda h: dict(type='non' if 'nonkerat' in (h.get('primary_diagnosis') or '') else 'kerat' if 'keratinizing' in (h.get('primary_diagnosis') or '') else None, grade={'G1': 'G1-2', 'G2': 'G1-2', 'G3': 'G3'}.get(h.get('tumor_grade')), extent=st(h.get('figo_stage'))))
gdcrows('cptac_skin', gclin('CPTAC-3'), lambda h: dict(extent=st(h.get('ajcc_pathologic_stage'))))
L = pd.DataFrame(rows).fillna(''); L = L[(L.type != '') | (L.grade != '') | (L.extent != '')]; assert not L.duplicated(['cohort', 'patient']).any()
for f in ('type', 'grade', 'extent'): L['main_' + f] = [int(v != '' and not (c == 'target_nbl' and f == 'extent')) for v, c in zip(L[f], L.cohort)]
exp = {(t['cohort'], t['family']): t['classes'] for t in json.load(open('counts_v231.json')) if t['cohort'] in set(L.cohort)}; exp['pbta', 'type'] = dict(MB=99, EPN=66, CRANIO=29, ATRT=23); exp['pbta', 'grade'] = dict(LGG=193, HGG=55); bad = 0; nt = 0
for (c, f), e in exp.items():
    got = dict(Cc(v for v in L[L.cohort == c][f] if v)); ok = sorted(got.values()) == sorted(e.values()); bad += not ok; main = not (c, f) == ('target_nbl', 'extent'); nt += main; print('ok ' if ok else 'DIFFERENT', c, f, got, '' if ok else ('plan', e), '' if main else 'secondary')
x = L[L.cohort == 'target_nbl']; y = x[x.type != '']; print('NBL histology and stage agree', ((y.type == 'unfav') == (y.extent == '4')).sum(), 'of', len(y))
L['main'] = L.main_type + L.main_grade + L.main_extent > 0; print('main tasks', nt, 'cohorts', L[L.main].cohort.nunique(), 'patients', int(L.main.sum()), 'different counts', bad)
cols = ['cohort', 'patient', 'rna_key', 'meth_key', 'rna_gsm', 'meth_gsm', 'type', 'grade', 'extent', 'main_type', 'main_grade', 'main_extent']; L[cols].to_csv(OUT, sep='\t', index=False)
