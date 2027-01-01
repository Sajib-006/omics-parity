#!/usr/bin/env python3
"""v231 secondary sets: the six CPTAC stage cohorts. Writes the GDC file list and the label rows. Metadata only, no data value is read.
Who belongs: the rule of the count script (RNA and methylation on a primary sample, primary site, lung split by diagnosis, stage I-II / III-IV).
Which file: the rule of gdc_manifest_v231.py, with RNA kept to the bulk STAR count files. Usage: python3 manifest_sec_v231.py MANIFEST.tsv LABELS.tsv"""
import sys, csv, json, urllib.request, collections
from concurrent.futures import ThreadPoolExecutor

def post(ep, pl):
    r = urllib.request.Request('https://api.gdc.cancer.gov/' + ep, data=json.dumps(pl).encode(), headers={'Content-Type': 'application/json', 'User-Agent': 'generic-client'})
    return json.load(urllib.request.urlopen(r, timeout=180))

COH = {'cptac_kidney': ('Kidney', None), 'cptac_uterus': ('Uterus, NOS', None), 'cptac_stomach': ('Stomach', None), 'cptac_pancreas': ('Pancreas', None),
       'cptac_bronchus_adeno': ('Bronchus and lung', 'Adenocarcinoma, NOS'), 'cptac_bronchus_squam': ('Bronchus and lung', 'Squamous cell carcinoma, NOS')}
DT = {'mrna': 'Gene Expression Quantification', 'meth': 'Methylation Beta Value', 'mirna': 'miRNA Expression Quantification'}
FL = 'file_id,file_name,md5sum,file_size,platform,analysis.workflow_type,cases.submitter_id,cases.primary_site,cases.samples.submitter_id,cases.samples.sample_type,cases.samples.tissue_type'


def files(o):
    out, frm = [], 0
    f = [('cases.project.project_id', 'CPTAC-3'), ('data_type', DT[o]), ('access', 'open')]
    while True:
        r = post('files', {'filters': {'op': 'and', 'content': [{'op': 'in', 'content': {'field': k, 'value': [v]}} for k, v in f]}, 'fields': FL, 'size': 2000, 'from': frm, 'format': 'json'})['data']
        out += r['hits']; frm += 2000
        if frm >= r['pagination']['total']: return out


with ThreadPoolExecutor(3) as ex: F = dict(zip(DT, ex.map(files, DT)))


def primary(o):   # as cases() + prim() of the count script
    d = collections.defaultdict(set)
    for h in F[o]:
        for c in h.get('cases', []):
            for s in c.get('samples', []):
                if 'Normal' not in s.get('sample_type', '') and s.get('tissue_type') != 'Normal': d[c['submitter_id']].add(s.get('sample_type'))
    return {c for c, t in d.items() if any('Primary' in str(x) for x in t)}


two = primary('mrna') & primary('meth')
H = post('cases', {'filters': {'op': 'in', 'content': {'field': 'project.project_id', 'value': ['CPTAC-3']}}, 'fields': 'submitter_id,primary_site,diagnoses.primary_diagnosis,diagnoses.ajcc_pathologic_stage', 'size': 4000, 'format': 'json'})['data']['hits']
rom = lambda s: None if not s or not s.startswith('Stage ') else ('IV' if s[6:].startswith('IV') else 'III' if s[6:].startswith('III') else 'II' if s[6:].startswith('II') else 'I' if s[6:].startswith('I') else None)
ST = {'I': 'I-II', 'II': 'I-II', 'III': 'III-IV', 'IV': 'III-IV'}
lab = {}
for h in H:
    d = (h.get('diagnoses') or [{}])[0]; y = ST.get(rom(d.get('ajcc_pathologic_stage')))
    for c, (site, dx) in COH.items():
        if h['submitter_id'] in two and h['primary_site'] == site and (dx is None or d.get('primary_diagnosis') == dx) and y: lab[c, h['submitter_id']] = y

# one file per patient and omic, rule of gdc_manifest_v231.py
rows, missing = [], []
for c in COH:
    D = collections.defaultdict(lambda: collections.defaultdict(list))
    for o in DT:
        for h in F[o]:
            if len(h['cases']) != 1: continue
            p = h['cases'][0]['submitter_id']
            if o == 'mrna' and (h.get('analysis') or {}).get('workflow_type') != 'STAR - Counts': continue   # GDC also lists single-cell files under the same data type
            if (c, p) not in lab: continue
            for s in h['cases'][0].get('samples', []):
                st = s.get('sample_type') or ''
                if 'Normal' in st or s.get('tissue_type') == 'Normal' or 'Recurrent' in st or 'Cell Line' in st or 'Post' in st: continue
                D[p][o].append(dict(cohort=c, omic=o, patient=p, sample=s['submitter_id'], sample_type=st, file_id=h['file_id'], file_name=h['file_name'], md5=h['md5sum'], size=h['file_size'], platform=h.get('platform') or '', workflow=(h.get('analysis') or {}).get('workflow_type', '')))
    for p in sorted(p for k, p in lab if k == c):
        d = D[p]
        if not d['mrna'] or not d['meth']: missing.append((c, p, 'mrna' if not d['mrna'] else 'meth')); continue
        sh = {x['sample'] for x in d['mrna']} & {x['sample'] for x in d['meth']}; k = lambda x: (x['sample'] not in sh, x['sample'], x['file_id'])
        a, b = min(d['mrna'], key=k), min(d['meth'], key=k); rows += [a, b]
        if d['mirna']: rows.append(min(d['mirna'], key=lambda x: (x['sample'] != a['sample'], x['sample'], x['file_id'])))

with open(sys.argv[1], 'w', newline='') as f: w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
M = {(r['cohort'], r['patient'], r['omic']): r for r in rows}
with open(sys.argv[2], 'w', newline='') as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(['cohort', 'patient', 'rna_key', 'meth_key', 'type', 'grade', 'extent', 'receptor', 'methclass'])
    for (c, p), y in sorted(lab.items()):
        if (c, p, 'mrna') in M: w.writerow([c, p, M[c, p, 'mrna']['file_id'], M[c, p, 'meth']['file_id'], '', '', y, '', ''])
for c in COH:
    S = [r for r in rows if r['cohort'] == c]; n = sum(r['omic'] == 'mrna' for r in S)
    same = sum(M[c, r['patient'], 'meth']['sample'] == r['sample'] for r in S if r['omic'] == 'mrna')
    C = lambda o, k: dict(collections.Counter(r[k] for r in S if r['omic'] == o))
    print(c, 'counted', sum(k == c for k, _ in lab), dict(collections.Counter(y for (k, _), y in lab.items() if k == c)), 'with files', n, 'same sample', same,
          '| mirna', sum(r['omic'] == 'mirna' for r in S), '| sample types', C('mrna', 'sample_type'), C('meth', 'sample_type'), '| meth', C('meth', 'platform'), '| workflow', C('mrna', 'workflow'))
print('counted but no allowed file', len(missing), collections.Counter((c, o) for c, _, o in missing))
