#!/usr/bin/env python3
"""v231: one open GDC file per patient and omic. Metadata only, no data value is read.
Rule: tumor samples that are not recurrent and not cell lines; RNA and methylation from the same sample when one exists;
then the lowest sample id, then the lowest file id. miRNA from the RNA sample if present, else any allowed sample of the patient."""
import json, sys, csv, urllib.request, collections
from concurrent.futures import ThreadPoolExecutor
def post(ep, pl):
    r = urllib.request.Request('https://api.gdc.cancer.gov/' + ep, data=json.dumps(pl).encode(), headers={'Content-Type': 'application/json', 'User-Agent': 'generic-client'})
    return json.load(urllib.request.urlopen(r, timeout=120))
P = {'target_aml': 'TARGET-AML', 'target_wt': 'TARGET-WT', 'target_nbl': 'TARGET-NBL', 'htmcp_cesc': 'CGCI-HTMCP-CC', 'cptac_skin': 'CPTAC-3'}
DT = {'mrna': 'Gene Expression Quantification', 'meth': 'Methylation Beta Value', 'mirna': 'miRNA Expression Quantification'}
FL = 'file_id,file_name,md5sum,file_size,platform,analysis.workflow_type,cases.submitter_id,cases.primary_site,cases.samples.submitter_id,cases.samples.sample_type,cases.samples.tissue_type'
def get(a):
    c, o = a; out = []; frm = 0
    f = [('cases.project.project_id', P[c]), ('data_type', DT[o]), ('access', 'open')] + ([('cases.primary_site', 'Skin')] if c == 'cptac_skin' else [])
    while True:
        r = post('files', {'filters': {'op': 'and', 'content': [{'op': 'in', 'content': {'field': k, 'value': [v]}} for k, v in f]}, 'fields': FL, 'size': 1000, 'from': frm, 'format': 'json'})['data']
        for h in r['hits']:
            if len(h['cases']) != 1: continue
            for s in h['cases'][0].get('samples', []):
                st = s.get('sample_type') or ''
                if 'Normal' in st or s.get('tissue_type') == 'Normal' or 'Recurrent' in st or 'Cell Line' in st or 'Post' in st: continue
                out.append(dict(cohort=c, omic=o, patient=h['cases'][0]['submitter_id'], sample=s['submitter_id'], sample_type=st, file_id=h['file_id'], file_name=h['file_name'], md5=h['md5sum'], size=h['file_size'], platform=h.get('platform') or '', workflow=(h.get('analysis') or {}).get('workflow_type', '')))
        frm += 1000
        if frm >= r['pagination']['total']: return out
with ThreadPoolExecutor(6) as ex: R = [x for l in ex.map(get, [(c, o) for c in P for o in DT]) for x in l]
rows = []
for c in P:
    D = collections.defaultdict(lambda: collections.defaultdict(list))
    for x in R:
        if x['cohort'] == c: D[x['patient']][x['omic']].append(x)
    both = 0; same = 0
    for p, d in sorted(D.items()):
        if not d['mrna'] or not d['meth']: continue
        both += 1; sh = {x['sample'] for x in d['mrna']} & {x['sample'] for x in d['meth']}; same += bool(sh); k = lambda x: (x['sample'] not in sh, x['sample'], x['file_id'])
        a, b = min(d['mrna'], key=k), min(d['meth'], key=k); rows += [a, b]
        if d['mirna']: rows.append(min(d['mirna'], key=lambda x: (x['sample'] != a['sample'], x['sample'], x['file_id'])))
    S = [x for x in rows if x['cohort'] == c]; C = lambda o, f: dict(collections.Counter(x[f] for x in S if x['omic'] == o))
    print(c, 'patients', both, 'same sample', same, '\n  meth platform', C('meth', 'platform'), '\n  mrna workflow', C('mrna', 'workflow'), '\n  mirna', sum(x['omic'] == 'mirna' for x in S), C('mirna', 'platform'), '\n  sample types', C('mrna', 'sample_type'), '\n  GB', round(sum(x['size'] for x in S) / 1e9, 2))
with open(sys.argv[1], 'w', newline='') as f: w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
print(len(rows), 'files')
