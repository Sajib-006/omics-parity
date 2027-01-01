import re, collections
def load(f):
    S = []; cur = None
    for l in open(f, errors='replace'):
        l = l.rstrip('\n')
        if l.startswith('^SAMPLE'): cur = collections.defaultdict(list); S.append(cur)
        elif cur is not None and l.startswith('!Sample_') and ' = ' in l: k, v = l[8:].split(' = ', 1); cur[k].append(v)
    for s in S: s['c'] = dict(v.split(': ', 1) for v in s['characteristics_ch1'] if ': ' in v)
    return S
T = lambda s: s['title'][0]; n = lambda s: re.search(r'\d+', T(s)).group()
C = lambda L, k: dict(collections.Counter(s['c'].get(k) for s in L))
# Oslo lung
R = {n(s): s for s in load('GSE66863.txt')}; M = {n(s): s for s in load('GSE66836.txt') if s['c'].get('tissue') == 'Tumor'}; b = [R[i] for i in R if i in M]
agree = sum(R[i]['c']['gender'] == M[i]['c']['gender'] for i in R if i in M); print('Oslo lung both', len(b), 'sex agrees', agree, C(b, 'Stage'), C(b, 'smoking'))
# Lund
R = {T(s).split('_')[0]: s for s in load('GSE60644.txt')}; A = load('GSE60645.txt'); M = {T(s).split('_')[0]: s for s in A if s['c'].get('disease state') == 'lung carcinomas'}; b = [R[i] for i in R if i in M]; print('Lund both', len(b), C(b, 'histological subtype'))
# UCSF meningioma
R = {n(s): s for s in load('GSE183653.txt')}; M = {n(s): s for s in load('GSE183647.txt') if T(s).startswith('UCSF')}; b = [R[i] for i in R if i in M]; print('UCSF both', len(b), C(b, 'grade'), 'grade agrees', sum(R[i]['c']['grade'] == M[i]['c']['grade'] for i in R if i in M), 'age agrees', sum(R[i]['c'].get('age') == M[i]['c'].get('age') for i in R if i in M))
# Baylor
R = {T(s).split()[0] for s in load('GSE189672.txt')}; M = {T(s).split()[0] for s in load('GSE189521.txt')}; print('Baylor both', len(R & M)); s = load('GSE189672.txt')[0]; print({k: v for k, v in s.items() if k not in ('data_processing',)}.keys(), s.get('description'))
# NB
R = load('GSE73517.txt'); M = load('GSE73515.txt'); k = ['inss stage', 'current risk category', 'age at diagnosis', 'mycn status', '1p status', '11q status', '17q status']; print('NB both', len(R), 'clinical fields agree by number', sum(all(a['c'].get(x) == b['c'].get(x) for x in k) for a, b in zip(R, M)))
# Medulloblastoma
R = {T(s) for s in load('GSE85217.txt')}; M = {T(s).replace('_methylation', '') for s in load('GSE85212.txt')}; print('MB both', len(R & M))
# Oslo2
A = load('GSE58215.txt'); print('GSE58215 types', collections.Counter((s['molecule_ch1'][0], s['platform_id'][0]) for s in A)); B = load('GSE84207.txt'); print(dict(B[0]).keys()); print(B[0].get('description'), B[0]['source_name_ch1'], B[0].get('supplementary_file'), B[0]['platform_id'], A[0].get('description'))
# Ependymoma
A = load('GSE64415.txt'); B = load('GSE65362.txt'); print(A[0].get('description'), A[0].get('supplementary_file'), B[0].get('description'), B[0].get('source_name_ch1'), A[5].get('source_name_ch1'), collections.Counter(s['platform_id'][0] for s in B))
