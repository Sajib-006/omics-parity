#!/usr/bin/env python3
"""v231 secondary sets: patient label and pairing table, docs/v231/labels_sec.tsv. It holds patient-level labels, so it never goes into git.
CPTAC rows come from manifest_sec_v231.py. METABRIC labels follow count_e1_v231.py. CBTN methylation class uses the sample filter of make_labels_v231.py.
Usage at the project root on ARC: python labels_sec_v231.py CPTAC_LABELS.tsv"""
import sys, tarfile, io, hashlib, collections
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]; MB = ROOT / 'data/transfer_v220/raw/metabric'; DOC = ROOT / 'docs/v231'
COLS = ['cohort', 'patient', 'rna_key', 'meth_key', 'type', 'grade', 'extent', 'receptor', 'methclass']
TAR = tarfile.open(MB / 'brca_metabric.tar.gz')


def table(name, **k):
    return pd.read_csv(io.BytesIO(TAR.extractfile(f'brca_metabric/{name}').read()), sep='\t', dtype=str, **k)


S = table('data_clinical_sample.txt', comment='#'); P = table('data_clinical_patient.txt', comment='#')
assert S.SAMPLE_ID.is_unique and S.PATIENT_ID.is_unique and P.PATIENT_ID.is_unique and (S.SAMPLE_ID == S.PATIENT_ID).all()
S = S.set_index('SAMPLE_ID'); P = P.set_index('PATIENT_ID')
with open(MB / 'data_mrna_illumina_microarray.txt') as f: rna = f.readline().rstrip('\r\n').split('\t')[2:]
E = table('data_methylation_promoters_rrbs.txt'); meth = list(E.columns[1:])
# the count script took the patients with a methylation value for at least one of ESR1, BRCA1, TP53, CDKN2A (its cBioPortal query); the same list is used here
g4 = E[E.Hugo_Symbol.isin(['ESR1', 'BRCA1', 'TP53', 'CDKN2A'])]; assert len(g4) == 4; counted = set(g4.columns[1:][g4.iloc[:, 1:].notna().any()])
assert len(set(rna)) == len(rna) and len(set(meth)) == len(meth)
both = sorted(set(rna) & set(meth)); print('METABRIC expression', len(rna), 'methylation', len(meth), 'both', len(both), 'of these counted', len(set(both) & counted)); both = [i for i in both if i in counted]


def get(D, col, i):
    v = D[col].get(i); return v if isinstance(v, str) else None


rows = []
for i in both:
    node = get(P, 'LYMPH_NODES_EXAMINED_POSITIVE', i)
    r = dict(cohort='metabric', patient=i, rna_key=i, meth_key=i, grade={'1': 'G1-2', '2': 'G1-2', '3': 'G3'}.get(get(S, 'GRADE', i)),
             extent=None if node is None else 'N+' if float(node) > 0 else 'N0', receptor={'Positve': 'pos', 'Positive': 'pos', 'Negative': 'neg'}.get(get(P, 'ER_IHC', i)),
             type={'IDC': 'ductal', 'ILC': 'lobular'}.get(get(S, 'ONCOTREE_CODE', i)))
    if any(r[k] for k in ('type', 'grade', 'extent', 'receptor')): rows.append(r)

# CBTN: stranded library, no cell lines, RNA and methylation from the same tumor sample, one per patient (lowest ids); class call with score 0.9 or more
d = pd.read_csv(ROOT / 'data/raw/v231/pbta/histologies.tsv', sep='\t', dtype=str, low_memory=False)
d = d[(d.cohort == 'PBTA') & (d.sample_type == 'Tumor') & d.tumor_descriptor.isin(['Initial CNS Tumor', 'Primary Tumor', 'Diagnosis']) & ~d.composition.fillna('').str.contains('Cell')].sort_values('Kids_First_Biospecimen_ID')
r = d[(d.experimental_strategy == 'RNA-Seq') & (d.RNA_library == 'stranded')]; m = d[d.experimental_strategy == 'Methylation'].drop_duplicates('sample_id').set_index('sample_id')
r = r[r.sample_id.isin(m.index)].drop_duplicates('Kids_First_Participant_ID')
for _, x in r.iterrows():
    y = m.loc[x.sample_id]; c = y.dkfz_v12_methylation_subclass
    if c in ('PA_INF', 'PA_MID') and float(y.dkfz_v12_methylation_subclass_score) >= 0.9:
        assert y.Kids_First_Participant_ID == x.Kids_First_Participant_ID
        rows.append(dict(cohort='pbta', patient=x.Kids_First_Participant_ID, rna_key=x.Kids_First_Biospecimen_ID, meth_key=y.Kids_First_Biospecimen_ID, methclass=c))

L = pd.concat([pd.read_csv(sys.argv[1], sep='\t', dtype=str, keep_default_na=False), pd.DataFrame(rows)]).fillna('')
# the class task uses the main CBTN file when every patient is in it with the same two samples, else its own file
main = pd.read_csv(DOC / 'labels.tsv', sep='\t', dtype=str, keep_default_na=False); main = main[main.cohort == 'pbta']
have = set(zip(main.patient, main.rna_key, main.meth_key)); p = L[L.cohort == 'pbta']; inside = [t in have for t in zip(p.patient, p.rna_key, p.meth_key)]
print('CBTN class patients', len(p), 'in the main CBTN file', sum(inside))
if not all(inside): L.loc[L.cohort == 'pbta', 'cohort'] = 'pbta_pa'
assert not L.duplicated(['cohort', 'patient']).any()
L = L[COLS]; L.to_csv(DOC / 'labels_sec.tsv', sep='\t', index=False)
h = hashlib.sha256((DOC / 'labels_sec.tsv').read_bytes()).hexdigest(); (DOC / 'labels_sec.sha256').write_text(f'{h}  docs/v231/labels_sec.tsv\n')
for c, g in L.groupby('cohort'):
    print(c, len(g), {f: dict(collections.Counter(v for v in g[f] if v)) for f in COLS[4:] if (g[f] != '').any()})
