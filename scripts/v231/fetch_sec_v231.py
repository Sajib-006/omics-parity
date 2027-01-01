#!/usr/bin/env python3
"""v231 secondary sets: put every file of the CPTAC list in data/raw/v231/gdc/<cohort>/<omic>/<file_id> with a .ok mark, md5 checked.
A file already held in data/transfer_v222/raw is linked, the rest is fetched from GDC. No data value is read. Run at the project root on ARC."""
import csv, hashlib, time, shutil, urllib.request, collections
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / 'data/raw/v231/gdc'; OLD = ROOT / 'data/transfer_v222/raw'
SRC = {'cptac_kidney': 'cptac3_kirc', 'cptac_uterus': 'cptac3_ucec', 'cptac_stomach': 'cptac3_stad', 'cptac_pancreas': 'cptac3_paad', 'cptac_bronchus_adeno': 'cptac3_luad', 'cptac_bronchus_squam': 'cptac3_lusc'}


def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()


def one(r):
    d = OUT / r['cohort'] / r['omic'] / r['file_id']; ok = Path(str(d) + '.ok')
    if ok.exists() and d.exists(): return r['cohort'], r['omic'], 'have'
    d.parent.mkdir(parents=True, exist_ok=True); old = OLD / SRC[r['cohort']] / r['omic'] / f"{r['file_id']}.dat"
    if old.exists() and md5(old) == r['md5']:
        if d.is_symlink() or d.exists(): d.unlink()
        d.symlink_to(old.resolve()); ok.touch(); return r['cohort'], r['omic'], 'linked'
    for i in range(6):
        try:
            u = f"https://gdc-cptac-phs001287-2-open.s3.amazonaws.com/{r['file_id']}/{r['file_name']}" if i < 2 else f"https://api.gdc.cancer.gov/data/{r['file_id']}"
            with urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'generic-client'}), timeout=300) as s, open(d, 'wb') as f: shutil.copyfileobj(s, f, 1 << 20)
            if md5(d) != r['md5']: raise IOError('md5')
            ok.touch(); return r['cohort'], r['omic'], 'fetched'
        except Exception:
            time.sleep(5 * (i + 1) ** 2)
    return r['cohort'], r['omic'], 'FAILED'


rows = list(csv.DictReader(open(ROOT / 'data/v231_sec/docs/v231/gdc_manifest.tsv'), delimiter='\t'))
n = collections.Counter()
with ThreadPoolExecutor(4) as ex:
    for i, k in enumerate(ex.map(one, rows)):
        n[k] += 1
        if i % 250 == 0: print(i, len(rows), time.strftime('%T'), flush=True)
for k in sorted(n): print(*k, n[k])
print('DONE failed', sum(v for k, v in n.items() if k[2] == 'FAILED'), flush=True)
