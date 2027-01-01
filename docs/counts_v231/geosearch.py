import json, urllib.request, urllib.parse, time
def get(u): return json.load(urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "generic-client"}), timeout=60))
B = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
q = '("methylation profiling by array"[DataSet Type] OR "methylation profiling by genome tiling array"[DataSet Type]) AND ("expression profiling by array"[DataSet Type] OR "expression profiling by high throughput sequencing"[DataSet Type]) AND "Homo sapiens"[Organism] AND gse[ETYP] AND (tumor OR tumour OR cancer OR carcinoma OR leukemia OR lymphoma OR glioma OR sarcoma OR melanoma OR myeloma) AND 160:5000[Number of Samples]'
r = get(B + "esearch.fcgi?db=gds&retmax=500&retmode=json&term=" + urllib.parse.quote(q))["esearchresult"]; ids = r["idlist"]; print(r["count"], len(ids)); out = []
for i in range(0, len(ids), 100):
    s = get(B + "esummary.fcgi?db=gds&retmode=json&id=" + ",".join(ids[i:i + 100]))["result"]; time.sleep(.5)
    out += [s[k] for k in s["uids"]]
json.dump(out, open('geo_hits.json', 'w'))
for x in sorted(out, key=lambda x: -int(x['n_samples'])): print(x['accession'], x['n_samples'], 'GPL' + x['gpl'], x['pdat'][:4], x['title'][:105])
