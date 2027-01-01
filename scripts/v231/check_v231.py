#!/usr/bin/env python3
"""v231 stop rule K3, refit part: fit_v231.fit_row on one stored TCGA fold (f_sarc_tp53, fold 0, all omics) against the stored macro-F1 of the paper. Limit 0.01 for elastic net and XGBoost."""
import sys, json, platform; from pathlib import Path; import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import fit_v231 as F, common_v231 as C, bench_data_v193 as BD; from sklearn.metrics import f1_score; from sklearn.preprocessing import LabelEncoder
t = 'f_sarc_tp53'; dev = sys.argv[1] if len(sys.argv) > 1 else 'cuda'; blocks, ystr, _ = BD.load(t); ystr = np.asarray(ystr).astype(str); le = LabelEncoder().fit(ystr); y = le.transform(ystr); tr, te = BD.folds(t, ystr)[0]; pf = BD.prefilter(blocks, tr)
st = pd.read_csv(C.ROOT / f'artifacts/bench_v193/simple/{t}/folds.csv'); st = st[st.fold == 0].set_index('method').f1_macro; rep = {'task': t, 'fold': 0, 'device': dev, 'host': platform.node()}
for r in ('late_equal', 'enet_concat', 'xgboost', 'l2_concat'): p, _ = F.fit_row(r, pf, y, tr, te, len(le.classes_), dev, 0); rep[f'tcga_{r}_f1_diff'] = float(f1_score(y[te], p.argmax(1), average='macro') - st[r]); print(r, rep[f'tcga_{r}_f1_diff'], flush=True)
f = C.ROOT / 'artifacts/v231/check.json'; f.parent.mkdir(parents=True, exist_ok=True); f.write_text(json.dumps(rep, indent=1))
