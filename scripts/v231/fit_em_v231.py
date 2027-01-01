#!/usr/bin/env python3
"""v231 secondary reading: the four fusion rows on expression plus methylation only, for the 8 main tasks that also have miRNA. Same code, folds, seeds and
settings as fit_v231.py; only miRNA is left out. Files go to artifacts/v231_em/real. Probabilities only, no score.
Usage: python3 fit_em_v231.py TASK ..."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent)); import fit_v231 as F
F.OMICS = ('mrna', 'meth')
for t in sys.argv[1:]: F.run_task(F.C.ROOT, 'real', t, 'cpu', out=F.C.ROOT / 'artifacts/v231_em', rows=('late_equal', 'enet_concat', 'xgboost', 'l2_concat'))
