#!/usr/bin/env python3
"""v231: real and shuffled task files and their folds, from docs/v231/labels.tsv only. No feature is read.
Usage: python3 tasks_v231.py  ->  data/v231/tasks/{real,shuffle}/, docs/v231/folds/{real,shuffle}/, docs/v231/tasks_v231.json"""
import sys, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import common_v231 as C


def main(root=C.ROOT):
    lab = C.labels(root); tasks = C.main_tasks(lab); assert len(tasks) == 20, tasks
    rep = {'main_tasks': tasks, 'secondary_tasks': list(C.SECONDARY), 'labels_sha256': C.sha((Path(root) / 'docs/v231/labels.tsv').read_bytes()), 'real': {}, 'shuffle': {}}
    for t in tasks + list(C.SECONDARY):
        c, fam = t.split('__'); g = lab[(lab.cohort == c) & (lab[fam] != '')]; y = g[fam].to_numpy(str)
        rep['real'][t] = C.write_task(root, 'real', t, g.patient, y)
        if t in tasks:
            rep['shuffle'][t] = C.write_task(root, 'shuffle', t, g.patient, y[np.random.RandomState(231).permutation(len(y))])
    (Path(root) / 'docs/v231/tasks_v231.json').write_text(json.dumps(rep, indent=1)); print(len(rep['real']), 'real and', len(rep['shuffle']), 'shuffle task files')


if __name__ == '__main__':
    main()
