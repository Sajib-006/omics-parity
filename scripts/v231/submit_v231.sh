#!/usr/bin/env bash
# v231: submit CPU jobs. usage: submit_v231.sh planted|shuffle|real TASKS_PER_JOB  (magic_mb tasks go alone). Job ids go to logs/v231_jobs_<kind>.txt. real is refused unless all stop rules passed.
set -eu; cd "${PROJECT_DIR:-.}"; K=$1; N=$2
[ $K = real ] && { grep -q '"all_pass": true' docs/v231/stop_rules.json || { echo "stop rules not passed"; exit 1; }; }
F="-M owl -p preemptable_q --qos=owl_preemptable_base -A YOUR_ACCOUNT --requeue -c 8 --mem=32G -t 3:00:00 -J v231_$K"
if [ $K = planted ]; then L=$(ls data/v231/tasks/planted | sed 's/.npz//'); else L=$(venv/bin/python -c "import json;print(*json.load(open('docs/v231/tasks_v231.json'))['main_tasks'])"); fi
go() { sbatch $F scripts/v231/arc_v231.slurm $K "$1" cpu | tee -a logs/v231_jobs_$K.txt; }
B=""; C=0
for t in $L; do case $t in magic_mb*) go "$t"; continue;; esac; B="$B $t"; C=$((C+1)); if [ $C -ge $N ]; then go "$B"; B=""; C=0; fi; done
[ -n "$B" ] && go "$B" || true
