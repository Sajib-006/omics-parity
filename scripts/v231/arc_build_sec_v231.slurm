#!/bin/bash
#SBATCH --job-name=v231_secbuild
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --requeue
#SBATCH --output=logs/v231_secbuild_%j.out
# usage: sbatch <queue flags> arc_build_sec_v231.slurm   (build, task files, pairing check; finished cohort files are skipped)
set -e
cd "${PROJECT_DIR:-.}"; source venv/bin/activate
export OMP_NUM_THREADS=4 PYTHONWARNINGS=ignore
C="cptac_kidney cptac_uterus cptac_stomach cptac_pancreas cptac_bronchus_adeno cptac_bronchus_squam metabric"
grep -qP '^pbta_pa\t' docs/v231/labels_sec.tsv && C="$C pbta_pa"
for c in $C; do [ -f data/v231/$c.npz ] || python -u scripts/v231/build_sec_v231.py $c; done
[ -f docs/v231/tasks_sec_v231.json ] || python -u scripts/v231/tasks_sec_v231.py data/v231_sec/counts_v231.json
python -u scripts/v231/pairing_v231.py $C
