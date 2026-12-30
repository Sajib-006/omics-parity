#!/bin/bash
#SBATCH --job-name=v229
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --requeue
#SBATCH --output=logs/v229_%j.out
# usage: sbatch <queue flags> arc_same_learner_v229.slurm out|tcga|check "task1 task2 ..."   (finished rows are skipped)
cd "${PROJECT_DIR:-.}"; source venv/bin/activate
export OMP_NUM_THREADS=2
python -u scripts/fit_same_learner_v229.py --mode $1 --device cuda --tasks $2
