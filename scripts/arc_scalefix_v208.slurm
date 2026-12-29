#!/bin/bash
#SBATCH --job-name=sfix208
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=40G
#SBATCH --requeue
#SBATCH --output=logs/scalefix/%x_%j.out
# Corrected deep rows (docs/FREEZE_v208_ADDENDUM2_scaling_fix.md). Resumable: finished folds are skipped.
# usage: sbatch ... arc_scalefix_v208.slurm "mmdynamics:kipan:25 mogonet:lgg:25 curves:lgg:10"
cd "${PROJECT_DIR:-.}"; source venvs/bench193/bin/activate 2>/dev/null || source venv/bin/activate
export OMP_NUM_THREADS=4; mkdir -p logs/scalefix; hostname; nvidia-smi --query-gpu=name --format=csv,noheader
for j in $1; do IFS=: read m t n <<< "$j"
  if [ "$m" = curves ]; then python -u scripts/deep_scalefix_v208.py curves --task $t --deep --folds $n --methods mmdynamics
  else python -u scripts/deep_scalefix_v208.py bench --method $m --dataset $t --max-folds $n; fi; echo "exit $? $j"; done
