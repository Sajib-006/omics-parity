#!/bin/bash
#SBATCH --job-name=v231
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --requeue
#SBATCH --output=/projects/apruden_lab/sajib_mosaic/logs/v231_%j.out
# usage: sbatch <queue flags> arc_v231.slurm real|planted|shuffle "task1 task2 ..." [device]   (finished rows are skipped)
cd /projects/apruden_lab/sajib_mosaic; source venv/bin/activate
export OMP_NUM_THREADS=2 PYTHONWARNINGS=ignore
python -u scripts/v231/fit_v231.py --kind $1 --device ${3:-cuda} --tasks $2
