#!/bin/bash
#SBATCH --job-name=b231
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --output=/projects/apruden_lab/sajib_mosaic/logs/v231_build_%j.out
# usage: sbatch <queue flags> arc_build_v231.slurm cohort1 [cohort2 ...]
cd /projects/apruden_lab/sajib_mosaic; source venv/bin/activate
# R is loaded only in the sub-shell that runs it (build_v231.py), so the Python environment is not changed
for c in "$@"; do echo "== $c $(date)"; python -u scripts/v231/build_v231.py $c || echo "BUILD FAILED $c"; done
echo "END $(date)"
