#!/usr/bin/env bash
# Jackknife rerun of the RCIF cause-pattern cells (same data as the bootstrap
# run): one array task per cell (12 cells). About 1-2 h per n = 200 task.
# Submit from the repository root (after git pull):
#   sbatch data-raw/ss-rcif-causes/jackknife.sbatch
# A task that times out resumes from its checkpoint when resubmitted, e.g.
#   sbatch --array=5 data-raw/ss-rcif-causes/jackknife.sbatch
# After every task finishes (squeue -u $USER shows none), combine the cells
# (a few seconds; it stops and lists any missing task) and commit:
#   Rscript data-raw/ss-rcif-causes/jackknife.R 1000 1
#   git add data-raw/ss-rcif-causes/results-jackknife-1000-raw.rds data-raw/ss-rcif-causes/results-jackknife-1000-summary.csv
#SBATCH --job-name=rcif-jk
#SBATCH --array=1-12
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=8:00:00
#SBATCH --output=data-raw/slurm-logs/rcif-jk-%A_%a.out
#SBATCH --error=data-raw/slurm-logs/rcif-jk-%A_%a.err

set +u
source ~/.bash_profile
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
export SIM_CELL="${SLURM_ARRAY_TASK_ID}"
Rscript data-raw/ss-rcif-causes/jackknife.R 1000 "${SLURM_CPUS_PER_TASK}"
