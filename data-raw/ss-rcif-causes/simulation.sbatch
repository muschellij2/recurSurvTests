#!/usr/bin/env bash
# RCIF cause patterns and equal-cause test: one array task per cell (12 cells).
# Submit from the repository root (after git pull):
#   sbatch data-raw/ss-rcif-causes/simulation.sbatch
# A task that times out resumes from its checkpoint when resubmitted, e.g.
#   sbatch --array=5 data-raw/ss-rcif-causes/simulation.sbatch
# After every task finishes, combine the cells (a few seconds) and commit the
# outputs:
#   Rscript data-raw/ss-rcif-causes/simulate.R 1000 499 1
#   git add data-raw/ss-rcif-causes/results-1000-499-raw.rds data-raw/ss-rcif-causes/results-1000-499-summary.csv
#SBATCH --job-name=rcif-cause
#SBATCH --array=1-12
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=data-raw/slurm-logs/rcif-cause-%A_%a.out
#SBATCH --error=data-raw/slurm-logs/rcif-cause-%A_%a.err

set +u
source ~/.bash_profile
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
export SIM_CELL="${SLURM_ARRAY_TASK_ID}"
Rscript data-raw/ss-rcif-causes/simulate.R 1000 499 "${SLURM_CPUS_PER_TASK}"
