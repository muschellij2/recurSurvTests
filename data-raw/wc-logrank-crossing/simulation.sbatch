#!/usr/bin/env bash
# Crossing and delayed gap-time effects: one array task per cell (18 cells).
# Submit from the repository root (after git pull):
#   sbatch data-raw/wc-logrank-crossing/simulation.sbatch
# A task that times out resumes from its checkpoint when resubmitted, e.g.
#   sbatch --array=5 data-raw/wc-logrank-crossing/simulation.sbatch
# Cells 17 and 18 (delayed effects, n = 100) were missed by the first
# submission (array 1-16). Run them with more CPUs:
#   sbatch --array=17-18 --cpus-per-task=32 --mem=32G --time=10:00:00 data-raw/wc-logrank-crossing/simulation.sbatch
# After every task finishes, combine the cells (a few seconds; it stops and
# lists any missing task) and commit the outputs:
#   Rscript data-raw/wc-logrank-crossing/simulate.R 1000 999 1
#   git add data-raw/wc-logrank-crossing/results-1000-999-raw.rds data-raw/wc-logrank-crossing/results-1000-999-summary.csv
#SBATCH --job-name=wc-cross
#SBATCH --array=1-18
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=data-raw/slurm-logs/wc-cross-%A_%a.out
#SBATCH --error=data-raw/slurm-logs/wc-cross-%A_%a.err

set +u
source ~/.bash_profile
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
export SIM_CELL="${SLURM_ARRAY_TASK_ID}"
Rscript data-raw/wc-logrank-crossing/simulate.R 1000 999 "${SLURM_CPUS_PER_TASK}"
