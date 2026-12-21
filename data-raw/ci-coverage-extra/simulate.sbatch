#!/usr/bin/env bash
# Coverage of recurrent_surv_contrast_ci(), recurrent_surv_rmst_ci() and
# recurrent_surv_quantile_ci(): one array task per cell (12 cells), 2000
# replicates, B = 499. Slowest (n = 100) tasks take several hours.
# Submit from the repository root (after git pull):
#   sbatch data-raw/ci-coverage-extra/simulate.sbatch
# A task that times out resumes nothing (cells checkpoint whole); resubmit it:
#   sbatch --array=5 data-raw/ci-coverage-extra/simulate.sbatch
# After every task finishes, combine (stops and names any missing cell):
#   SIM_COMBINE_ONLY=1 Rscript data-raw/ci-coverage-extra/simulate.R 2000 499 1
#   git add data-raw/ci-coverage-extra/results-2000-499-*
#SBATCH --job-name=ci-cov
#SBATCH --array=1-12
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --output=data-raw/slurm-logs/ci-cov-%A_%a.out
#SBATCH --error=data-raw/slurm-logs/ci-cov-%A_%a.err

set +u
source ~/.bash_profile
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
export SIM_CELL="${SLURM_ARRAY_TASK_ID}"
Rscript data-raw/ci-coverage-extra/simulate.R 2000 499 "${SLURM_CPUS_PER_TASK}"
