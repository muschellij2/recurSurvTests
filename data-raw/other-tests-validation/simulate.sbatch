#!/usr/bin/env bash
# Size and power of wc_stratified_test(), wc_trend_test(), wc_tost() and
# wc_interval_test(): one array task per cell (66 cells), 2000 null / 1000
# alternative replicates, B = 199. The n = 100 stratified and trend tasks are
# the slow ones: about 5-11 s per replicate on one local core with the fast
# jackknife (2026-12-21), so roughly 2-4 h per task on JHPCE with 8 CPUs.
# Submit from the repository root (after git pull):
#   sbatch data-raw/other-tests-validation/simulate.sbatch
# Resubmit a failed or timed-out task, e.g.
#   sbatch --array=17 data-raw/other-tests-validation/simulate.sbatch
# After every task finishes, combine (stops and names any missing cell):
#   SIM_COMBINE_ONLY=1 Rscript data-raw/other-tests-validation/simulate.R 2000 1000 199 1
#   git add data-raw/other-tests-validation/results-*
#SBATCH --job-name=other-tests
#SBATCH --array=1-66
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=data-raw/slurm-logs/other-tests-%A_%a.out
#SBATCH --error=data-raw/slurm-logs/other-tests-%A_%a.err

set +u
source ~/.bash_profile
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
export SIM_CELL="${SLURM_ARRAY_TASK_ID}"
Rscript data-raw/other-tests-validation/simulate.R 2000 1000 199 "${SLURM_CPUS_PER_TASK}"
