#!/usr/bin/env bash
# One array task per cell; 5000 replicates and B = 999 permutations each.
# Submit from the repository root:
#   sbatch data-raw/wc-compare-validation/simulation.sbatch
# Results: data-raw/wc-compare-validation/results/<cell>.rds and
# <cell>-summary.csv.
#SBATCH --job-name=wc-compare
#SBATCH --array=1-10%10
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --output=data-raw/slurm-logs/wc-compare-%A_%a.out
#SBATCH --error=data-raw/slurm-logs/wc-compare-%A_%a.err

set +u
source ~/.bash_profile
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
mkdir -p data-raw/slurm-logs
CELLS=(null_7v21 null_30v90 null_7v21_windows prop_7v21 prop_30v90 \
       tail_7v21 tail_30v90 bf_7v21 bf_7v21_reversed bf_28v84_reversed)
export RUN_WC_COMPARE_VALIDATION=true
export WC_COMPARE_N_SIM="${WC_COMPARE_N_SIM:-5000}"
export WC_COMPARE_B="${WC_COMPARE_B:-999}"
export WC_COMPARE_CORES="${SLURM_CPUS_PER_TASK}"
export WC_COMPARE_CELLS="${CELLS[$((SLURM_ARRAY_TASK_ID - 1))]}"
Rscript data-raw/wc-compare-validation/simulate.R
