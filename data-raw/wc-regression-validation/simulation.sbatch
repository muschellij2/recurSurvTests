#!/usr/bin/env bash
# One array task per design (5 designs). Each writes
# results-<reps>-<n>-<B>-<cores>-<design>-{raw.rds,summary.csv}.
# Submit from the repository root, choosing n with N_SUB:
#   sbatch --export=ALL,N_SUB=60  data-raw/wc-regression-validation/simulation.sbatch
#   sbatch --export=ALL,N_SUB=120 data-raw/wc-regression-validation/simulation.sbatch
#SBATCH --job-name=wc-reg-arr
#SBATCH --array=1-5%5
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=data-raw/slurm-logs/wc-reg-arr-%A_%a.out
#SBATCH --error=data-raw/slurm-logs/wc-reg-arr-%A_%a.err

set +u
source ~/.bash_profile
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
export WC_REG_DESIGN="${SLURM_ARRAY_TASK_ID}"
Rscript data-raw/wc-regression-validation/simulate.R \
  "${REPS:-2000}" "${N_SUB:-60}" "${BOOT:-999}" "${SLURM_CPUS_PER_TASK}"
