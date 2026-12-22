#!/usr/bin/env bash
# Reproduce Table 1 of Sisuma and Sankaran (2022, METRON): one array task per
# cell (6 hazard settings x n = 100, 200), 500 replicates, 500 bootstrap
# draws. Tasks 1-6 (n = 100) take about 1-2 h on 16 CPUs, tasks 7-12
# (n = 200) about 3-5 h. Task 1 may already have run locally; finished cells
# are skipped only if their checkpoint is present on this machine.
# Submit from the repository root (after git pull):
#   sbatch data-raw/metron-table1/simulate.sbatch
# After every task finishes (squeue -u $USER shows none), combine and commit:
#   SIM_COMBINE_ONLY=1 Rscript data-raw/metron-table1/simulate.R 500 500
#   git add data-raw/metron-table1/results-500-500-*
#
# Variants (2026-12-22; the paper is ambiguous on the hazard form and the
# estimator; see NOTES.md). Each writes files with its own suffix:
#   sbatch --job-name=metron-pow    --export=ALL,SIM_HAZARD=pow data-raw/metron-table1/simulate.sbatch
#   sbatch --job-name=metron-lit    --export=ALL,SIM_CW=literal_eq15 data-raw/metron-table1/simulate.sbatch
#   sbatch --job-name=metron-powlit --export=ALL,SIM_HAZARD=pow,SIM_CW=literal_eq15 data-raw/metron-table1/simulate.sbatch
# Check with squeue -u $USER -n metron-pow,metron-lit,metron-powlit
# Combine each with the same variables, e.g.
#   SIM_HAZARD=pow SIM_COMBINE_ONLY=1 Rscript data-raw/metron-table1/simulate.R 500 500
#   git add data-raw/metron-table1/results-500-500-pow-*
#SBATCH --job-name=metron-t1
#SBATCH --array=1-12
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=data-raw/slurm-logs/metron-t1-%A_%a.out
#SBATCH --error=data-raw/slurm-logs/metron-t1-%A_%a.err

set +u
source ~/.bash_profile
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
mkdir -p data-raw/slurm-logs
export SIM_CELL="${SLURM_ARRAY_TASK_ID}"
Rscript data-raw/metron-table1/simulate.R 500 500 "${SLURM_CPUS_PER_TASK}"
