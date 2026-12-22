#!/usr/bin/env bash
# Open calibration questions for wc_logrank() (non-exchangeable nulls,
# discrete epochs): one array task per cell. Part 1 has 23 cells (about
# 0.5-1.7 h per task on 8 CPUs), part 2 has 16 cells (under 1 h per task).
# Part 3 (power, about 50 min on 5 local cores) can run here too
# (--array=1-18, SIM_PART=3) but does not need to.
# Part 3 already ran locally (2026-12-21): results-part3-raw.rds and
# results-part3-summary.csv. The summary below covers parts 1 and 2 only;
# keep the part-3 files.
# Submit from the repository root (after git pull):
#   sbatch data-raw/calibration-open-issues/simulation.sbatch
#   sbatch --array=1-16 --export=ALL,SIM_PART=2 data-raw/calibration-open-issues/simulation.sbatch
# A task that times out restarts its cell from scratch when resubmitted, e.g.
#   sbatch --array=14 data-raw/calibration-open-issues/simulation.sbatch
# Finished cells are skipped (checkpoints/<cell>-<reps>-<B>.rds). After every
# task finishes (squeue -u $USER shows none), combine the cells (a few
# seconds; it lists any cell not yet run) and commit:
#   Rscript data-raw/calibration-open-issues/simulate.R summary
#   git add data-raw/calibration-open-issues/results-raw.rds data-raw/calibration-open-issues/results-summary.csv
#SBATCH --job-name=calib-open
#SBATCH --array=1-23
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=data-raw/slurm-logs/calib-open-%A_%a.out
#SBATCH --error=data-raw/slurm-logs/calib-open-%A_%a.err

set +u
source ~/.bash_profile
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
mkdir -p data-raw/slurm-logs
export SIM_CELL="${SLURM_ARRAY_TASK_ID}"
Rscript data-raw/calibration-open-issues/simulate.R "${SIM_PART:-1}" 2000 1000 999 "${SLURM_CPUS_PER_TASK}"
