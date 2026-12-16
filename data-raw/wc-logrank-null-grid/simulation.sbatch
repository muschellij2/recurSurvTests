#!/usr/bin/env bash
# Subject-count x gap-count null grid (roadmap 1c): one array task per cell.
# Submit from the repository root:
#   sbatch data-raw/wc-logrank-null-grid/simulation.sbatch
# A task that times out resumes from its checkpoint when resubmitted, e.g.
#   sbatch --array=15 data-raw/wc-logrank-null-grid/simulation.sbatch
#SBATCH --job-name=wc-grid
#SBATCH --array=1-15
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=data-raw/slurm-logs/wc-grid-%A_%a.out
#SBATCH --error=data-raw/slurm-logs/wc-grid-%A_%a.err

set +u
source ~/.bash_profile
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
export GRID_CELL="${SLURM_ARRAY_TASK_ID}"
export GRID_CORES="${SLURM_CPUS_PER_TASK}"
Rscript data-raw/wc-logrank-null-grid/simulate.R
