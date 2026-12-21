#!/usr/bin/env bash
# Dense-structure simulations (data-raw/dense-structures/simulate.R): one array
# task per part x cell for the three long parts (28 tasks):
#   tasks  1-18  drift_window cells 1-18  (about 15 min each on 8 cores)
#   tasks 19-24  alternating cells 1-6    (about 50 min null, 25 min alt)
#   tasks 25-28  multi_night cells 1-4    (about 65 min null, 35 min alt)
# heavy_tail (about 1.2 h) and terminal (about 2.3 h) run locally on 5 cores.
# Submit from the repository root (after git pull):
#   sbatch data-raw/dense-structures/simulate.sbatch
# A task that times out resumes from its checkpoint when resubmitted, e.g.
#   sbatch --array=20 data-raw/dense-structures/simulate.sbatch
# After every task finishes (squeue -u $USER shows none), combine each part
# (seconds; a missing cell would instead be computed in that process):
#   for p in drift_window alternating multi_night; do
#     Rscript data-raw/dense-structures/simulate.R $p 1000 500 999 1; done
#SBATCH --job-name=dense-str
#SBATCH --array=1-28
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=16:00:00
#SBATCH --output=data-raw/slurm-logs/dense-str-%A_%a.out
#SBATCH --error=data-raw/slurm-logs/dense-str-%A_%a.err

set +u
source ~/.bash_profile
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

tasks=()
for c in $(seq 1 18); do tasks+=("drift_window $c"); done
for c in $(seq 1 6); do tasks+=("alternating $c"); done
for c in $(seq 1 4); do tasks+=("multi_night $c"); done
read -r part cell <<< "${tasks[$((SLURM_ARRAY_TASK_ID - 1))]}"
echo "task ${SLURM_ARRAY_TASK_ID}: part ${part}, cell ${cell}"

export SIM_CELL="${cell}"
Rscript data-raw/dense-structures/simulate.R "${part}" 1000 500 999 \
  "${SLURM_CPUS_PER_TASK}"
