#!/usr/bin/env bash
# Full simulations behind the manuscript, with the exact settings that
# produced the stored results under data-raw/ (and docs/zhao-validation/).
#
# Run from the root of the recurSurvTests source repository:
#   bash replication/run-simulations.sh <study> [<study> ...]
#   bash replication/run-simulations.sh all        # every study, in order
#   bash replication/run-simulations.sh list       # list the studies
#
# Cluster studies submit Slurm arrays with `sbatch --wait` and then combine
# the per-task output; edit the #SBATCH lines (account, partition, module
# loads) in each .sbatch file for your cluster. Local studies run with
# Rscript. Each study overwrites its stored summary in data-raw/.
#
# Exact reproduction: most studies set the seed inside each replicate and give
# identical numbers on any number of cores. Studies marked "core-dependent"
# below draw from parallel RNG streams assigned by mclapply, so they reproduce
# exactly only with the same core count shown here and an uninterrupted run.
# Run times: measured for local runs (Intel i9-9980HK laptop); estimated per
# array task for cluster runs. See replication/README.md.
set -euo pipefail

if [[ ! -f DESCRIPTION || ! -f data-raw/trace-manuscript-numbers.R ]]; then
  echo "Run this script from the recurSurvTests repository root." >&2
  exit 1
fi
mkdir -p data-raw/slurm-logs

hpc() {  # sbatch --wait with a log line
  echo "+ sbatch --wait $*"
  sbatch --wait "$@"
}
need_sbatch() {
  command -v sbatch >/dev/null 2>&1 || { echo "Study '$1' needs Slurm (sbatch)." >&2; exit 1; }
}
r() { echo "+ $*"; "$@"; }

study() {
  case "$1" in

  ## ---------------------------------------------------------------- Table 3
  regression)  # WC-weighted Cox and PH checks. Local, 14 cores: 18 + 85 min.
    # The core count is part of the stored file name, so pass 14.
    r Rscript data-raw/wc-regression-validation/simulate.R 2000 60 999 14
    r Rscript data-raw/wc-regression-validation/simulate.R 2000 120 999 14
    ;;

  ## ---------------------------------------------------------------- Table 4
  psg)  # PSG-shaped two-arm and paired designs. Cluster, 6,000 one-core tasks.
    need_sbatch "$1"
    hpc --array=1-6000%100 data-raw/psg-validation-simulations.sbatch
    r Rscript data-raw/psg-validation-aggregate.R      # needs tidyverse
    ;;
  k-validation)  # K-group validation (text). Cluster, 20 one-core tasks.
    # Results depend on the 20-task split (one seed per task).
    need_sbatch "$1"
    hpc --array=1-20%10 data-raw/wc-logrank-k-validation-simulation.sbatch
    r Rscript data-raw/wc-logrank-k-validation-aggregate.R
    ;;

  ## ---------------------------------------------------------------- Table 5
  k-diagnostics)  # K = 3 rows. Cluster, 6 one-core tasks, est. 1-4 h each.
    need_sbatch "$1"
    hpc --array=1-6%6 data-raw/wc-logrank-k-diagnostics/simulation.sbatch
    r Rscript data-raw/wc-logrank-k-diagnostics/aggregate.R
    ;;
  compare)  # Two-group rows. Cluster, 10 cells x 8 cores, est. 2-4 h each.
    # Run one cell per task as here: the seed uses the cell's position in the
    # task's cell list, so running all cells in one process gives other numbers.
    need_sbatch "$1"
    hpc data-raw/wc-compare-validation/simulation.sbatch   # writes results/<cell>-summary.csv
    ;;
  power)  # Two-group power study (text). Cluster, 20 one-core tasks.
    need_sbatch "$1"
    hpc --array=1-20%10 data-raw/wc-logrank-power/simulation.sbatch
    r Rscript data-raw/wc-logrank-power/aggregate.R
    ;;

  ## ---------------------------------------------------------------- Table 6
  crossing)  # Crossing and delayed effects. Cluster, 18 cells x 8 cores.
    # Cells 17-18 (n = 100, delayed) need more cores/time.
    need_sbatch "$1"
    hpc --array=1-16 data-raw/wc-logrank-crossing/simulation.sbatch
    hpc --array=17-18 --cpus-per-task=32 --mem=32G --time=10:00:00 \
      data-raw/wc-logrank-crossing/simulation.sbatch
    r Rscript data-raw/wc-logrank-crossing/simulate.R 1000 999 1   # combine cells/
    ;;

  ## ---------------------------------------------------------------- Table 7
  null-grid)  # Subjects x gaps null grid. Cluster, 15 cells x 8 cores, est. <= 2 h.
    need_sbatch "$1"
    hpc data-raw/wc-logrank-null-grid/simulation.sbatch
    r Rscript data-raw/wc-logrank-null-grid/aggregate.R
    hpc --export=ALL,GRID_TAU_Q=0.9 --job-name=wc-grid-tau90 \
      data-raw/wc-logrank-null-grid/simulation.sbatch
    TAU_SUFFIX=-tau90 r Rscript data-raw/wc-logrank-null-grid/aggregate.R
    ;;
  truncation-power)  # Cost of truncation. Local, 14 cores, 68 min.
    r Rscript data-raw/wc-logrank-truncation-power/simulate.R 2000 999 14
    ;;

  ## ------------------------------------------- Calibration and other tests
  calibration)  # Non-exchangeable nulls, epochs (parts 1-2) and power (part 3).
    # Parts 1-2: cluster, 23 + 16 tasks x 8 cores, est. 0.5-1.7 h each.
    need_sbatch "$1"
    hpc data-raw/calibration-open-issues/simulation.sbatch
    hpc --array=1-16 --export=ALL,SIM_PART=2 data-raw/calibration-open-issues/simulation.sbatch
    r Rscript data-raw/calibration-open-issues/simulate.R summary
    # Part 3 (local, 5 cores, 32 min) is summarised separately: `summary`
    # combines every checkpoint present, so move parts 1-2 aside first.
    d=data-raw/calibration-open-issues
    mkdir -p "$d/checkpoints-parts12"
    mv "$d"/checkpoints/* "$d/checkpoints-parts12/"
    cp "$d/results-summary.csv" "$d/results-summary-parts12.csv"
    cp "$d/results-raw.rds" "$d/results-raw-parts12.rds"
    r Rscript "$d/simulate.R" 3 2000 1000 999 5
    r Rscript "$d/simulate.R" summary
    mv "$d/results-summary.csv" "$d/results-part3-summary.csv"
    mv "$d/results-raw.rds" "$d/results-part3-raw.rds"
    mv "$d/results-summary-parts12.csv" "$d/results-summary.csv"
    mv "$d/results-raw-parts12.rds" "$d/results-raw.rds"
    ;;
  other-tests)  # Stratified, trend, TOST, interval tests. Cluster, 66 tasks x 8 cores.
    # Core-dependent (8 cores per task).
    need_sbatch "$1"
    hpc data-raw/other-tests-validation/simulate.sbatch
    SIM_COMBINE_ONLY=1 r Rscript data-raw/other-tests-validation/simulate.R 2000 1000 199 1
    ;;
  cure)  # Cure fraction. Local, 5 cores, 65 min.
    r Rscript data-raw/wc-logrank-cure/simulate.R 2000 499 5
    ;;
  two-stage-rho)  # Choosing rho after a frailty test. Local, 5 cores, 64 min.
    r Rscript data-raw/two-stage-rho/simulate.R 1000 500 5
    ;;
  dropout)  # Informative dropout. Local, 5 cores, 32 min.
    r Rscript data-raw/wc-dropout/simulate.R 1000 5
    ;;
  dense)  # Heavy tails and terminal events (local, 5 cores, 63 + 85 min);
          # drift, alternating, multi-night (cluster, 28 tasks x 8 cores).
    r Rscript data-raw/dense-structures/simulate.R heavy_tail 1000 500 999 5
    r Rscript data-raw/dense-structures/simulate.R terminal 1000 500 999 5
    need_sbatch "$1"
    hpc data-raw/dense-structures/simulate.sbatch
    for p in drift_window alternating multi_night; do
      r Rscript data-raw/dense-structures/simulate.R "$p" 1000 500 999 1
    done
    ;;
  ci-coverage)  # Contrast, RMST and quantile intervals. Cluster, 12 tasks x 16 cores.
    need_sbatch "$1"
    hpc data-raw/ci-coverage-extra/simulate.sbatch
    SIM_COMBINE_ONLY=1 r Rscript data-raw/ci-coverage-extra/simulate.R 2000 499 1
    ;;
  tod-pilot)  # Time-of-night drift pilot (Discussion). Local, minutes.
    r Rscript data-raw/exploratory/dense-pilots/tod-check.R
    ;;

  ## --------------------------------------- Renewal diagnostics and regression
  frailty)  # gap_frailty_test(). Cluster, one 16-core job.
    need_sbatch "$1"
    hpc --job-name=frailty --cpus-per-task=16 --mem=16G --time=24:00:00 \
      --output=data-raw/slurm-logs/%x-%j.out \
      --wrap 'REPS=2000 BOOT=999 CORES=16 Rscript data-raw/frailty-test-validation/simulate.R'
    ;;
  quantreg)  # wc_quantreg(). Cluster, one 16-core job.
    need_sbatch "$1"
    hpc --job-name=wc-qr --cpus-per-task=16 --mem=16G --time=24:00:00 \
      --output=data-raw/slurm-logs/%x-%j.out \
      --wrap 'REPS=1000 BOOT=500 CORES=16 Rscript data-raw/wc-quantreg-validation/simulate.R'
    r Rscript data-raw/wc-quantreg-validation/summarise.R
    ;;
  hlf)  # Huang, Luo and Follmann (2011) replication. Local, 14 cores, 151 min.
    # Core-dependent (14 cores).
    r Rscript data-raw/wc-cox-check-hlf/simulate.R 1000 1000 14
    r Rscript data-raw/wc-cox-check-hlf/compare.R
    ;;
  ph-two-covariate)  # Lee, Ning and Shen (2019) design. Local, 14 cores, 18 min.
    # Core-dependent (14 cores).
    r Rscript data-raw/wc-ph-two-covariate/simulate.R 1000 1000 14
    ;;
  aft-check)  # wc_aft_check(). Local, 14 cores, 32 min. Core-dependent (14).
    r Rscript data-raw/wc-aft-check/simulate.R 1000 400 200 14
    ;;
  aft-informative)  # Informative gap counts. Local, 5 cores, 84 min. Core-dependent (5).
    r Rscript data-raw/wc-aft-informative-counts/simulate.R 1000 400 200 5
    ;;
  first-gap)  # wc_first_gap_test(). Local, 5 cores, 133 min. Core-dependent (5).
    r Rscript data-raw/wc-first-gap-test/simulate.R 2000 1000 200 5
    ;;

  ## ------------------------------------------------------- RCIF and others
  rcif)  # Recurrent cause-specific incidence. Cluster, 2 x 12 tasks x 8 cores;
         # variance check local, 5 cores, 68 min.
    need_sbatch "$1"
    hpc data-raw/ss-rcif-causes/simulation.sbatch
    r Rscript data-raw/ss-rcif-causes/simulate.R 1000 499 1      # combine cells/
    hpc data-raw/ss-rcif-causes/jackknife.sbatch
    r Rscript data-raw/ss-rcif-causes/jackknife.R 1000 1         # combine cells/
    r Rscript data-raw/ss-rcif-causes/variance-check.R 400 199 5
    ;;
  metron)  # Sivadasan and Sankaran (2022) Table 1, four design readings.
    # Cluster, 4 x 12 tasks x 16 cores. Core-dependent (16).
    need_sbatch "$1"
    hpc data-raw/metron-table1/simulate.sbatch
    hpc --job-name=metron-pow --export=ALL,SIM_HAZARD=pow data-raw/metron-table1/simulate.sbatch
    hpc --job-name=metron-lit --export=ALL,SIM_CW=literal_eq15 data-raw/metron-table1/simulate.sbatch
    hpc --job-name=metron-powlit --export=ALL,SIM_HAZARD=pow,SIM_CW=literal_eq15 \
      data-raw/metron-table1/simulate.sbatch
    SIM_COMBINE_ONLY=1 r Rscript data-raw/metron-table1/simulate.R 500 500
    SIM_COMBINE_ONLY=1 SIM_HAZARD=pow r Rscript data-raw/metron-table1/simulate.R 500 500
    SIM_COMBINE_ONLY=1 SIM_CW=literal_eq15 r Rscript data-raw/metron-table1/simulate.R 500 500
    SIM_COMBINE_ONLY=1 SIM_HAZARD=pow SIM_CW=literal_eq15 r Rscript data-raw/metron-table1/simulate.R 500 500
    ;;
  zhao)  # Zhao et al. (2020) published-table comparison. Cluster, 120 tasks x 4 cores.
    need_sbatch "$1"
    hpc --export=ALL,ZHAO_VARIANCE_METHOD=pooled_risk --array=1-120%20 \
      data-raw/zhao-2020-table-simulations.sbatch
    r Rscript data-raw/zhao-2020-validation-report.R   # writes docs/zhao-validation/
    ;;

  ## ------------------------------------------------ Examples and timing
  benchmark)  # Bladder example cross-checks. Local, 1 core, 2.5 min.
    r Rscript data-raw/benchmark-datasets/analyse.R
    ;;
  timing)  # Figure 2. Local; times are machine-specific.
    r Rscript data-raw/timing/timing.R
    ;;

  *)
    echo "Unknown study: $1 (try: list)" >&2
    exit 1
    ;;
  esac
}

ALL="regression psg k-validation k-diagnostics compare power crossing null-grid
truncation-power calibration other-tests cure two-stage-rho dropout dense ci-coverage tod-pilot
frailty quantreg hlf ph-two-covariate aft-check aft-informative first-gap rcif
metron zhao benchmark timing"

if [[ $# -eq 0 || "$1" == "list" ]]; then
  echo "Studies:"; for s in $ALL; do echo "  $s"; done
  exit 0
fi
if [[ "$1" == "all" ]]; then set -- $ALL; fi
for s in "$@"; do
  echo "=== $s"
  study "$s"
done
echo "Done. Check the manuscript numbers with: Rscript data-raw/trace-manuscript-numbers.R"
