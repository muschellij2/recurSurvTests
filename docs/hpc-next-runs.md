# HPC runs needed before the paper makes calibration claims

**Status (2026-12-16):** runs 1–9 are done and summarised in
`docs/small-sample-correction.md` ("HPC results", "Weighted Cox and
proportional-hazards checks" and "Subject-count x gap-count null grid").
Run 5 hung on the cluster (one positive-stable frailty draw produced tens of
millions of gaps); after capping gaps per subject it was run locally in under
2 hours, so the HPC regression jobs should be cancelled and not resubmitted.
Run 9 (truncated grid) is done too (`results-summary-tau90.csv`, "Truncated
null grid" in `docs/small-sample-correction.md`). No cluster runs are outstanding.

All commands run from the repository root on the `manuscript-revamp`
branch (the same commit as `roadmap-integration`).

One-time setup on the cluster:

```sh
git fetch origin && git switch manuscript-revamp && git pull
mkdir -p data-raw/slurm-logs   # SLURM needs the log directory before the job starts
Rscript -e 'install.packages(c("pkgload", "devtools", "survival", "mvtnorm", "quantreg"))'
```

The scripts load the package source with `load_all(".")`, so the installed
version of recurSurvTests on the cluster does not matter. Results directories named `results/` are gitignored; copy the
summary CSVs into the repository once the runs are done.

All seven runs (eight jobs) can be submitted at the same time: no run reads
another's output and no two write to the same file. Runs 4 and 6 overwrite
the committed local smoke results, which is intended. Peak request if
everything starts at once: about 176 cores; SLURM queues whatever exceeds
your limits. Consider `--time=24:00:00` for run 2, since it now fits the
jackknife as well.

## Checking progress and resuming

Runs 3–7 log through `data-raw/sim-progress.R`. Each job prints a header
(node, R version, SLURM job and task ids, settings) and then one timestamped
line per chunk (about 20 per design):

```
[2026-12-16 14:02:11] PH-PS: 480/2000 (24.0%) elapsed 31.2 min, ETA 98.8 min, 0 error(s)
```

```sh
squeue -u $USER                                   # what is queued / running
sacct -u $USER -S today --format=JobID,JobName%20,State,Elapsed,MaxRSS
tail -f data-raw/slurm-logs/wc-reg-arr-<jobid>_<task>.out   # live progress
grep -h "ETA" data-raw/slurm-logs/*.out | tail    # latest line of every job
```

After every chunk the completed replicates are saved to
`data-raw/<study>/checkpoints/` (gitignored). If a job hits TIMEOUT or is
killed, **resubmit the identical command**: it reads the checkpoint, prints
`resuming from checkpoint ... with k/n done`, and runs only the rest (seeds
depend on the replicate number, so the results are the same as an
uninterrupted run). The checkpoint is deleted after a clean finish. Set
`SIM_CHECKPOINT=false` to turn checkpointing off, `SIM_CHUNKS=50` for finer
progress, or `SIM_KEEP_CHECKPOINT=true` to keep the file.

Runs 1 and 2 predate the helper: they print a text progress bar and a message
every few hundred replicates, and save only at the end of each array task.

The two regression jobs submitted on 2026-12-16 (`wc-reg`, `wc-reg120`)
used the older, uncapped script; cancel them (`scancel`). Run 5 is done.

Priorities: 1 and 2 decide whether the new `jackknife_df` default stands; 3
decides the defaults of the comparison tests; 4–7 support claims made for new
functions.

## 1. Calibration of the `wc_logrank_k()` inference options (6 tasks)

```sh
sbatch data-raw/wc-logrank-k-diagnostics/simulation.sbatch
# after all six tasks:
Rscript data-raw/wc-logrank-k-diagnostics/aggregate.R
```

- Tasks 1–4: the K = 3 PSG null at N = 135 (unbalanced and balanced), 270
  and 540.
- Tasks 5–6: Behrens–Fisher nulls, 7 vs 21 subjects with frailty SD 0.3 vs
  0.9; task 6 puts the large spread in the small arm.
- 5,000 replicates; B = 999. Every option is recorded: chi-square, HC0-df,
  jackknife-df, studentized permutation, and plain permutation for tasks 5–6.
- Cost: about 3 s per replicate for task 1 and 1 s for tasks 5–6, so 1–4 h
  per task. The 24 h limit is ample.
- What it settles: whether `jackknife_df` holds size at 5% across N, and how
  badly every option fails in the reversed Behrens–Fisher design (the local
  200-replicate smoke run gave 13–16%).

## 2. Power of the published test and the new default (80 cells)

```sh
sbatch data-raw/wc-logrank-power/simulation.sbatch
Rscript data-raw/wc-logrank-power/aggregate.R
```

`simulate.R` now records `p_rho0_jackknife` and `p_rho1_jackknife` next to the
chi-square p-values, and `aggregate.R` reports power for all four. The
jackknife adds about 0.05–0.2 s per fit at these sizes. What it settles:
how much power the default gives up relative to the chi-square test where
both hold size.

## 3. Comparison tests at scale, including Behrens–Fisher (10 cells)

```sh
sbatch data-raw/wc-compare-validation/simulation.sbatch
```

- One array task per cell; 5,000 replicates, B = 999, 8 cores per task.
- New cells: `bf_7v21`, `bf_7v21_reversed` and `bf_28v84_reversed`. They use
  the same Behrens–Fisher generator as item 1, so the Phase 3 tests can be
  compared with `wc_logrank()`. Each replicate now also records `lh_jk` and
  `lh_perm`.
- Cost: the local 200-replicate run took roughly 2–4 s per replicate with
  B = 199, so plan on 10–20 s per replicate with B = 999. With 8 cores that is
  2–4 h per cell, longer for the 30 vs 90 cells.
- What it settles: whether permutation should remain the default for the
  late-weighted, supremum and MaxCombo tests, and whether any of them is
  usable when the arms differ in frailty spread.

## 4. Frailty test (`gap_frailty_test()`)

```sh
sbatch --job-name=frailty --cpus-per-task=16 --mem=16G --time=24:00:00 --output=data-raw/slurm-logs/%x-%j.out \
  --wrap 'source ~/.bash_profile; REPS=2000 BOOT=999 CORES=16 Rscript data-raw/frailty-test-validation/simulate.R'
```

The local 500-replicate run (B = 199) is in
`data-raw/frailty-test-validation/results-summary.csv`. The HPC run tightens
the size estimates to ±1%. The `serial_no_frailty` scenario shows how often
serial dependence alone triggers the test, which the documentation warns
about.

## 5. Weighted Cox regression and proportional-hazards checks

**Done (2026-12-16, run locally):** `results-2000-60-999-14-*` and
`results-2000-120-999-14-*`. The commands below are kept for reference; the
script now caps each subject at 1,000 completed gaps (`WC_REG_MAX_GAPS`), so
a rerun finishes in minutes per design.

```sh
sbatch --job-name=wc-reg --cpus-per-task=16 --mem=16G --time=24:00:00 --output=data-raw/slurm-logs/%x-%j.out \
  --wrap 'source ~/.bash_profile; Rscript data-raw/wc-regression-validation/simulate.R 2000 60 999 16'
sbatch --job-name=wc-reg120 --cpus-per-task=16 --mem=16G --time=24:00:00 --output=data-raw/slurm-logs/%x-%j.out \
  --wrap 'source ~/.bash_profile; Rscript data-raw/wc-regression-validation/simulate.R 2000 120 999 16'
```

If those jobs time out (the old all-design script saved nothing until every
design finished), pull and rerun with one array task per design instead; each
task saves its own files, checkpoints every chunk, and the seeds match the
all-design run:

```sh
sbatch --export=ALL,N_SUB=60  data-raw/wc-regression-validation/simulation.sbatch
sbatch --export=ALL,N_SUB=120 data-raw/wc-regression-validation/simulation.sbatch
```

The arguments are reps, n, B and cores. Output goes to
`results-<args>-summary.csv`. What it settles: whether the 7–9% size of
`wc_ph_test()` without frailty is real, which would make a jackknife-type
correction for the proportional-hazards checks the next piece of work.

## 6. Quantile regression (`wc_quantreg()`)

```sh
sbatch --job-name=wc-qr --cpus-per-task=16 --mem=16G --time=24:00:00 --output=data-raw/slurm-logs/%x-%j.out \
  --wrap 'source ~/.bash_profile; REPS=1000 BOOT=500 CORES=16 Rscript data-raw/wc-quantreg-validation/simulate.R'
```

It reports bias and percentile-bootstrap coverage at tau = 0.25, 0.5 and 0.75
for 40 and 100 subjects, against unweighted Peng–Huang regression on all gaps.

## 7. Assumption diagnostics at 60 subjects

```sh
sbatch --job-name=diag60 --cpus-per-task=16 --mem=16G --time=24:00:00 --output=data-raw/slurm-logs/%x-%j.out \
  --wrap 'source ~/.bash_profile; Rscript data-raw/diagnostics-validation/simulate.R 2000 60 999 16'
```

## 8. Subject-count x gap-count null grid (roadmap 1c; 15 cells)

```sh
sbatch data-raw/wc-logrank-null-grid/simulation.sbatch
# after all 15 tasks:
Rscript data-raw/wc-logrank-null-grid/aggregate.R
git add data-raw/wc-logrank-null-grid/results-summary.csv
```

n = 12, 28, 60, 136, 272 subjects (arms 1:3) by about 20, 200, 2000 gaps per
subject, 2,000 null replicates per cell, rho = 0 and 1. It reports the
asymptotic, jackknife and permutation sizes, median nu_hat / n and the
prediction 2 / (kappa - 1) from `docs/jackknife-theory.md`. The largest cell
takes about 25 s per replicate per core (about 2 h on 8 cores); the rest are
much faster. Progress and checkpoints as described above; resubmit one cell
with `--array=<k>`. It settles whether size depends on n but not on the
number of gaps per subject, as the theory predicts.

## 9. Null grid truncated at the 90th percentile of pooled gaps (15 cells)

**Done (2026-12-16, job 38368284).** Truncation brings the rho = 0
jackknife sizes to 4.0–5.9% for n ≥ 28; see `docs/small-sample-correction.md`.

```sh
sbatch --export=ALL,GRID_TAU_Q=0.9 --job-name=wc-grid-tau90 \
  data-raw/wc-logrank-null-grid/simulation.sbatch
# after all 15 tasks:
TAU_SUFFIX=-tau90 Rscript data-raw/wc-logrank-null-grid/aggregate.R
git add data-raw/wc-logrank-null-grid/results-summary-tau90.csv
```

Same grid, seeds and settings as run 8. Each data set is truncated at the
90th percentile of its own pooled completed gaps. That cutoff uses no
labels, so permutation stays exact. The output files carry a `-tau90`
suffix, so run 8's results are not touched.

`docs/jackknife-theory.md` (Appendix A.2) proves that at rho = 0 the subject
scores are bounded only when tau is inside the support. A 6-replicate smoke
test at 272 subjects and 20 gaps each gave score kurtosis 7.3 (untruncated:
14.3) and nu_hat / n 0.32 (untruncated: 0.15). The run settles whether
truncation brings the rho = 0 sizes into line at moderate n. If it does, the
paper can recommend reporting a truncated analysis as a sensitivity check;
truncation stays off by default.

## Not needed

- `psg-validation-simulations`, `wc-logrank-k-validation-simulation` and the
  Zhao tables: those scripts now pin `inference = "asymptotic"`, so their
  published results stand.
