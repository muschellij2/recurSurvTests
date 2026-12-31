# Replication materials

For "recurSurvTests: Estimation and Inference for Recurrent Gap Times in R"
(John Muschelli; submitted to the *Journal of Statistical Software*).

Everything here runs from the root of the `recurSurvTests` source repository
(<https://github.com/muschellij2/recurSurvTests>) or of the replication
archive built from it by `replication/build-archive.sh`.

## Contents

| File | Purpose | Run time |
|---|---|---|
| `replication.R` | The single replication script. Runs every code example in the paper, writes Figures 1–2 to `replication/output/`, prints Tables 1–8 and the numbers computed in the text, then checks the numbers stated in the text against the stored simulation results, and ends with `sessionInfo()`. | about 1 minute |
| `replication.html` | Output of `replication.R` (made with `knitr::spin` via `rmarkdown::render`), for comparison with the paper. | |
| `simulations-quick.R` | Reduced rerun of the simulations behind Tables 3, 5 and 7 with fewer replicates, compared with the stored full runs in Monte Carlo standard errors. | about 16 minutes on 4 cores |
| `run-simulations.sh` | The full simulations, one named study at a time, with the exact settings that produced the stored results. | many core-hours; see below |
| `make-replication-script.R` | Regenerates `replication.R` from the manuscript source (`knitr::purl`). | seconds |
| `build-archive.sh` | Builds the replication archive (scripts and summary results, without raw replicate files). | seconds |

## Software

- R (4.4.0 used; R ≥ 4.1 expected to work) and `recurSurvTests` 0.1.1.
  Install it from the archive root with `R CMD INSTALL .` (or, once 0.1.1 is
  on CRAN, `install.packages("recurSurvTests")`). Version 0.1.0 from CRAN
  also works; see note 7.
- `replication.R`: `knitr` and `survival`. `replication.html` also needs
  `rmarkdown` and pandoc.
- Simulations: `pkgload` (the simulation scripts load the package from
  source), `parallel` (forked workers; on Windows run with 1 core), and for
  the PSG aggregation `tidyverse`. Some studies also use `quantreg` and
  `mvtnorm`, both in the package's Suggests.
- Manuscript: Quarto (≥ 1.4) with the bundled `quarto-journals/jss`
  extension in `vignettes/_extensions/`, and pdfLaTeX.

## 1. Tables, figures and in-text numbers (about 1 minute)

```sh
Rscript replication/replication.R
# or, with an HTML record of the output:
Rscript -e 'rmarkdown::render("replication/replication.R", knit_root_dir = getwd())'
```

Code examples use fixed seeds and reproduce the numerical results; printed
p-value formatting depends on the installed package version (note 7).
Tables 3–7 and Figure 2 are built from stored summaries of the simulations
in `data-raw/`. The final step (`data-raw/trace-manuscript-numbers.R`)
checks all 508 numerical claims in the manuscript and supplement against those summaries and
the example output; it prints "All claims match their sources" on success.

## 2. Reduced simulations (about 16 minutes on 4 cores)

```sh
Rscript replication/simulations-quick.R 4      # 4 cores
```

This reruns, with the same scripts and seeds as the full runs but fewer
replicates (and 199 instead of 999 resamples), the designs behind Table 7
(400 datasets per cell; the 20- and 200-gap columns), Table 3 (n = 60, 500
datasets) and the two-group rows of Table 5 (1,000 datasets per row).
Because these studies seed each replicate, the reduced run regenerates the
full run's first datasets. Table 6 is not included: its permutation tests
take about 20 core-seconds per dataset, so a useful reduced run would need
several hours; rerun it with `run-simulations.sh crossing`. For each rejection percentage it prints the stored
full-run value, the reduced value, and their difference divided by its
Monte Carlo standard error, z. Because the reduced datasets are the first n
of the full run's N, that standard error is sqrt(p(1 − p)(1/n − 1/N)), and
for the chi-square and jackknife references about 5% of comparisons should
have |z| > 2 by chance. The permutation and multiplier references also use
fewer resamples in the reduced run, so their |z| runs slightly larger. It works in a temporary copy, so stored results are
not changed.

## 3. Full simulations

`run-simulations.sh` reruns one study, several, or all:

```sh
bash replication/run-simulations.sh list
bash replication/run-simulations.sh null-grid crossing
```

Cluster studies submit Slurm job arrays (`sbatch --wait`) and then combine
the per-task output; adapt the `#SBATCH` lines in each `.sbatch` file to
your cluster. The stored results were produced on the Johns Hopkins JHPCE
cluster (R 4.3.2) and on a laptop (Intel Core i9-9980HK, R 4.4.0) between
2026-12-16 and 2026-12-22. Local run times were measured; cluster times are
per-task estimates (cluster logs were not kept).

| Study | Paper | Stored summary (under `data-raw/`) | Where, run time | Seeds |
|---|---|---|---|---|
| `regression` | Table 3 | `wc-regression-validation/results-2000-{60,120}-999-14-summary.csv` | laptop, 14 cores, 18 + 85 min | per replicate |
| `psg` | Table 4 | `psg-validation-results.csv` | cluster, 6,000 one-core tasks | per replicate |
| `k-validation` | Sec. 5.3 text | `wc-logrank-k-validation-results/wc-logrank-k-validation-results.csv` | cluster, 20 one-core tasks | per task |
| `k-diagnostics` | Table 5 (K = 3) | `wc-logrank-k-diagnostics/results.csv` | cluster, 6 tasks, 1–4 h each | per replicate |
| `compare` | Table 5 (two groups) | `wc-compare-validation/results/<cell>-summary.csv` | cluster, 10 tasks × 8 cores, 2–4 h each | per replicate (see note 2) |
| `power` | Sec. 5.3 text | `wc-logrank-power/results.csv` | cluster, 20 one-core tasks | per replicate |
| `crossing` | Table 6 | `wc-logrank-crossing/results-1000-999-summary.csv` | cluster, 18 tasks × 8–32 cores | per replicate |
| `null-grid` | Table 7 | `wc-logrank-null-grid/results-summary{,-tau90}.csv` | cluster, 2 × 15 tasks × 8 cores, ≤ 2 h each | per replicate |
| `truncation-power` | Sec. 5.3 text | `wc-logrank-truncation-power/results-2000-999-summary.csv` | laptop, 14 cores, 68 min | per replicate |
| `calibration` | Sec. 5.3 text | `calibration-open-issues/results-summary.csv`, `results-part3-summary.csv` | cluster, 39 tasks × 8 cores; part 3 laptop, 5 cores, 32 min | per replicate |
| `other-tests` | Supplement (other comparison tests) | `other-tests-validation/results-{stratified,trend,tost,interval}-2000-1000-199-summary.csv` | cluster, 66 tasks × 8 cores | core-dependent (8) |
| `cure` | Sec. 5.3 text | `wc-logrank-cure/results-2000-499-summary.csv` | laptop, 5 cores, 65 min | per replicate |
| `two-stage-rho` | Sec. 5.3 text | `two-stage-rho/results-summary.csv` | laptop, 5 cores, 64 min | core-dependent (5) |
| `dropout` | Sec. 5.3 text | `wc-dropout/results-1000-summary.csv` | laptop, 5 cores, 32 min | per replicate |
| `dense` | Sec. 5.3 text | `dense-structures/<design>/results-1000-500-999-summary.csv` | laptop, 5 cores, 63 + 85 min; cluster, 28 tasks × 8 cores | per replicate |
| `ci-coverage` | Sec. 5.3 text | `ci-coverage-extra/results-2000-499-summary.csv` | cluster, 12 tasks × 16 cores | per replicate |
| `tod-pilot` | Sec. 7 text | `exploratory/dense-pilots/tod-check-results.csv` | laptop, minutes | single seed |
| `frailty` | Sec. 5.2 text | `frailty-test-validation/results-summary.csv` | cluster, one 16-core job | per replicate |
| `quantreg` | Sec. 5.2 text | `wc-quantreg-validation/results-summary.csv` | cluster, one 16-core job | per replicate |
| `hlf` | Supplement (regression checks) | `wc-cox-check-hlf/results-1000-1000-summary.csv`, `comparison-*.csv` | laptop, 14 cores, 151 min | core-dependent (14) |
| `ph-two-covariate` | Supplement (regression checks) | `wc-ph-two-covariate/results-1000-1000-summary.csv` | laptop, 14 cores, 18 min | core-dependent (14) |
| `aft-check` | Supplement (regression checks) | `wc-aft-check/results-1000-400-200-summary.csv` | laptop, 14 cores, 32 min | core-dependent (14) |
| `aft-informative` | Supplement (regression checks) | `wc-aft-informative-counts/results-1000-400-200-summary.csv` | laptop, 5 cores, 84 min | core-dependent (5) |
| `first-gap` | Supplement (regression checks) | `wc-first-gap-test/results-2000-1000-200-summary.csv` | laptop, 5 cores, 133 min | core-dependent (5) |
| `rcif` | Sec. 5.1 text | `ss-rcif-causes/results-1000-499-summary.csv`, `results-jackknife-1000-summary.csv`, `variance-check-400-199-summary.csv` | cluster, 2 × 12 tasks × 8 cores; laptop, 5 cores, 68 min | per replicate |
| `metron` | Sec. 5.1 text; supplement (Sisuma–Sankaran) | `metron-table1/results-500-500{,-pow,-lit,-pow-lit}-summary.csv` | cluster, 4 × 12 tasks × 16 cores, 1–5 h each | core-dependent (16) |
| `zhao` | Sec. 5.3 text, supplement | `../docs/zhao-validation/comparison.csv` | cluster, 120 tasks × 4 cores | per task |
| `benchmark` | Sec. 4.3 | `benchmark-datasets/results.csv` | laptop, 1 core, 2.5 min | single seed |
| `timing` | Figure 2 | `timing/results.csv` | laptop; machine-specific | single seed |

"Per replicate" studies set the seed inside each replicate (base seed plus
design and replicate indices, documented in each script's header), so they
reproduce exactly on any number of cores. "Core-dependent" studies use
`parallel::mclapply` with L'Ecuyer-CMRG streams, so they reproduce exactly
only with the core count shown and an uninterrupted run; other core counts
give results that differ within Monte Carlo error. "Per task" studies seed
once per Slurm task and depend on the task split in `run-simulations.sh`.

### Notes

1. Each study folder's script header documents its design, arguments and
   seeds; `data-raw/*/NOTES.md` and `docs/small-sample-correction.md` give
   the write-ups behind the manuscript text.
2. `compare`: the seed uses the cell's position in the list of cells a
   process runs. The stored results ran one cell per Slurm task, so every
   cell used the same replicate seeds (common random numbers across
   designs). Run it as `run-simulations.sh` does to reproduce them.
3. `calibration`: part 3 is summarised separately from parts 1–2; the
   `calibration` entry in `run-simulations.sh` moves the part 1–2
   checkpoints aside and renames part 3's output, as was done for the
   stored files.
4. Per-task and per-cell intermediate files (`cells/`, `checkpoints/`) are
   not kept, so the combine steps need the arrays to be rerun.
   `data-raw/wc-logrank-power/results/` holds task files from an earlier
   run; `results.csv` comes from the rerun.
5. Raw per-replicate files (`*-raw.rds`, 88 MB in total) are in the GitHub
   repository but not in the replication archive, which keeps the
   summaries the paper uses.
6. Figure 2 reports wall-clock times on the laptop above; other machines
   give different times.
7. The paper was rendered with recurSurvTests 0.1.1, whose print methods
   show p-values below 0.001 as `<0.001`. Version 0.1.0 prints the
   same values in R's default format (for example, `2.08e-13` in the AFT
   example). The numerical results are the same; only the display differs.

## Manuscript

The manuscript source is `vignettes/jss-manuscript.qmd` with
`vignettes/references.bib`:

```sh
quarto render vignettes/jss-manuscript.qmd --to jss-pdf
```

It loads the package from source (`pkgload::load_all`) and reads the same
stored summaries as `replication.R`. The technical supplement is
`vignettes/jss-supplement.qmd`.
