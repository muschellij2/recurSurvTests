# Simulation benchmark for recurrent gap-time methods

This folder lets any method be run on **exactly the data sets** behind the
package's committed simulation results, and compared with the package's
methods in one long results format.

| File | Purpose |
|---|---|
| `generators.R` | `sim_*()` data generators, one per study, with the true target attached |
| `registry.R` | `benchmark_studies`: design cells, seeds, replicate counts, committed result files |
| `benchmark.R` | `benchmark_data()`, `run_benchmark()`, `existing_results()`, `summarise_benchmark()` |
| `verify.R` | checks that the generators reproduce the committed data and results |

## Studies

| Study | Design | Cells | Committed replicates | Source script |
|---|---|---|---|---|
| `cure` | two arms, cure fractions | 15 | 2,000 | `data-raw/wc-logrank-cure/` |
| `dropout` | two arms, frailty-linked dropout | 20 | 1,000 | `data-raw/wc-dropout/` |
| `crossing` | two arms, crossing or delayed effects | 16 | 1,000 | `data-raw/wc-logrank-crossing/` |
| `rcif_causes` | one sample, two causes depending on gap length | 12 | 1,000 | `data-raw/ss-rcif-causes/` |

All four share one gap model: log gap = 2 + subject frailty N(0, 0.5) +
gap noise N(0, 0.5), so the typical subject's gaps are log-normal(2, 1).
Follow-up, the arm effects and the causes are described in each script's
header.

Studies whose committed runs used parallel random-number streams
(`wc-aft-check`, `wc-aft-informative-counts`, `wc-cox-check-hlf`,
`wc-ph-two-covariate`) are not registered yet. Their data sets cannot be
regenerated one replicate at a time.

## Data

Each data set is a data frame in the package's long gap format: one row per
gap, the terminal censored gap last within a subject, with columns `id`,
`episode`, `gap` and `status`, plus `arm` or `cause`.

Replicate `r` of cell `k` is generated after
`set.seed(study$seed + 1e6 * k + r)`, which is the same seed the study script
used. `attr(data, "truth")` holds:

- `null`: whether the study's null hypothesis holds in this cell;
- `surv`: the true WC target survival per arm, as functions of gap time;
- `cif`: the true cause-specific cumulative incidence (RCIF study only).

```r
source("data-raw/benchmark/benchmark.R")   # from the package root
d <- benchmark_data("cure", cell = "null20_n100", rep = 1)
attr(d, "truth")$surv$A(5)
```

## Running a method

A method is a function `(data, cell)` that returns a named numeric vector,
for example `c(p.value = 0.03)` or `c(estimate = 0.4, std.error = 0.1)`. Each
call resets the seed to `study$seed + 1e6 * k + r + 5e5`, so randomized
methods are reproducible whatever other methods run alongside them.

```r
naive <- function(data, cell) {
  c(p.value = survival::survdiff(survival::Surv(gap, status) ~ arm,
                                 data = data)$pvalue)
}
mine <- run_benchmark("cure", list(naive_pooled_logrank = naive),
                      cells = c("null20_n100", "null20_n200"), reps = 300,
                      cores = 4)
ours <- existing_results("cure")
ours <- ours[ours$cell %in% mine$cell & ours$rep <= 300, ]
summarise_benchmark(rbind(mine, ours))
```

The naive pooled log-rank test, which treats every gap as independent,
rejected 38–40% under the null in this demonstration (300 replicates). On the
same data sets `wc_logrank()` rejected 5.3–5.7% with the jackknife reference
and 4.0–5.0% by permutation.

## Results format

Results are in long format, one row per study, cell, replicate, method and
quantity:

| study | cell | rep | method | quantity | value |
|---|---|---|---|---|---|

Quantity conventions:

- `p.value`: summarised as the percentage rejected at `alpha`;
- `cover_*`: 0/1 coverage, summarised as the percentage covered;
- `error_*`: estimate minus truth, summarised as the mean (bias);
- anything else, such as `estimate`, `std.error` or `nu_hat`: summarised as
  the mean.

`summarise_benchmark()` adds the Monte Carlo standard error and the cell's
design parameters.

`existing_results(study)` converts the package's committed per-replicate
results to this format. The method names say which package function and
reference were used, for example `wc_logrank_jackknife_rho0` or
`ss_rcif_shared_paper`.

## Checks

`Rscript data-raw/benchmark/verify.R` checks two things:

- each generator returns data identical to the study script's own generator
  for the same cell and seed;
- rerunning a deterministic package test on regenerated data reproduces the
  committed p-values.

Rerun it after editing a generator. A change in the order of random draws
breaks the match, so add a new generator instead.

## Adding a study

1. Write the study script with per-replicate seeding:
   `set.seed(seed + 1e6 * k + r)` immediately before generating data.
2. Copy its generator into `generators.R` with the same order of random draws,
   and attach the truth.
3. Register the cells, seed, replicate count, raw result file and column map
   in `registry.R`.
4. Add the study to `verify.R` and run it.
