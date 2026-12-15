# WRS null calibration diagnostic

The existing 20-task study gives a precise rejection estimate above 0.05 for
the 30/45/60-group PSG-shaped null. This diagnostic checks whether the excess
shrinks with more independent subjects or changes when the same total sample
size is allocated evenly, and compares the small-sample `inference` options of
`wc_logrank_k()`.

Tasks 1--4 are the original unbalanced N=135, balanced N=135, unbalanced
N=270, and unbalanced N=540 K=3 designs, using the original frailty,
burst/recovery, recording duration, and terminal censoring generator under
the global null.

Tasks 5 and 6 are Behrens--Fisher nulls (roadmap item 1d): 7 vs 21 subjects,
frailty SD 0.3 in one arm and 0.9 in the other. The within-subject log-gap SD
is set so that the total log-scale variance is 0.9^2 + 0.4^2 in both arms, and
the burst/recovery state is switched off so that gaps are i.i.d. given
frailty. The marginal gap-time distribution, which is the Wang--Chang
estimand of the test, is therefore the same in both arms, while frailty
spread and the number of gaps per subject differ. Task 5 puts the small
spread in the small arm; task 6 puts the large spread in the small arm.

Every replicate records, for rho = 0 and rho = 1:

- `p_chisq`: the documented chi-square (`inference = "asymptotic"`);
- `p_f`: the earlier fixed `F(q, n - q)` check;
- `p_hc0_df`, `p_jackknife_df`: HC0 or jackknife covariance with the
  effective-df F reference, plus `nu_hc0` and `nu_jackknife`;
- `p_permutation`: studentized subject-label permutation (`B` permutations);
- `p_plain_permutation` (tasks 5 and 6 only): an unstudentized label
  permutation, expected to fail when the arms are not exchangeable;
- `kurtosis_psi`: the kurtosis of the subject contributions.

Each design has 5,000 replicates by default. Environment variables:
`WC_K_DIAGNOSTIC_N_SIM`, `WC_K_DIAGNOSTIC_TASK_ID` (1--6),
`WC_K_DIAGNOSTIC_SEED`, `WC_K_DIAGNOSTIC_B` (default 999),
`WC_K_DIAGNOSTIC_RHO` (default `0,1`), and `WC_K_DIAGNOSTIC_OUTDIR`.

Run from the repository root with:

```sh
sbatch data-raw/wc-logrank-k-diagnostics/simulation.sbatch
```

Then summarize after all six tasks finish:

```sh
Rscript data-raw/wc-logrank-k-diagnostics/aggregate.R
```

Set `WC_K_DIAGNOSTIC_ALLOW_PARTIAL=true` to summarise a subset of tasks.
Task RDS files are written under `results/`; no summary is updated until all
tasks are present. A 200-replicate local smoke test took about 3 s per
replicate for task 1 and about 1 s per replicate for tasks 5 and 6, with
B = 999.
