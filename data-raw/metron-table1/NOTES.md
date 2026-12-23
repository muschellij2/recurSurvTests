# Sisuma and Sankaran (2022, METRON): what the paper specifies, and reproduction of Table 1

Paper: Sisuma MS, Sankaran PG (2022). Non-parametric test of recurrent
cumulative incidence functions for competing risks models. *METRON*, 80,
331-342. doi:10.1007/s40300-022-00228-x. Read 2026-12-22 (PDF in `pubs/`,
not distributed).

## What the paper specifies, against `ss_rcif_equal_causes_test()`

| Item | Paper | Package |
|---|---|---|
| Survival in the RCIF | Equation 2.8: S = exp(-Lambda), Lambda the WC-weighted cumulative hazard | Same (`ss_rcif()`, `S <- exp(-Lambda)`) |
| Cause-specific counting process | Equation 2.13: `a_i I(m_il >= 2) / m_il` with a cause-specific count `m_il` | `cause_weighting = "literal_eq15"` (the same printed form as Equation 15 of the 2023 *Statistica* paper); default `"shared"` uses the subject's `m_i*`. The literal form appears in both papers, so the non-additivity caveat applies to the METRON test too |
| Contrast | Equation 2.18: v_l(t) = integral of w d(F_l - F/k), at tau = largest monitoring time | Same (`.integrated_rcif_contrast()`, `tau = Inf`) |
| Statistic | Equation 2.19: Z = v' Sigma^- v, generalized inverse; chi-square(k - 1) (Theorem 2.1) | Helmert contrasts of v, Wald form; same rank |
| Covariance | Bootstrap: "draw observations with replacement from T_i1, ..., T_im_i, i = 1, ..., n", b replicates, (1/b) sum (v - v^a)^2 | `variance = "bootstrap"` resamples subjects. The paper's wording does not say whether subjects or gaps are resampled; resampling subjects keeps the within-subject dependence that the frailty model creates. The paper centres at the observed v (not the bootstrap mean); the package uses `cov()` (bootstrap mean) |
| Reference | chi-square(k - 1) | `p.value.chisq` (bootstrap); default jackknife uses an F reference |
| Weights | w = 1, sqrt(n), F_j, F; a(C_i) = 2 (simulation) or 1 (data) | `weight = NULL` (w = 1) or a function of the curve (w = F). Cause-specific F_j is not supported. `subject_weight = "one"` (a constant a_i cancels) |

Observations:

- **w = sqrt(n) is a constant**, so its statistic equals that of w = 1
  (Table 2: 21.17422 and 21.17423). The differences between the w = 1 and
  w = sqrt(n) rows of Table 1 (for example 0.0587 vs 0.051 at the null,
  n = 200) are therefore Monte Carlo and bootstrap noise: with 500
  replicates the Monte Carlo SE of a 5% rate is about 1 point.
- Equation 3.1 prints `lambda_l^alpha` in the denominator; under the stated
  hazards (cumulative z lambda_l t^alpha, z ~ Exp(1)) the marginal is
  F_l(t) = lambda_l t^alpha / (sum(lambda) t^alpha + 1), without the
  exponent. Probably a typo; it does not affect the nonparametric test.
- The warranty data of Section 4 (172 vehicles, Somboonsavatdee and Sen
  2015) are described as masked and are not public, so Table 2 cannot be
  reproduced.

## Table 1 reproduction (`simulate.R`, `simulate.sbatch`)

Design exactly as Section 3 (see the script header); 500 replicates and
500 bootstrap draws per cell, as in the paper. Each replicate gives four
p-values: the paper's method (subject bootstrap covariance, chi-square) and
the package default (jackknife, F), each with w = 1 and w = F.

Local run: cell 1 (null, n = 100). JHPCE: all 12 cells
(`sbatch data-raw/metron-table1/simulate.sbatch`).

Results so far (local, cell 1 only; `results-local-cell1-500-500-summary.csv`,
`run-cell1.log`; 38 minutes on 5 cores). These files are named apart from
the JHPCE results so the combine step does not overwrite them.

Null cell (lambda = 1, 1, 1; n = 100; 500 replicates; MC SE about 1
point), rejection % at 5%:

| Method | w = 1 | w = F |
|---|---|---|
| Paper, Table 1 (bootstrap, chi-square) | 6.7 | 5.0 |
| Package, bootstrap covariance + chi-square (paper's method) | 6.8 | 7.0 |
| Package default, jackknife + F | 4.2 | 5.4 |

- With w = 1 the package reproduces the paper's size (6.8% vs 6.7%).
- With w = F the package gives 7.0% against 5.0% printed, about 2 Monte
  Carlo SE apart; the full JHPCE run (n = 200 too) will show whether this
  is chance.
- The paper's bootstrap/chi-square method is slightly oversized, as the
  package's earlier RCIF simulations found (`data-raw/ss-rcif-causes/`);
  the jackknife default is calibrated here (4.2%, 5.4%).
- Mean 19.2 completed gaps per subject.

## Full Table 1 (JHPCE, 2026-12-22; `results-500-500-summary.csv`)

All 12 cells, 500 replicates, B = 500, no failed fits. Rejection % at 5%;
paper's values in brackets (bootstrap + chi-square).

| lambda | n | mean gaps | Boot w = 1 | Boot w = F | JK w = 1 | JK w = F |
|---|---|---|---|---|---|---|
| (1,1,1) | 100 | 19.5 | 5.8 [6.7] | 6.2 [5.0] | 4.8 | 4.6 |
| (1,2,1) | 100 | 33.2 | 100 [60] | 99.2 [65] | 100 | 99.2 |
| (1,3,1) | 100 | 52.2 | 100 [75] | 100 [70.8] | 100 | 100 |
| (1,4,1) | 100 | 74.5 | 100 [78.3] | 100 [74] | 100 | 100 |
| (1,5,1) | 100 | 100.6 | 100 [85.8] | 100 [75] | 100 | 100 |
| (2,3,4) | 100 | 165.2 | 100 [81.7] | 99.0 [79.4] | 100 | 99.0 |
| (1,1,1) | 200 | 19.2 | 7.0 [5.87] | 7.0 [5.0] | 6.2 | 6.0 |
| (1,2,1) | 200 | 33.5 | 100 [76] | 100 [67.5] | 100 | 100 |
| (1,3,1) | 200 | 52.3 | 100 [81.7] | 100 [75] | 100 | 100 |
| (1,4,1) | 200 | 73.6 | 100 [85] | 100 [77.5] | 100 | 100 |
| (1,5,1) | 200 | 100.4 | 100 [87.5] | 100 [85] | 100 | 100 |
| (2,3,4) | 200 | 162.6 | 100 [90] | 100 [85] | 100 | 100 |

Size. Pooling the local and JHPCE null cells at n = 100 (1,000
replicates, MC SE about 0.7 points): bootstrap/chi-square 6.3% (w = 1) and
6.6% (w = F) against the paper's 6.7% and 5.0%; jackknife 4.5% and 5.0%.
At n = 200 the bootstrap gives 7.0% for both weights against 5.87% and
5.0%, and the jackknife 6.2% and 6.0%. The paper's method is somewhat
oversized in our hands at both n, mostly beyond what the paper reports for
w = F. The jackknife is closer to 5% at n = 100 and about one MC SE above
it at n = 200.

Power does not reproduce. The paper reports 60-90%, rising slowly with
lambda_2; we get 99-100% in every alternative cell, for all four methods.
Under the design as printed the data are very informative: about 19 gaps
per subject at the null and 33-165 under the alternatives (Weibull shape
1/2 with an Exp(1) frailty gives many very short gaps before C = 2), and
the alternatives move a whole cause's share of events (for (1,2,1), cause
2 has half the events instead of a third). With thousands of events per
sample such a contrast cannot plausibly be detected only 60% of the time.
The paper's power numbers therefore imply a different (much less
informative) data-generating process than the one printed: for example a
smaller event rate or a shorter follow-up, a hazard parametrisation other
than the cumulative z lambda_l t^alpha, or gap-level rather than
subject-level resampling inflating the bootstrap variance. The paper does
not report the mean number of events per subject, so we cannot tell which.
Its size results are consistent with ours; its power results are not
comparable without that detail.


## Sensitivity to ambiguous design details (2026-12-22)

The printed design gives far more power than Table 1. Re-reading Section 3
shows three details that can be read more than one way:

1. **Hazard form.** Step 2 prints h_l(t | z) = z lambda_l alpha t^(alpha-1),
   with cumulative hazard z lambda_l t^alpha. The denominator of Equation 3.1,
   sum lambda_l^alpha t^alpha + 1, instead matches the cumulative hazard
   z (lambda_l t)^alpha. Under that form, causes occur in proportion to
   lambda_l^alpha: for (1,2,1), cause 2 has 41% of events instead of 50%.
   So Equation 3.1 may not be a typo (Observations, above); it may be the
   form actually simulated. `SIM_HAZARD=pow`, suffix `-pow`.
2. **Estimator.** Section 3 says the estimated F_l sometimes summed to more
   than 1, which was fixed with a "pooled adjustment algorithm". That can
   happen only with the literal cause-specific count m_il of Equation 2.13,
   which is `cause_weighting = "literal_eq15"`. `SIM_CW=literal_eq15`, suffix
   `-lit`. Our runs do not apply the adjustment, which the paper does not
   define.
3. **Bootstrap.** "Draw observations with replacement from T_i1, ..., T_im_i"
   could mean gaps rather than subjects. Step (v) gives only the variances of
   the v_l. Not varied here; we resample subjects and use the full
   covariance.

A fourth variant multiplies every lambda by 0.1 (`SIM_SCALE=0.1`, suffix
`-s0.1`, local, B = 199). It gives about 0.5 events per subject at the null.

### Results

All variants use 500 replicates and B = 500 (JHPCE), except `-s0.1`. Rejection
% at 5%, bootstrap/chi-square (the paper's method), w = 1 / w = F, n = 100.
Paper values are from Table 1.

| lambda | Paper | Printed | `-pow` | `-lit` | `-pow-lit` | `-s0.1` |
|---|---|---|---|---|---|---|
| (1,1,1) | 6.7 / 5.0 | 5.8 / 6.2 | 5.8 / 6.2 | 6.0 / 4.8 | 6.0 / 4.8 | 9.8 / 2.4 |
| (1,2,1) | 60 / 65 | 100 / 99.2 | 85.4 / 56.6 | 88.6 / 79.2 | 33.4 / 28.6 | 59.6 / 25.8 |
| (1,3,1) | 75 / 70.8 | 100 / 100 | 100 / 93.6 | 99.6 / 97.6 | 68.4 / 56.2 | 95.8 / 74.2 |
| (1,4,1) | 78.3 / 74 | 100 / 100 | 100 / 99.8 | 100 / 99.8 | 91.0 / 77.2 | 100 / 98.4 |
| (1,5,1) | 85.8 / 75 | 100 / 100 | 100 / 99.8 | 100 / 100 | 95.0 / 88.4 | 100 / 99.8 |
| (2,3,4) | 81.7 / 79.4 | 100 / 99.0 | 84.6 / 59.0 | 55.4 / 47.4 | 28.0 / 22.6 | 72.6 / 49.8 |

n = 200, same layout:

| lambda | Paper | Printed | `-pow` | `-lit` | `-pow-lit` | `-s0.1` |
|---|---|---|---|---|---|---|
| (1,1,1) | 5.87 / 5.0 | 7.0 / 7.0 | 7.0 / 7.0 | 6.0 / 5.2 | 6.0 / 5.2 | 6.4 / 3.2 |
| (1,2,1) | 76 / 67.5 | 100 / 100 | 98.8 / 83.0 | 99.4 / 97.2 | 61.8 / 46.6 | 89.2 / 64.6 |
| (1,3,1) | 81.7 / 75 | 100 / 100 | 100 / 99.6 | 100 / 100 | 95.0 / 88.0 | 100 / 99.2 |
| (1,4,1) | 85 / 77.5 | 100 / 100 | 100 / 100 | 100 / 100 | 98.6 / 96.8 | 100 / 100 |
| (1,5,1) | 87.5 / 85 | 100 / 100 | 100 / 100 | 100 / 100 | 100 / 99.2 | 100 / 100 |
| (2,3,4) | 90 / 85 | 100 / 100 | 98.0 / 78.6 | 83.6 / 72.4 | 42.0 / 32.2 | 97.4 / 81.6 |

Mean completed gaps per subject: printed and `-lit` 19 (null) to 165;
`-pow` and `-pow-lit` 19 to 55; `-s0.1` 0.5 to 2.4. The jackknife/F
default tracks the bootstrap within a few points in every cell. Its null
rates are 4.4%-6.2% across the four JHPCE variants.

### Conclusions

- **Type I error reproduces under every reading.** At both n, the null
  rates are 4.4%-7.0%, except at 0.5 events per subject (`-s0.1`), where
  w = 1 over-rejects at n = 100 (9.8% bootstrap, 7.8% jackknife) and
  w = F is conservative (2.2%-3.6%).
- **No reading reproduces the power column.** Table 1 is flat: it stays
  between 60% and 90%, rises little from n = 100 to n = 200, and gives
  (2,3,4) about the same power as (1,4,1) or (1,5,1). Every variant rises
  steeply with lambda_2 and with n. Each matches some cells and misses
  others: `-pow` matches (2,3,4) at n = 100 (84.6 vs 81.7) but overshoots
  (1,2,1) to (1,5,1); `-pow-lit` is near (1,3,1) to (1,5,1) at n = 100 but
  gives 28% for (2,3,4); `-s0.1` matches (1,2,1) at n = 100 only, and its
  power at n = 200 is 89%-100%, against 76%-90% published.
- **The literal estimator removes power for (2,3,4).** Dividing each gap
  by the subject's count of that cause shrinks the more frequent causes
  most. This pulls the cause-specific estimates toward each other, more so
  when all three rates differ. With `-lit`, (2,3,4) has less power than
  (1,2,1).
- **The weights behave oppositely.** In Table 1, w = F has more power than
  w = 1 in some cells (for example 65 vs 60 for (1,2,1), n = 100). In every
  variant here, w = F has less power than w = 1.
- The remaining candidates are the undefined pooled adjustment, gap-level
  resampling, a diagonal Sigma, or a different design. Settling it needs the
  authors' code. Questions are drafted in
  `docs/metron-author-clarification-email.md`.

`-s0.1` ran locally (5 cores, B = 199, about 8.5 h; `run-s0.1.log`). All 12
cells finished, but the script was edited during the run and its final
combine step failed with a parse error. The summary was produced afterwards
with `SIM_SCALE=0.1 SIM_COMBINE_ONLY=1 Rscript
data-raw/metron-table1/simulate.R 500 199`.
