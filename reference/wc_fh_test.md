# Fleming-Harrington weighted recurrent gap-time rank test (WRS)

Two-sample Fleming-Harrington `G(rho, gamma)` weighted rank test for
Wang-Chang marginal recurrent gap-time survival, built on the Luo-Huang
weighted-risk-set (WRS) representation. The weight at completed gap time
`t` is `S(t-)^rho * (1 - S(t-))^gamma`, where `S` is the pooled
Wang-Chang curve. With `gamma = 0` this is exactly the Luo-Huang
`G_rho*` statistic of
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md);
`rho = gamma = 0` is the recurrent gap-time log-rank analogue. Positive
`gamma` emphasizes late (long-gap) differences.

## Usage

``` r
wc_fh_test(
  data,
  group,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  rho = 0,
  gamma = 0,
  tau = Inf,
  inference = c("permutation", "jackknife_df", "asymptotic"),
  B = 999,
  seed = NULL
)
```

## Arguments

- data:

  A data frame in long recurrent gap-time format (one row per gap, final
  row per subject censored).

- group:

  Character scalar naming a subject-level two-group variable. The first
  group (first factor level, or smallest value) is the reference.

- id, gap, status, episode:

  Column names, as for
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- rho, gamma:

  Nonnegative Fleming-Harrington weight parameters.

- tau:

  Optional upper truncation time for the event-time grid.

- inference:

  One of `"permutation"` (studentized subject-label permutation;
  default), `"jackknife_df"` (delete-one-subject jackknife variance with
  an effective-degrees-of-freedom `t` reference), or `"asymptotic"` (HC0
  subject-sandwich normal reference, identical to
  `wc_logrank(inference = "asymptotic")`). Analytic references warn when
  the smallest group has fewer than 15 subjects, and permutation warns
  above 2000 subjects; see the *Small-sample inference* section of
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- B:

  Number of permutations.

- seed:

  Optional random seed.

## Value

An object of class `wc_compare_test` (a list) with the score `G`,
standard error, `z`, `p.value`, `nu` (effective df; `Inf` unless
`inference = "jackknife_df"`), subject influence contributions, and an
event-time `detail` data frame. Positive `z` means the second group has
more completed gaps than expected at a given WRS risk, i.e. shorter
gaps.

## Details

**Estimand.** The test compares Wang-Chang marginal gap-time survival
curves; it is not a test of calendar-time mean cumulative functions and
not a recurrent cumulative-incidence contrast. It is a Luo-Huang-type
WRS statistic, not an implementation of the exact Zhao et al. (2020)
tests.

**Inference.** The HC0 subject sandwich over-rejects with few subjects
and frailty because the variance estimate is noisy (its effective
degrees of freedom are far below the number of subjects).
`"jackknife_df"` uses the delete-one-subject jackknife variance and
refers `z` to a `t` distribution with
`nu_hat = 2 V^2 / sum_i (c_i^2 - V/n)^2` degrees of freedom (scaled
chi-square moment match). `"permutation"` permutes subject group labels
and recomputes the studentized statistic `|G / se|`; it is exact when
the arms are exchangeable under the null and, being studentized,
asymptotically valid when the arms differ in censoring or frailty spread
(Janssen 1997; Brendel et al. 2014). With `gamma > 0` the weight
concentrates on long gaps, where only a few high-frailty subjects
remain, and the HC0 normal reference is badly anti-conservative: in a
PSG-shaped smoke test (`data-raw/wc-compare-validation/`) FH(0,1)
rejected 17% of null data sets at 7 vs 21 subjects and 10.5% at 30 vs
90, against 4-4.5% for the permutation version. Use `"permutation"`
whenever `gamma > 0`.

## Calibration in package simulations

Null rejection rates at the 5% level from 5,000 replicates of PSG-shaped
data (B = 999; `data-raw/wc-compare-validation/`). Exchangeable arms:
equal frailty spread in both arms. Unequal spread: frailty SD 0.9 in the
small arm and 0.3 in the large arm, with the same marginal gap
distribution.

|  |  |  |  |  |
|----|----|----|----|----|
| Test | 7 vs 21 | 30 vs 90 | Unequal spread, 7 vs 21 | Unequal spread, 28 vs 84 |
| FH(0,0) permutation | 5.2 | 4.6 | 11.7 | 6.5 |
| FH(0,0) jackknife | 5.7 | 5.1 | 9.3 | 5.7 |
| FH(0,1) permutation | 4.9 | 5.1 | 29.1 | 13.5 |
| FH(0,1) asymptotic | 14.1 | 9.7 | 30.1 | 15.2 |

Late-weighted tests (`gamma > 0`) are not robust to unequal frailty
spread between arms, even with permutation and 28 vs 84 subjects.

## References

Harrington DP, Fleming TR (1982). A class of rank test procedures for
censored survival data. *Biometrika*, 69, 553-566.
[doi:10.1093/biomet/69.3.553](https://doi.org/10.1093/biomet/69.3.553) .

Luo X, Huang CY (2011). Analysis of recurrent gap time data using the
weighted risk-set method and the modified within-cluster resampling
method. *Statistics in Medicine*, 30, 301-311.
[doi:10.1002/sim.4074](https://doi.org/10.1002/sim.4074) .

Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent
survival function. *Journal of the American Statistical Association*,
94, 146-153.

Janssen A (1997). Studentized permutation tests for non-i.i.d.
hypotheses and the generalized Behrens-Fisher problem. *Statistics &
Probability Letters*, 36, 9-21.
[doi:10.1016/S0167-7152(97)00043-6](https://doi.org/10.1016/S0167-7152%2897%2900043-6)
.

Brendel M, Janssen A, Mayer CD, Pauly M (2014). Weighted logrank
permutation tests for randomly right censored life science data.
*Scandinavian Journal of Statistics*, 41, 742-761.
[doi:10.1111/sjos.12059](https://doi.org/10.1111/sjos.12059) .

## See also

[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md),
[`wc_maxcombo_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_maxcombo_test.md).

## Examples

``` r
dat <- data.frame(
  id = rep(1:6, each = 3), episode = rep(1:3, 6),
  gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1),
  status = rep(c(1, 1, 0), 6),
  arm = rep(c("A", "B"), each = 9)
)
wc_fh_test(dat, group = "arm", episode = "episode", rho = 0, gamma = 1,
           inference = "asymptotic")
#> Warning: The smallest group has 3 subjects (< 15). Analytic references can over-reject with this few subjects, especially with frailty and rho = 0; consider inference = "permutation". Set options(recurSurvTests.min_arm = 0) to silence.
#> Fleming-Harrington weighted WRS (Luo-Huang G_rho*-type) recurrent gap-time rank test
#> Estimand: Wang-Chang marginal recurrent gap-time survival (weighted hazard contrast)
#> Groups: A (reference) vs B
#> Subjects: 6; inference: asymptotic
#> Statistic: -2.0033
#> p-value: 0.04515
```
