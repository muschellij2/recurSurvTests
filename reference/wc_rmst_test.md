# Restricted mean gap-time (RMST) difference test for Wang-Chang curves

Tests equality of restricted mean recurrent gap times
`mu_g(tau) = integral_0^tau S_g(u) du`, where `S_g` is the Wang-Chang
curve of group `g`, and reports the difference `mu_1 - mu_0` (second
group minus reference group).

## Usage

``` r
wc_rmst_test(
  data,
  group,
  tau,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  inference = c("permutation", "jackknife_df", "asymptotic"),
  conf.level = 0.95,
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

- tau:

  Positive, finite restriction time.

- id, gap, status, episode:

  Column names, as for
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- inference:

  `"permutation"` (default; studentized subject-label permutation of
  `(mu_1 - mu_0) / se`), `"jackknife_df"`, or `"asymptotic"`. Analytic
  references warn when the smallest group has fewer than 15 subjects,
  and permutation warns above 2000 subjects; see the *Small-sample
  inference* section of
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- conf.level:

  Confidence level for the reported interval (Wald, using the `t_nu`
  quantile for `"jackknife_df"` and the normal quantile otherwise).

- B:

  Number of permutations.

- seed:

  Optional random seed.

## Value

A `wc_compare_test` list with `rmst0`, `rmst1`, `estimate` (difference),
`se`, `statistic`, `p.value`, `conf.int`, `nu`, and per-subject
pseudo-values.

## Details

**The Wang-Chang restricted mean is a per-subject mean, not a per-event
mean.** When every subject has at least one completed gap the Wang-Chang
curve is the average of the subject empirical gap survival curves, so
`mu_g(tau)` equals the average over subjects of each subject's mean of
`min(gap, tau)` over completed gaps. A subject with 200 gaps and a
subject with 2 gaps count equally. The pooled per-event mean (each gap
weighted equally) is a different quantity and is dominated by subjects
with many events.

**Variance.** The variance is the two-sample (Welch-type) jackknife
variance computed from delete-one-subject pseudo-values within each
group; this is the subject-level influence-function variance of the WC
product limit and, for complete-gap data, equals the variance of the
subject restricted means. `"jackknife_df"` uses a `t` reference with
group-wise effective degrees of freedom: the smaller of the
normal-theory Welch-Satterthwaite df and a moment-matched
(kurtosis-sensitive) df computed from the squared pseudo-value
contributions. `tau` should lie within the support of completed gaps of
both groups.

## Calibration in package simulations

Null rejection rates at the 5% level from 5,000 replicates of PSG-shaped
data (B = 999; `data-raw/wc-compare-validation/`). Exchangeable arms:
equal frailty spread in both arms. Unequal spread: frailty SD 0.9 in the
small arm and 0.3 in the large arm, with the same marginal gap
distribution.

|  |  |  |  |  |
|----|----|----|----|----|
| Reference | 7 vs 21 | 30 vs 90 | Unequal spread, 7 vs 21 | Unequal spread, 28 vs 84 |
| permutation | 5.0 | 5.0 | 9.3 | 5.5 |
| jackknife | 5.8 | 5.1 | 8.3 | 5.3 |
| asymptotic | 8.1 | 5.6 | 12.1 | 6.2 |

The RMST difference was among the most robust tests in these designs.

## References

Wang MC, Chang SH (1999). *Journal of the American Statistical
Association*, 94, 146-153.

Royston P, Parmar MKB (2013). Restricted mean survival time: an
alternative to the hazard ratio for the design and analysis of
randomized trials with a time-to-event outcome. *BMC Medical Research
Methodology*, 13, 152.
[doi:10.1186/1471-2288-13-152](https://doi.org/10.1186/1471-2288-13-152)
.

Royston P, Parmar MKB (2016). Augmenting the logrank test in the design
of clinical trials in which non-proportional hazards of the treatment
effect may be anticipated. *BMC Medical Research Methodology*, 16, 16.
[doi:10.1186/s12874-016-0110-x](https://doi.org/10.1186/s12874-016-0110-x)
.

Andersen PK, Hansen MG, Klein JP (2004). Regression analysis of
restricted mean survival time based on pseudo-observations. *Lifetime
Data Analysis*, 10, 335-350.

## See also

[`recurrent_surv_rmst_ci()`](https://johnmuschelli.com/recurSurvTests/reference/recurrent_surv_rmst_ci.md),
[`wc_tost()`](https://johnmuschelli.com/recurSurvTests/reference/wc_tost.md).

## Examples

``` r
dat <- data.frame(
  id = rep(1:6, each = 3), episode = rep(1:3, 6),
  gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1),
  status = rep(c(1, 1, 0), 6),
  arm = rep(c("A", "B"), each = 9)
)
wc_rmst_test(dat, group = "arm", episode = "episode", tau = 4,
             inference = "jackknife_df")
#> Warning: The smallest group has 3 subjects (< 15). Analytic references can over-reject with this few subjects, especially with frailty and rho = 0; consider inference = "permutation". Set options(recurSurvTests.min_arm = 0) to silence.
#> Warning: Effective degrees of freedom nu_hat = 2.31 (< 20): a few subjects dominate the variance and the F/t reference can be too liberal or too conservative; consider inference = "permutation". Set options(recurSurvTests.min_nu = 0) to silence.
#> Wang-Chang restricted mean gap-time difference test
#> Estimand: difference in per-subject restricted mean recurrent gap time up to tau (Wang-Chang)
#> Groups: A (reference) vs B
#> Subjects: 6; inference: jackknife_df
#> Estimate: 0.83333
#> Statistic: 1.3363
#> Effective df (nu_hat): 2.306
#> p-value: 0.298
```
