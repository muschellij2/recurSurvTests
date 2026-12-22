# K-group Luo-Huang weighted-risk-set recurrent gap-time rank test

Extends the two-group
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
score-vector construction to `K >= 2` groups. It uses subject-level
influence vectors and their empirical covariance so repeated gaps remain
clustered. For two groups it is an omnibus version of
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
and gives the same statistic and p-value under every `inference` option.

## Usage

``` r
wc_logrank_k(
  data,
  group,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  rho = 0,
  tau = Inf,
  inference = c("jackknife_df", "asymptotic", "hc0_df", "permutation"),
  B = 999,
  seed = NULL
)
```

## Arguments

- data, group, id, gap, status, episode, rho, tau:

  As for
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- inference, B, seed:

  Reference distribution for the Wald statistic; see
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
  and the section *Small-sample inference* there.

## Value

A list with:

- `score`: the `K - 1` score vector `G` (first group is the reference);

- `cov`: the covariance of `G` used for the Wald statistic (HC0 for
  `"asymptotic"`, `"hc0_df"` and `"permutation"`; jackknife for
  `"jackknife_df"`), and `cov_hc0`, the HC0 covariance;

- `chisq`: the Wald statistic `T^2 = G' V^- G`; `df` its numerical rank
  `q`;

- `p.value`, `inference`, `nu_hat` (effective degrees of freedom of the
  covariance used), and, for the F references, `statistic_F`, `df1` and
  `df2`;

- for `"permutation"`, `B` and `permutation_statistic`;

- `subject_influence`, the `n x (K - 1)` matrix of subject contributions
  `psi_i`, and `detail`, the event-time table.

## Calibration with more than two groups

In package simulations with four groups of 20, 50 or 100 subjects
(exponential gaps, gamma frailty variance 0 or 0.5, `rho = 0`;
`data-raw/other-tests-validation/results-trend-2000-1000-199-summary.csv`),
the 3-df omnibus test rejected at the 5% level under the null:

|              |              |            |             |
|--------------|--------------|------------|-------------|
| Frailty      | jackknife_df | asymptotic | permutation |
| none         | 2.9-5.3      | 8.1-12.2   | 4.8-5.1     |
| variance 0.5 | 6.6-8.0      | 8.2-13.7   | 5.2-5.7     |

The jackknife is conservative with 20 subjects per group and no frailty,
and anti-conservative with frailty, as for the two-group test with
`rho = 0` (see
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)).
Prefer `inference = "permutation"` for the omnibus test when frailty is
likely and the groups can be assumed exchangeable under the null. For
ordered groups,
[`wc_trend_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_trend_test.md)
held 4.0-5.7% with the jackknife in the same simulations.

## References

Luo X, Huang CY (2011). Analysis of recurrent gap time data using the
weighted risk-set method and the modified within-cluster resampling
method. *Statistics in Medicine*, 30, 301-311.
[doi:10.1002/sim.4074](https://doi.org/10.1002/sim.4074) .

See
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
for the references supporting the small-sample `inference` options.

## Examples

``` r
dat <- data.frame(
  id = rep(1:9, each = 3), episode = rep(1:3, 9),
  gap = rep(c(1, 2, 4), 9) + rep(0:8, each = 3) / 10,
  status = rep(c(1, 1, 0), 9), arm = rep(c("A", "B", "C"), each = 9)
)
# Default: jackknife covariance with an effective-df F reference. With
# three subjects per group this warns that permutation is safer.
suppressWarnings(wc_logrank_k(dat, group = "arm", episode = "episode")$p.value)
#> [1] 3.61509e-11
wc_logrank_k(dat, group = "arm", episode = "episode",
  inference = "permutation", B = 199, seed = 1)$p.value
#> [1] 0.01
```
