# Ordered-trend WRS rank test for recurrent gap times

One-degree-of-freedom trend test across `K` ordered groups based on the
weighted-risk-set (Luo-Huang `G_rho*`-type) score with
Fleming-Harrington weights. The subject covariate is the numeric score
of the subject's group, which is equivalent to the contrast `c'U` of the
`K - 1` group score vector `U` with `c_k = s_k - s_1`.

## Usage

``` r
wc_trend_test(
  data,
  group,
  scores = NULL,
  strata = NULL,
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

  Character scalar naming a subject-level grouping variable with
  `K >= 2` levels (reference = first factor level, or smallest value).

- scores:

  Numeric group scores. Either named by group level, or unnamed and in
  the order of `levels(data[[group]])` for a factor (sorted unique
  values otherwise). Default `1, ..., K`.

- strata:

  Optional character scalar naming a stratum variable; if given, the
  score is summed over strata and permutation is within strata.

- id, gap, status, episode:

  Column names, as for
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- rho, gamma:

  Nonnegative Fleming-Harrington weight parameters.

- tau:

  Optional upper truncation time for the event-time grid.

- inference:

  `"permutation"` (default; group labels permuted within strata, Wald
  statistic recomputed), `"jackknife_df"` (jackknife covariance and
  Hotelling-type `F(q, nu_hat - q + 1)` reference), or `"asymptotic"`
  (HC0 chi-square). Analytic references warn when the smallest group has
  fewer than 15 subjects, and permutation warns above 2000 subjects; see
  the *Small-sample inference* section of
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- B:

  Number of permutations.

- seed:

  Optional random seed.

## Value

A `wc_compare_test` list with the score `G`, `se`, `z`, `p.value`, `nu`,
and the scores used. Positive `z` means groups with higher scores have
shorter gaps (more completed gaps than expected).

## Details

A 1-df trend test is typically better calibrated in small samples than
the `(K - 1)`-df omnibus test, because a scalar variance estimate is
less noisy than a covariance matrix. With two groups and scores `0, 1`
in first-appearance order it reproduces
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
(`gamma = 0`, `inference = "asymptotic"`).

## References

Luo X, Huang CY (2011). *Statistics in Medicine*, 30, 301-311.
[doi:10.1002/sim.4074](https://doi.org/10.1002/sim.4074) .

Tarone RE (1975). Tests for trend in life table analysis. *Biometrika*,
62, 679-682.

Harrington DP, Fleming TR (1982). *Biometrika*, 69, 553-566.

## Examples

``` r
dat <- data.frame(
  id = rep(1:9, each = 3), episode = rep(1:3, 9),
  gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1,
          2, 2, 3, 5, 1, 2, 6, 4, 3),
  status = rep(c(1, 1, 0), 9),
  dose = rep(c("low", "mid", "high"), each = 9)
)
wc_trend_test(dat, group = "dose", episode = "episode",
              scores = c(low = 0, mid = 1, high = 2), inference = "asymptotic")
#> Warning: The smallest group has 3 subjects (< 15). Analytic references can over-reject with this few subjects, especially with frailty and rho = 0; consider inference = "permutation". Set options(recurSurvTests.min_arm = 0) to silence.
#> Ordered-trend FH-weighted WRS (Luo-Huang G_rho*-type) recurrent gap-time rank test
#> Estimand: Wang-Chang marginal recurrent gap-time survival (1-df trend in weighted hazard contrast)
#> Subjects: 9; inference: asymptotic
#> Statistic: -1.2791
#> p-value: 0.2009
```
