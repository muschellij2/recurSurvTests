# Stratified K-group WRS rank test for recurrent gap times

Stratified version of the K-group Luo-Huang weighted-risk-set rank test
([`wc_logrank_k()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank_k.md))
with Fleming-Harrington weights. Within each stratum (for example site
or night) the pooled WRS hazard, expected group fractions and FH weights
are computed from that stratum's subjects only; the score vectors and
subject influence vectors are then summed across strata, and an omnibus
Wald statistic with `K - 1` degrees of freedom is formed.

## Usage

``` r
wc_stratified_test(
  data,
  group,
  strata,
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

- strata:

  Character scalar naming a subject-level stratum variable.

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

A `wc_compare_test` list with score vector, covariance, chi-square,
`df`, `F`/`df2` (for `"jackknife_df"`), `nu`, and `p.value`.

## Details

With a single stratum and `gamma = 0`, `inference = "asymptotic"`
reproduces
[`wc_logrank_k()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank_k.md).
Stratification targets a common within-stratum Wang-Chang curve
contrast; it does not estimate a marginal curve across strata.

## References

Luo X, Huang CY (2011). *Statistics in Medicine*, 30, 301-311.
[doi:10.1002/sim.4074](https://doi.org/10.1002/sim.4074) .

Harrington DP, Fleming TR (1982). *Biometrika*, 69, 553-566.

Fleming TR, Harrington DP (1991). *Counting Processes and Survival
Analysis*. Wiley.

## Examples

``` r
dat <- data.frame(
  id = rep(1:8, each = 3), episode = rep(1:3, 8),
  gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1,
          2, 2, 3, 5, 1, 2),
  status = rep(c(1, 1, 0), 8),
  arm = rep(rep(c("A", "B"), each = 6), 2),
  site = rep(c("s1", "s2"), each = 12)
)
wc_stratified_test(dat, group = "arm", strata = "site", episode = "episode",
                   inference = "asymptotic")
#> Warning: The smallest group has 4 subjects (< 15). Analytic references can over-reject with this few subjects, especially with frailty and rho = 0; consider inference = "permutation". Set options(recurSurvTests.min_arm = 0) to silence.
#> Stratified K-group FH-weighted WRS (Luo-Huang G_rho*-type) recurrent gap-time rank test
#> Estimand: Wang-Chang recurrent gap-time survival, within-stratum weighted hazard contrasts
#> Subjects: 8; inference: asymptotic
#> Statistic: 5.5351
#> p-value: 0.01864
```
