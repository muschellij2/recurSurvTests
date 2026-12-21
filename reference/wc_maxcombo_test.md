# MaxCombo test over Fleming-Harrington weights for recurrent gap times (WRS)

Computes WRS Fleming-Harrington statistics
[`wc_fh_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_fh_test.md)
for several `(rho, gamma)` pairs and uses the maximum absolute
standardized statistic. The joint null covariance of the component
statistics is estimated from the stacked subject-level influence
vectors, so within-subject dependence of recurrent gaps is preserved in
both the variances and the correlations.

## Usage

``` r
wc_maxcombo_test(
  data,
  group,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  weights = list(c(0, 0), c(0, 1), c(1, 0), c(1, 1)),
  tau = Inf,
  alternative = c("two.sided", "greater", "less"),
  inference = c("permutation", "asymptotic", "jackknife_df"),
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

- weights:

  A list of length-2 numeric vectors `c(rho, gamma)`, or a two-column
  matrix. The default is the MaxCombo set of Lin et al. (2020): FH(0,0),
  FH(0,1), FH(1,0), FH(1,1).

- tau:

  Optional upper truncation time for the event-time grid.

- alternative:

  `"two.sided"` (max `|Z|`), `"greater"` (max `Z`: the second group has
  shorter gaps), or `"less"` (max `-Z`).

- inference:

  `"permutation"` (default; studentized subject-label permutation of the
  max statistic), `"asymptotic"` (multivariate normal with the HC0
  influence covariance via mvtnorm), or `"jackknife_df"` (jackknife
  covariance and a multivariate `t` with `floor(nu_hat)` df via
  mvtnorm). If mvtnorm is not installed the analytic options fall back
  to permutation with a warning. Analytic references warn when the
  smallest group has fewer than 15 subjects, and permutation warns above
  2000 subjects; see the *Small-sample inference* section of
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- B:

  Number of permutations.

- seed:

  Optional random seed.

## Value

A `wc_compare_test` list with component `z` statistics, their
correlation matrix, the max statistic, and the p-value.

## Details

The p-value accounts for the selection of the best weight. Components
with zero estimated variance are dropped. Lin et al. (2020) define
MaxCombo for independent subjects using the standard log-rank variance;
here the component statistics and their correlations are the WRS
versions for recurrent gap times. Existing implementations (for example
the `nph` and `maxcombo` packages) assume independent observations and
are not appropriate for clustered recurrent gaps.

Because the late-weighted components (`gamma > 0`) have heavy-tailed
subject contributions, the analytic references inherit their
over-rejection: in the PSG-shaped smoke test the multivariate-normal
version rejected 11.5% (7 vs 21) and 9% (30 vs 90) of null data sets,
and the jackknife multivariate-`t` version 9.5% and 8%. The studentized
permutation version held its level (4-4.5%) and is the recommended
choice.

## Calibration in package simulations

Null rejection rates at the 5% level from 5,000 replicates of PSG-shaped
data (B = 999; `data-raw/wc-compare-validation/`). Exchangeable arms:
equal frailty spread in both arms. Unequal spread: frailty SD 0.9 in the
small arm and 0.3 in the large arm, with the same marginal gap
distribution.

|  |  |  |  |  |
|----|----|----|----|----|
| Reference | 7 vs 21 | 30 vs 90 | Unequal spread, 7 vs 21 | Unequal spread, 28 vs 84 |
| permutation | 5.0 | 5.2 | 28.9 | 12.7 |
| jackknife | 9.5 | 7.3 | 20.9 | 11.0 |
| asymptotic (mvtnorm) | 10.6 | 8.4 | 26.4 | 13.7 |

Use the permutation reference, and avoid MaxCombo when the arms may
differ in frailty spread: its late-weighted components over-reject.

## References

Lin RS, Lin J, Roychoudhury S, Anderson KM, Hu T, Huang B, et al.
(2020). Alternative analysis methods for time to event endpoints under
nonproportional hazards: a comparative analysis. *Statistics in
Biopharmaceutical Research*, 12(2), 187-198.
[doi:10.1080/19466315.2019.1697738](https://doi.org/10.1080/19466315.2019.1697738)
.

Harrington DP, Fleming TR (1982). A class of rank test procedures for
censored survival data. *Biometrika*, 69, 553-566.

Luo X, Huang CY (2011). *Statistics in Medicine*, 30, 301-311.
[doi:10.1002/sim.4074](https://doi.org/10.1002/sim.4074) .

Genz A, Bretz F (2009). *Computation of Multivariate Normal and t
Probabilities*. Springer.

## Examples

``` r
dat <- data.frame(
  id = rep(1:6, each = 3), episode = rep(1:3, 6),
  gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1),
  status = rep(c(1, 1, 0), 6),
  arm = rep(c("A", "B"), each = 9)
)
wc_maxcombo_test(dat, group = "arm", episode = "episode", B = 99, seed = 1)
#> WRS MaxCombo test over Fleming-Harrington weights (recurrent gap times)
#> Estimand: Wang-Chang marginal recurrent gap-time survival (weighted hazard contrasts)
#> Groups: A (reference) vs B
#> Subjects: 6; inference: permutation
#> Statistic: 2.0033
#> p-value: 0.35
```
