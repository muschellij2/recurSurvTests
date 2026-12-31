# Recurrent gap-time Peto-Prentice test (Luo-Huang `G_rho*` with `rho = 1`)

A convenience wrapper for
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
with `rho = 1`, the recurrent gap-time analogue of the Peto-Prentice
generalized Wilcoxon test. It gives exactly the result of
`wc_logrank(..., rho = 1)`.

## Usage

``` r
wc_peto_test(
  data,
  group,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  rho = 1,
  ...
)
```

## Arguments

- data:

  A data frame in long recurrent gap-time format.

- group:

  Character scalar naming a subject-level two-group variable.

- id:

  Character scalar naming the subject identifier column.

- gap:

  Character scalar naming the gap-duration column.

- status:

  Character scalar naming the event indicator column.

- episode:

  Optional character scalar naming the within-subject episode order
  column.

- rho:

  Nonnegative rank-weight parameter; defaults to `1`. Supplying another
  value gives the corresponding
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
  test.

- ...:

  Further arguments passed to
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md),
  such as `tau`, `inference`, `B` and `seed`.

## Value

The list returned by
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

## Details

`rho = 1` weights each event time by the left-continuous pooled
Wang-Chang survival, so it emphasizes differences among short gaps and
down-weights the long gaps held by few subjects.

**When to use it.** In package simulations with subject frailty, the
`rho = 1` test with the default `"jackknife_df"` reference held its
level (2.4%-6.3% at the 5% level) in every null design studied,
including designs where the `rho = 0` log-rank analogue rejected up to
8.9%. Pre-specify it when between-subject frailty is plausible and the
expected difference involves short or typical gaps.

**When not to use it.** Because it down-weights long gaps, it has little
power for differences confined to the long-gap tail, and in package
crossing and delayed-effect simulations
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
with `rho = 0` was more powerful in most designs. When the difference
may lie in long gaps, pre-specify
[`wc_maxcombo_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_maxcombo_test.md),
which combines both weights (its permutation reference needs
exchangeable groups), or `rho = 0`.

Choosing `rho` after a frailty test is also possible: run
[`gap_frailty_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_frailty_test.md)
within each group and use `rho = 1` if either overdispersion p-value is
below 0.05. In package simulations this kept the level but gave no power
over pre-specifying `rho = 1`.

## References

Luo X, Huang CY (2011). Analysis of recurrent gap time data using the
weighted risk-set method and the modified within-cluster resampling
method. *Statistics in Medicine*, 30, 301-311.
[doi:10.1002/sim.4074](https://doi.org/10.1002/sim.4074) .

Peto R, Peto J (1972). Asymptotically efficient rank invariant test
procedures. *Journal of the Royal Statistical Society: Series A*,
135(2), 185-207. [doi:10.2307/2344317](https://doi.org/10.2307/2344317)
.

Prentice RL (1978). Linear rank tests with right censored data.
*Biometrika*, 65(1), 167-179.
[doi:10.1093/biomet/65.1.167](https://doi.org/10.1093/biomet/65.1.167) .

## See also

[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md),
[`wc_maxcombo_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_maxcombo_test.md),
[`gap_frailty_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_frailty_test.md)

## Examples

``` r
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)
dat <- data.frame(
  id = rep(1:6, each = 3),
  episode = rep(1:3, 6),
  gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 2, 6, 2, 5, 3),
  status = rep(c(1, 1, 0), 6),
  arm = rep(c("A", "B"), each = 9)
)
wc_peto_test(dat, group = "arm", episode = "episode")$p.value
#> [1] 0.520566
```
