# Simultaneous max-t band for the difference of Wang-Chang curves

Convenience wrapper for
`wc_curve_test(..., statistic = "ks", local = TRUE)` that reports where
in gap time two Wang-Chang curves differ.

## Usage

``` r
wc_interval_test(
  data,
  group,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  tau = Inf,
  inference = c("permutation", "asymptotic"),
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

- id, gap, status, episode:

  Column names, as for
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- tau:

  Upper limit of the gap-time domain. `Inf` uses the largest completed
  gap; a finite `tau` within the bulk of the data is recommended,
  because the far tail rests on few subjects. In package simulations the
  simultaneous band covered the true difference in 72-89% of datasets
  when one group's survival fell to about 1% before `tau`, and in 90-95%
  when only times with that survival at least 0.05 were counted
  (`data-raw/interval-band-check/`).

- inference:

  `"permutation"` (default; studentized subject-label permutation, see
  Details), `"asymptotic"` (Gaussian multiplier for `"ks"`, the
  Welch-Satterthwaite chi-square-mixture approximation for `"l2"` and
  `"cvm"`, normal for `"integrated"`), or `"jackknife_df"`
  (`"integrated"` only: `t` reference with effective df). Analytic
  references warn when the smallest group has fewer than 15 subjects,
  and permutation warns above 2000 subjects; see the *Small-sample
  inference* section of
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- conf.level:

  Confidence level of the simultaneous band.

- B:

  Number of permutations.

- seed:

  Optional random seed.

## Value

As
[`wc_curve_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_curve_test.md)
with `local = TRUE`.

## References

Westfall PH, Young SS (1993). *Resampling-Based Multiple Testing*.
Wiley.

Mrkvicka T, Myllymaki M, Jilek M, Hahn U (2020). *Kybernetika*, 56(3),
432-458.
[doi:10.14736/kyb-2020-3-0432](https://doi.org/10.14736/kyb-2020-3-0432)
.

Pini A, Vantini S (2017). *Journal of Nonparametric Statistics*, 29(2),
407-424.
[doi:10.1080/10485252.2017.1306627](https://doi.org/10.1080/10485252.2017.1306627)
.

## Examples

``` r
dat <- data.frame(
  id = rep(1:6, each = 3), episode = rep(1:3, 6),
  gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1),
  status = rep(c(1, 1, 0), 6),
  arm = rep(c("A", "B"), each = 9)
)
wc_interval_test(dat, group = "arm", episode = "episode", B = 99, seed = 1)$band
#>   time      diff        se      lower     upper differs
#> 1    1 0.0000000 0.2357023 -0.9428090 0.9428090   FALSE
#> 2    2 0.5000000 0.2357023 -0.4428090 1.4428090   FALSE
#> 3    3 0.3333333 0.3333333 -1.0000000 1.6666667   FALSE
#> 4    4 0.3333333 0.1666667 -0.3333333 1.0000000   FALSE
#> 5    5 0.1666667 0.1666667 -0.5000000 0.8333333   FALSE
#> 6    6 0.0000000 0.0000000         NA        NA   FALSE
```
