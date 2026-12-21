# Order-specific gap equality and episode-trend diagnostic

Tests whether the completed gap at a given order (by default the first)
has the same distribution as a subject's other completed gaps, and
whether gap length trends with episode number. Both are consequences of
the within-subject exchangeability (renewal given frailty) that the
Wang-Chang estimator assumes. A structural first gap, such as
sleep-onset latency or a first interval measured from an arbitrary
origin, is the typical violation.

## Usage

``` r
gap_order_test(
  data,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  order = 1L,
  min_gaps = 3L,
  B = 999,
  seed = NULL
)
```

## Arguments

- data:

  A data frame in long gap-time format with one row per observed gap.

- id:

  Character scalar naming the subject identifier column.

- gap:

  Character scalar naming the gap-duration column.

- status:

  Character scalar naming the event indicator column. Completed
  recurrent gaps are coded `1`; the final censored gap is coded `0`.

- episode:

  Optional character scalar naming the within-subject episode order
  column.

- order:

  Positive integer: the gap order compared against the rest.

- min_gaps:

  Minimum number of completed gaps for a subject to enter the
  episode-trend statistic (default 3; a subject with two gaps has a
  within-subject Spearman correlation of exactly +1 or -1).

- B:

  Number of within-subject permutations (at least 19).

- seed:

  Optional random-number seed.

## Value

A list of class `"wc_diagnostic"` whose `results` data frame has one row
per statistic:

- `"order_vs_rest"`: the standardized weighted log-rank score comparing
  order-`order` gaps with the subject's other completed gaps. Positive
  values mean the order-`order` gap tends to be *shorter* (higher
  hazard).

- `"episode_trend"`: the mean over subjects of the within-subject
  Spearman correlation between episode number and gap length. Positive
  values mean gaps lengthen over successive episodes.

The list also contains the observed medians of order-`order` gaps and of
the other completed gaps.

## Details

Only completed gaps (`status = 1`) are used; the terminal censored gap
is a residual time and is excluded.

*Order statistic.* Every completed gap of subject `i` receives the
Wang-Chang weight `w_i = 1 / k_i`, where `k_i` is the subject's number
of completed gaps. With the weighted Nelson-Aalen cumulative hazard
`Lambda_w(t)` of the pooled completed gaps, the weighted-risk-set
log-rank score comparing order-`order` gaps with the rest is linear in
the gap labels, with gap score `a(y) = 1 - Lambda_w(y)`. The statistic
is `U = sum_i w_i {a(y_{i,order}) - mean_j a(y_ij)}` over subjects with
at least `max(2, order)` completed gaps, standardized by its exact
permutation variance `sum_i w_i^2 var_j a(y_ij)`.

*Trend statistic.* The mean of within-subject Spearman correlations
between episode number and gap length over subjects with at least
`min_gaps` completed gaps. Subjects are weighted equally, matching the
Wang-Chang estimand.

**Null distribution.** Under renewal given frailty with censoring
independent of the gaps, the joint law of a subject's completed gaps
given the observation window is symmetric in their order, even though
the window makes them dependent. Uniformly permuting the order of each
subject's completed gaps, independently across subjects, is therefore an
exact null for the exchangeability hypothesis. Monte-Carlo p-values
`(1 + #{|T* - c| >= |T - c|}) / (B + 1)`, with `c` the mean of the
observed and permuted statistics, are exactly valid for any `B`. Naive
tests that treat gaps as independent (for example, a Kendall's tau of
gap versus episode) are not valid, because the window induces negative
dependence among a subject's gaps.

The order statistic is related to the nonparametric order-specific
gap-time tests of Lin and Ying (2001) and the trend analysis of Wang and
Chen (2000). Those methods handle censoring of later gaps directly; this
diagnostic instead conditions on the observed completed gaps and uses
the permutation null.

## References

Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent
survival function. *Journal of the American Statistical Association*,
94, 146-153.
[doi:10.1080/01621459.1999.10473831](https://doi.org/10.1080/01621459.1999.10473831)
.

Lin DY, Ying Z (2001). Nonparametric tests for the gap time
distributions of serial events based on censored data. *Biometrics*, 57,
369-375.
[doi:10.1111/j.0006-341X.2001.00369.x](https://doi.org/10.1111/j.0006-341X.2001.00369.x)
.

Wang MC, Chen YQ (2000). Nonparametric and semiparametric trend analysis
for stratified recurrence times. *Biometrics*, 56, 789-794.
[doi:10.1111/j.0006-341X.2000.00789.x](https://doi.org/10.1111/j.0006-341X.2000.00789.x)
.

## See also

[`gap_serial_association()`](https://johnmuschelli.com/recurSurvTests/reference/gap_serial_association.md),
[`gap_drift_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_drift_test.md),
[`wc_diagnostics()`](https://johnmuschelli.com/recurSurvTests/reference/wc_diagnostics.md)

## Examples

``` r
set.seed(3)
sim <- do.call(rbind, lapply(1:12, function(i) {
  g <- c(rexp(1, 0.3), rexp(30, 1))
  k <- sum(cumsum(g) < 12) + 1
  g <- g[seq_len(k)]
  g[k] <- 12 - sum(g[-k])
  data.frame(id = i, gap = g, status = c(rep(1, k - 1), 0))
}))
gap_order_test(sim, B = 199, seed = 4)$results
#>       statistic    estimate p.value p.value_normal n_subjects
#> 1 order_vs_rest -3.73474290   0.005   0.0001879071         11
#> 2 episode_trend -0.09096661   0.365             NA         11
#>                                                null
#> 1 within-subject permutation of completed-gap order
#> 2 within-subject permutation of completed-gap order
```
