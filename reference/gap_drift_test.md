# Elapsed-time drift diagnostic for recurrent gaps

Tests whether gap length is associated with the elapsed time at which
the gap starts (for example, time since lights-off or sleep onset).
Under the Wang-Chang working model the gap distribution does not change
over a subject's follow-up. Drift with elapsed time, combined with
recording windows that differ between groups, confounds Wang-Chang
comparisons; see
[`wc_truncate_window()`](https://johnmuschelli.com/recurSurvTests/reference/wc_truncate_window.md).

## Usage

``` r
gap_drift_test(
  data,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  min_gaps = 3L,
  per_subject = FALSE,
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

- min_gaps:

  Minimum number of completed gaps for a subject to enter the
  episode-trend statistic (default 3; a subject with two gaps has a
  within-subject Spearman correlation of exactly +1 or -1).

- per_subject:

  Logical; if `TRUE`, also return per-subject correlations and
  least-squares slopes of gap length on start time.

- B:

  Number of within-subject permutations (at least 19).

- seed:

  Optional random-number seed.

## Value

A list of class `"wc_diagnostic"` whose `results` data frame has one row
(`"elapsed_time"`) giving the pooled within-subject correlation between
gap start time and gap rank, its mean under the permutation null, and
the permutation p-value. Positive values mean gaps lengthen as follow-up
proceeds. With `per_subject = TRUE`, a `per_subject` data frame is added
with each subject's correlation between start time and gap rank and the
least-squares slope of gap length on start time.

## Details

The start time `s_ij` of completed gap `j` is the sum of the subject's
preceding gaps, measured from the start of that subject's observation.
Only completed gaps are used, and only subjects with at least `min_gaps`
of them. Let `r_ij` be the mid-rank of gap `y_ij` among all pooled
completed gaps. The statistic is the pooled within-subject correlation
`sum_ij (s_ij - mean_i s)(r_ij - mean_i r) / sqrt(sum_ij (s_ij - mean_i s)^2 sum_ij (r_ij - mean_i r)^2)`,
which uses elapsed time on its own scale, so that subjects with longer
windows carry more information about drift. (A within-subject Spearman
correlation with start time would be identical to the episode-number
trend of
[`gap_order_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_order_test.md),
because start times are increasing in episode.)

Even under exchangeability this correlation is not zero in expectation,
because start times are sums of the other gaps and the window bounds
their total. Each subject's completed gaps are therefore permuted, start
times recomputed from the permuted order, and the statistic recomputed;
this within-subject permutation null is exact under exchangeability (see
[`gap_order_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_order_test.md)).

A Laplace-type trend test for a single recurrent-event process
(Lindqvist, Elvebakk and Heggland 2003) addresses a related question on
the calendar-time scale; this diagnostic stays on the gap-time scale.

## References

Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent
survival function. *Journal of the American Statistical Association*,
94, 146-153.
[doi:10.1080/01621459.1999.10473831](https://doi.org/10.1080/01621459.1999.10473831)
.

Wang MC, Chen YQ (2000). Nonparametric and semiparametric trend analysis
for stratified recurrence times. *Biometrics*, 56, 789-794.
[doi:10.1111/j.0006-341X.2000.00789.x](https://doi.org/10.1111/j.0006-341X.2000.00789.x)
.

Lindqvist BH, Elvebakk G, Heggland K (2003). The trend-renewal process
for statistical analysis of repairable systems. *Technometrics*, 45,
31-44.
[doi:10.1198/004017002188618671](https://doi.org/10.1198/004017002188618671)
.

## See also

[`wc_truncate_window()`](https://johnmuschelli.com/recurSurvTests/reference/wc_truncate_window.md),
[`gap_order_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_order_test.md),
[`wc_diagnostics()`](https://johnmuschelli.com/recurSurvTests/reference/wc_diagnostics.md)

## Examples

``` r
set.seed(7)
sim <- do.call(rbind, lapply(1:12, function(i) {
  g <- numeric(); tot <- 0
  repeat {
    y <- rexp(1, 1 / (1 + tot / 10))
    if (tot + y >= 20) { g <- c(g, 20 - tot); break }
    g <- c(g, y); tot <- tot + y
  }
  data.frame(id = i, gap = g, status = c(rep(1, length(g) - 1), 0))
}))
gap_drift_test(sim, B = 199, seed = 8)$results
#>      statistic  estimate  null_mean    excess p.value n_subjects
#> 1 elapsed_time 0.1741633 -0.0989658 0.2731291    0.01         12
#>                                                null
#> 1 within-subject permutation of completed-gap order
```
