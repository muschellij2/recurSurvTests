# Truncate recurrent gap-time histories to a common analysis window

Censors every subject's recurrent-event history at elapsed time `window`
(time since the start of that subject's observation) and returns the
result in the package's long gap-time format. Gaps that start at or
after `window` are dropped, and the gap in progress at `window` becomes
the terminal censored gap.

## Usage

``` r
wc_truncate_window(
  data,
  window = "common",
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL
)
```

## Arguments

- data:

  A data frame in long gap-time format with one row per observed gap.

- window:

  Either a positive number giving the elapsed-time window, or
  `"common"`, which uses the minimum total follow-up over subjects, so
  that every subject is observed for the full window.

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

## Value

A data frame with the same columns as `data`, ordered by subject and
episode, in which each subject's history ends with a censored gap at
`min(window, follow-up)`. The window used is stored in the attribute
`"window"`.

## Details

The Wang-Chang estimand is the average over subjects of the distribution
of *completed gaps observed inside that subject's window*. When the gap
distribution drifts with elapsed time (for example, longer sleep or wake
bouts later in the night) and the observation windows differ between
groups, the groups have genuinely different Wang-Chang curves even when
the underlying process is identical. Truncating every record to a common
window removes this recording-length confounding. It is recommended as a
sensitivity analysis whenever recording lengths differ by group; see
also
[`gap_drift_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_drift_test.md).

In package simulations (`data-raw/dense-structures/drift_window/`; 30
subjects per arm, identical processes, the median gap drifting by a
factor of 2 or 3 over 8 hours, one arm's windows 1.5 or 2 times longer),
every test rejected in 98-100% of datasets without frailty and 13-68%
with frailty. After `window = "common"` the jackknife
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
rejected 3.8-7.2%.

The window is half-open, `[0, window)`: an event occurring exactly at
`window` is treated as censored, so the gap that ends at `window`
becomes the terminal censored gap. Subjects whose total follow-up is at
most `window` are returned unchanged. Columns other than `gap` and
`status` are copied from the retained rows, so episode numbers remain a
prefix of the original numbering.

Truncation changes the estimand to the gap distribution within a common
window. Under a stationary renewal process this is the same as the
untruncated Wang-Chang target; under elapsed-time drift it is not, but
it is then the same for every subject and group.

## References

Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent
survival function. *Journal of the American Statistical Association*,
94, 146-153.
[doi:10.1080/01621459.1999.10473831](https://doi.org/10.1080/01621459.1999.10473831)
.

## See also

[`gap_drift_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_drift_test.md),
[`wc_diagnostics()`](https://johnmuschelli.com/recurSurvTests/reference/wc_diagnostics.md)

## Examples

``` r
dat <- data.frame(
  id = rep(1:3, c(4, 3, 2)),
  gap = c(2, 3, 4, 1, 5, 2, 1, 6, 3),
  status = c(1, 1, 1, 0, 1, 1, 0, 1, 0)
)
wc_truncate_window(dat, window = 6)
#>   id gap status
#> 1  1   2      1
#> 2  1   3      1
#> 3  1   1      0
#> 4  2   5      1
#> 5  2   1      0
#> 6  3   6      0
wc_truncate_window(dat, window = "common")
#>   id gap status
#> 1  1   2      1
#> 2  1   3      1
#> 3  1   3      0
#> 4  2   5      1
#> 5  2   2      1
#> 6  2   1      0
#> 7  3   6      1
#> 8  3   2      0
```
