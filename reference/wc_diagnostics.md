# Diagnostics of the Wang-Chang assumptions

Runs the Wang-Chang assumption diagnostics and returns one tidy data
frame: the WC versus pooled Kaplan-Meier contrast
([`wc_psh_contrast_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_psh_contrast_test.md)),
the gap-order and episode-trend tests
([`gap_order_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_order_test.md)),
lag-wise serial association
([`gap_serial_association()`](https://johnmuschelli.com/recurSurvTests/reference/gap_serial_association.md)),
elapsed-time drift
([`gap_drift_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_drift_test.md)),
and descriptive summaries of the number of gaps per subject. When
`group` is supplied, it also reports the kurtosis of the subject-level
contributions `psi` of
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

## Usage

``` r
wc_diagnostics(
  data,
  group = NULL,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  tau = NULL,
  order = 1L,
  lags = 1:3,
  rho = 0,
  B = 999,
  seed = NULL
)
```

## Arguments

- data:

  A data frame in long gap-time format with one row per observed gap.

- group:

  Optional character scalar naming a two-level subject-level group
  column, used only for the
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
  contribution kurtosis.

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

- tau:

  Upper limit of the comparison range. The default `NULL` uses the 90th
  percentile of completed gap times, which avoids the unstable right
  tail of both curves.

- order:

  Positive integer: the gap order compared against the rest.

- lags:

  Lags passed to
  [`gap_serial_association()`](https://johnmuschelli.com/recurSurvTests/reference/gap_serial_association.md).

- rho:

  Rank weight passed to
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- B:

  Number of permutations and bootstrap resamples per diagnostic.

- seed:

  Optional random-number seed.

## Value

A data frame with columns `diagnostic`, `statistic`, `estimate`,
`p.value` and `interpretation`. Diagnostics are computed on all subjects
pooled over groups. Summary rows (`m_summary`, `completed_gaps`,
`psi_kurtosis`) have `p.value = NA`.

## Details

Rows and their reading:

- `frailty` and `wc_vs_psh`: the overdispersion and
  Wang-Chang-minus-pooled area statistics of
  [`gap_frailty_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_frailty_test.md),
  both referred to its renewal-null simulation. Significance indicates
  between-subject heterogeneity or informative cluster size; it supports
  using WC rather than pooled Kaplan-Meier and is not by itself a
  violation of WC (but see the caveat in
  [`gap_frailty_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_frailty_test.md)
  about other departures from renewal).

- `gap_order`, `serial_association`, `elapsed_drift`: significance
  indicates a violation of within-subject exchangeability, the key WC
  assumption. All use the exact within-subject permutation null
  described in
  [`gap_order_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_order_test.md).

- `psi_kurtosis`: the standardized kurtosis (normal = 3) of the centered
  subject contributions of
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).
  Heavy tails (large values) signal that the Wald variance will be
  unstable with few subjects.

- `completed_gaps`: the share of subjects with no completed gap
  (`m = 1`), with exactly one completed gap, and with the package's
  `m* = 1` (either case). Subjects with `m* = 1` carry no information
  for the within-subject diagnostics.

- `m_summary`: the distribution of the number of gap rows `m` per
  subject.

No multiplicity adjustment is applied.

## References

Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent
survival function. *Journal of the American Statistical Association*,
94, 146-153.
[doi:10.1080/01621459.1999.10473831](https://doi.org/10.1080/01621459.1999.10473831)
.

Luo X, Huang CY (2011). Analysis of recurrent gap time data using the
weighted risk-set method and the modified within-cluster resampling
method. *Statistics in Medicine*, 30, 301-311.
[doi:10.1002/sim.4074](https://doi.org/10.1002/sim.4074) .

Williamson JM, Datta S, Satten GA (2003). Marginal analyses of clustered
data when cluster size is informative. *Biometrics*, 59, 36-42.
[doi:10.1111/1541-0420.00005](https://doi.org/10.1111/1541-0420.00005) .

Lin DY, Ying Z (2001). Nonparametric tests for the gap time
distributions of serial events based on censored data. *Biometrics*, 57,
369-375.
[doi:10.1111/j.0006-341X.2001.00369.x](https://doi.org/10.1111/j.0006-341X.2001.00369.x)
.

Lakhal-Chaieb L, Cook RJ, Lin X (2010). Inverse probability of censoring
weighted estimates of Kendall's tau for gap time analyses. *Biometrics*,
66, 1145-1152.
[doi:10.1111/j.1541-0420.2010.01404.x](https://doi.org/10.1111/j.1541-0420.2010.01404.x)
.

## See also

[`wc_truncate_window()`](https://johnmuschelli.com/recurSurvTests/reference/wc_truncate_window.md)

## Examples

``` r
set.seed(9)
sim <- do.call(rbind, lapply(1:16, function(i) {
  g <- rexp(40, exp(rnorm(1, 0, 0.5)))
  k <- sum(cumsum(g) < 15) + 1
  g <- g[seq_len(k)]
  g[k] <- 15 - sum(g[-k])
  data.frame(id = i, gap = g, status = c(rep(1, k - 1), 0),
             arm = if (i <= 8) "A" else "B")
}))
wc_diagnostics(sim, group = "arm", lags = 1:2, B = 99, seed = 10)
#>            diagnostic           statistic     estimate p.value
#> 1             frailty      overdispersion  3.193321876    0.01
#> 2           wc_vs_psh           wc_vs_psh  0.138742566    0.01
#> 3           gap_order       order_vs_rest  0.600229562    0.59
#> 4           gap_order       episode_trend  0.036233060    0.66
#> 5  serial_association               lag_1  0.108970159    0.82
#> 6  serial_association               lag_2  0.115192104    0.67
#> 7  serial_association           lag_decay -0.006221945    0.84
#> 8       elapsed_drift        elapsed_time  0.019805159    0.14
#> 9        psi_kurtosis            kurtosis  3.752935734      NA
#> 10     completed_gaps        share_m_eq_1  0.000000000      NA
#> 11     completed_gaps share_one_completed  0.000000000      NA
#> 12     completed_gaps    share_mstar_eq_1  0.000000000      NA
#> 13          m_summary          n_subjects 16.000000000      NA
#> 14          m_summary                mean 18.000000000      NA
#> 15          m_summary                 min  4.000000000      NA
#> 16          m_summary                 q25 14.000000000      NA
#> 17          m_summary              median 18.000000000      NA
#> 18          m_summary                 q75 18.500000000      NA
#> 19          m_summary                 max 41.000000000      NA
#>                                                                   interpretation
#> 1     small p: between-subject heterogeneity (or another departure from renewal)
#> 2           small p: informative cluster size/frailty; favours WC over pooled KM
#> 3            small p: gap order matters; violates within-subject exchangeability
#> 4            small p: gap order matters; violates within-subject exchangeability
#> 5            small p: serial dependence beyond frailty; violates exchangeability
#> 6            small p: serial dependence beyond frailty; violates exchangeability
#> 7            small p: serial dependence beyond frailty; violates exchangeability
#> 8    small p: gap length drifts with elapsed time; consider wc_truncate_window()
#> 9         standardized kurtosis of wc_logrank subject contributions (normal = 3)
#> 10 share of subjects (no / one completed gap) with no within-subject information
#> 11 share of subjects (no / one completed gap) with no within-subject information
#> 12 share of subjects (no / one completed gap) with no within-subject information
#> 13                                              number of gap rows m per subject
#> 14                                              number of gap rows m per subject
#> 15                                              number of gap rows m per subject
#> 16                                              number of gap rows m per subject
#> 17                                              number of gap rows m per subject
#> 18                                              number of gap rows m per subject
#> 19                                              number of gap rows m per subject
```
