# Wang-Chang versus pooled Kaplan-Meier (PSH) contrast diagnostic

Compares the Wang-Chang (WC) marginal recurrent gap-time survival curve,
[`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md),
with the Pena-Strawderman-Hollander pooled product-limit curve,
[`psh_surv()`](https://johnmuschelli.com/recurSurvTests/reference/psh_surv.md),
computed on the same data. The two curves estimate the same gap-time
distribution when the number of observed gaps carries no information
about a subject's gap distribution. They separate when the cluster size
is informative, which in a fixed observation window is typically caused
by between-subject heterogeneity (frailty): subjects with short gaps
contribute many gaps, so the pooled curve over-represents them.

## Usage

``` r
wc_psh_contrast_test(
  data,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  tau = NULL,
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

- tau:

  Upper limit of the comparison range. The default `NULL` uses the 90th
  percentile of completed gap times, which avoids the unstable right
  tail of both curves.

- B:

  Number of subject-bootstrap resamples (at least 19; 999 or more
  recommended).

- seed:

  Optional random-number seed.

## Value

A list of class `"wc_diagnostic"` with components:

- `results`: a data frame with one row per statistic (`"integrated"`,
  the signed integral of `S_WC(t) - S_PSH(t)` over `[0, tau]`, and
  `"supremum"`, the maximum of `|S_WC(t) - S_PSH(t)|` over event times
  up to `tau`), with the bootstrap standard error and p-value, and, for
  the integrated statistic, a delete-one-subject jackknife standard
  error with a `t` (`n - 1` df) p-value;

- `curve`: the two curves, their difference and pointwise bootstrap
  standard errors at each event time up to `tau`;

- `tau`, `B`, `n_subjects`.

## Details

This is a *diagnostic*, not a test of a fully specified model. A
significant result indicates informative cluster size or frailty, and so
favours the subject-weighted WC estimand over the gap-weighted pooled
Kaplan-Meier curve. A non-significant result does not establish that the
WC assumptions hold: it says nothing about gap order, serial dependence
or elapsed-time drift (see
[`gap_order_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_order_test.md),
[`gap_serial_association()`](https://johnmuschelli.com/recurSurvTests/reference/gap_serial_association.md)
and
[`gap_drift_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_drift_test.md)).

Let `D(t) = S_WC(t) - S_PSH(t)`. The statistics are
`I = integral_0^tau D(t) dt` and `K = sup_{t <= tau} |D(t)|`, evaluated
over the completed-gap event times. Note that the PSH curve, as in
[`psh_surv()`](https://johnmuschelli.com/recurSurvTests/reference/psh_surv.md),
includes each subject's terminal censored gap, whereas WC uses only
completed gaps (except for subjects with no completed gap).

**Null distribution.** There is no label to permute (both curves come
from the same subjects), so the null is approximated by the subject
bootstrap of the centered difference: whole subjects are resampled with
replacement, both curves are recomputed on the resample, and
`D*(t) - D(t)` is used as a draw from the null law of `D(t)`. Both
estimators are smooth functionals of the empirical distribution of
independent subject histories, so this bootstrap is consistent as the
number of subjects grows; it is the same resampling unit used by
[`recurrent_surv_ci()`](https://johnmuschelli.com/recurSurvTests/reference/recurrent_surv_ci.md).
Resampling is implemented with multinomial subject counts applied to
per-subject risk-set and event matrices on the observed event-time grid,
which reproduces the curves of the resampled data exactly at those
times. The p-values are `(1 + #{|I* - I| >= |I|}) / (B + 1)` and
`(1 + #{sup|D* - D| >= K}) / (B + 1)`.

**Caveat: prefer
[`gap_frailty_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_frailty_test.md)
for testing.** In a finite window the WC curve drops each subject's
long-biased censored last gap while the pooled curve keeps it, so `I`
has a small bias even without frailty. The centered bootstrap cannot see
that bias. With dense data (many gaps per subject) the bias is
comparable to the standard error and grows relative to it with the
number of subjects. In package simulations of PSG-shaped null data
(about 140 gaps per subject), this bootstrap test rejected about 21% of
null samples at the 5% level with 20 and with 60 subjects, while
[`gap_frailty_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_frailty_test.md),
which simulates the null within each subject's window, rejected 5-7%.
Use this function for the curves and their difference, and
[`gap_frailty_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_frailty_test.md)
for the p-value. For the integrated statistic a jackknife-`t` p-value,
`I / se_jack` referred to a `t` distribution with `n - 1` degrees of
freedom, is also reported; in small pilot simulations (20 subjects,
stationary renewal, no frailty) it was closer to nominal than the
bootstrap p-value.

## References

Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent
survival function. *Journal of the American Statistical Association*,
94, 146-153.
[doi:10.1080/01621459.1999.10473831](https://doi.org/10.1080/01621459.1999.10473831)
.

Pena EA, Strawderman RL, Hollander M (2001). Nonparametric estimation
with recurrent event data. *Journal of the American Statistical
Association*, 96, 1299-1315.
[doi:10.1198/016214501753381922](https://doi.org/10.1198/016214501753381922)
.

Williamson JM, Datta S, Satten GA (2003). Marginal analyses of clustered
data when cluster size is informative. *Biometrics*, 59, 36-42.
[doi:10.1111/1541-0420.00005](https://doi.org/10.1111/1541-0420.00005) .

## See also

[`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md),
[`psh_surv()`](https://johnmuschelli.com/recurSurvTests/reference/psh_surv.md),
[`wc_diagnostics()`](https://johnmuschelli.com/recurSurvTests/reference/wc_diagnostics.md)

## Examples

``` r
set.seed(1)
sim <- do.call(rbind, lapply(1:15, function(i) {
  z <- exp(rnorm(1, 0, 0.7))
  g <- rexp(40, rate = z)
  end <- cumsum(g)
  k <- sum(end < 10) + 1
  g <- g[seq_len(k)]
  g[k] <- 10 - sum(g[-k])
  data.frame(id = i, gap = g, status = c(rep(1, k - 1), 0))
}))
wc_psh_contrast_test(sim, B = 199, seed = 2)$results
#>    statistic  estimate std.error p.value std.error_jackknife
#> 1 integrated 0.2699726 0.0973505   0.010           0.1133033
#> 2   supremum 0.1907753        NA   0.005                  NA
#>   p.value_jackknife_t                                     null
#> 1          0.03190544 subject bootstrap of centered difference
#> 2                  NA subject bootstrap of centered difference
```
