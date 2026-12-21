# Test for between-subject heterogeneity (frailty) in recurrent gap times

Tests the null hypothesis that every subject's gaps form a renewal
process with one common gap distribution (no frailty and no informative
cluster size) against between-subject heterogeneity. The null
distribution is simulated under that hypothesis: gaps are redrawn from
the pooled Kaplan-Meier estimate of the common gap distribution and laid
down inside each subject's own observation window, so window lengths,
censoring of the last gap and small-sample bias are all reproduced.

## Usage

``` r
gap_frailty_test(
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

  Number of null simulations (at least 19; 999 or more recommended).

- seed:

  Optional random-number seed.

## Value

A list of class `"wc_diagnostic"` with `results`, a data frame with one
row per statistic:

- `"overdispersion"`: `D = sum_i (sum_j M_ij)^2 / sum_i N_i`, where
  `M_ij = delta_ij - Lambda(X_ij)` are gap-time martingale residuals
  from the pooled Nelson-Aalen estimate and `N_i` is subject `i`'s
  number of completed gaps. `D` is near 1 without frailty and larger
  with it; one-sided p-value.

- `"wc_vs_psh"`: the signed area `I = integral_0^tau (S_WC - S_PSH)`, as
  in
  [`wc_psh_contrast_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_psh_contrast_test.md);
  two-sided p-value.

Each row gives the observed value, the mean of the simulated null values
and the Monte-Carlo p-value
`(1 + #{null as or more extreme}) / (B + 1)`. Also returned: `tau`, `B`,
`n_subjects`.

## Details

**Statistics.** Under the null, each gap's counting-process martingale
`M_ij` has mean zero and the subject sum `sum_j M_ij` has variance
`E(N_i)`, so `E(sum_i (sum_j M_ij)^2) = E(sum_i N_i)`. A shared frailty
makes a subject's gaps all short or all long, so the subject sums are
overdispersed and `D > 1`. The numerator `sum_i (sum_j M_ij)^2` is the
leading term of the Commenges and Andersen (1995) score statistic for a
frailty variance of zero,
`T = sum_i (sum_j M_ij)^2 - N + int sum_i p_i^2 dN` (their Equation 2),
with subjects as their groups and gaps as group members. `D` scales by
the number of events `N` instead of subtracting `N` and the small
correction term. Without covariates their statistic reduces to the
within-group pairwise correlation of martingale residuals (their Section
4), so `D - 1` measures the within-subject correlation of gap residuals.
Their asymptotic variance assumes parallel censoring within a group;
recurrent gaps are censored serially, so `D` is calibrated here by
simulating the renewal null instead. The `wc_vs_psh` statistic measures
the consequence of frailty for estimation: in a fixed window, subjects
with short gaps contribute more gaps, so the pooled curve sits below the
Wang-Chang curve.

**Why a null simulation.** The subject bootstrap in
[`wc_psh_contrast_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_psh_contrast_test.md)
resamples the observed (possibly heterogeneous) subjects and is liberal
with about 20 subjects. Simulating from the fitted null removes that
problem. The test is exact up to Monte-Carlo error and the estimation of
the common gap distribution, which is consistent as the number of gaps
grows.

**What a rejection means.** The null is the whole renewal model, not
just "no frailty". Serial dependence between successive gaps,
elapsed-time drift, or a first gap with a different distribution can
also produce rejections. In package simulations of PSG-shaped data with
a persistent two-state gap process and no frailty, the test rejected
93-95% of samples with 20 subjects and 100% with 60. Check those with
[`gap_serial_association()`](https://johnmuschelli.com/recurSurvTests/reference/gap_serial_association.md),
[`gap_drift_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_drift_test.md)
and
[`gap_order_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_order_test.md)
before attributing a rejection to frailty.

**Assumptions.** Each subject's window is its total follow-up, the sum
of its gaps, and observation starts at a renewal (an event or the start
of the process). Mass of the pooled Kaplan-Meier curve beyond its
largest event time is placed at infinity, so such draws are censored at
the end of the window.

## References

Commenges D, Andersen PK (1995). Score test of homogeneity for survival
data. *Lifetime Data Analysis*, 1(2), 145-156.
[doi:10.1007/BF00985764](https://doi.org/10.1007/BF00985764) .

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

## See also

[`wc_psh_contrast_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_psh_contrast_test.md),
[`wc_diagnostics()`](https://johnmuschelli.com/recurSurvTests/reference/wc_diagnostics.md)

## Examples

``` r
set.seed(1)
sim <- do.call(rbind, lapply(1:20, function(i) {
  z <- exp(rnorm(1, 0, 0.7))
  g <- rexp(40, rate = z)
  k <- sum(cumsum(g) < 10) + 1
  g <- g[seq_len(k)]
  g[k] <- 10 - sum(g[-k])
  data.frame(id = i, gap = g, status = c(rep(1, k - 1), 0))
}))
gap_frailty_test(sim, B = 199, seed = 2)$results
#>        statistic  estimate    null_mean p.value alternative
#> 1 overdispersion 5.2915295  0.903176505   0.005     greater
#> 2      wc_vs_psh 0.2718506 -0.006265824   0.005   two.sided
#>                                          null
#> 1 renewal simulation from pooled Kaplan-Meier
#> 2 renewal simulation from pooled Kaplan-Meier
```
