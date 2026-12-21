# Wang-Chang-weighted censored quantile regression for recurrent gap times

Fits a censored quantile regression for recurrent gap times by applying
the Peng and Huang (2008) estimator to the Wang-Chang weighted risk set:
each subject contributes its used gaps (all completed gaps; a subject
with no completed gap contributes its single censored gap) with case
weight `1/m*`, where `m*` is that subject's number of used gaps. Every
subject therefore carries total weight one, as in
[`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md)
and
[`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md).
Standard errors and confidence intervals come from a subject-level
bootstrap.

## Usage

``` r
wc_quantreg(
  formula,
  data,
  taus = c(0.25, 0.5, 0.75),
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  log_gap = TRUE,
  B = 200,
  conf.level = 0.95,
  grid = NULL,
  seed = NULL
)
```

## Arguments

- formula:

  One-sided formula of subject-level covariates, for example
  `~ arm + age`. The response is built from `gap` and `status`.

- data:

  A data frame in long recurrent gap-time format.

- taus:

  Quantile levels at which to report coefficients.

- id, gap, status, episode:

  Column names as in
  [`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md).

- log_gap:

  Logical; model `log(gap)` (the default, an accelerated failure
  time-type quantile model) instead of `gap`.

- B:

  Number of subject-bootstrap resamples; `0` skips inference.

- conf.level:

  Confidence level for the percentile intervals.

- grid:

  Grid of quantile levels for the Peng-Huang recursion; it must extend
  at least one point beyond `max(taus)` because
  [`quantreg::crq()`](https://rdrr.io/pkg/quantreg/man/crq.html) reports
  the Peng-Huang solution only up to its second-to-last point. The
  default is `seq(0.01, max(taus), by = 0.01)` plus `max(taus)`,
  `max(taus) + 0.01` and `max(taus) + 0.02`. The same grid is used for
  the fit and for every bootstrap refit.

- seed:

  Optional random-number seed for the bootstrap.

## Value

An object of class `"wc_quantreg"`: a list with `coefficients` (a
`p x length(taus)` matrix), `std.error`, `conf.low`, `conf.high`
(matrices of the same shape, `NULL` when `B = 0`), the bootstrap draws
`boot` (an array `B x p x length(taus)`), the number of failed refits
`B_failed`, the `crq` fit, `taus`, `n_subjects` and `n_gaps`.

## Details

**Model.** For subject-level covariates `x`, the model is
`Q_tau(log T | x) = x' beta(tau)` for the marginal gap-time distribution
that
[`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md)
estimates, so `beta(tau)` compares quantiles of the Wang-Chang curves of
covariate groups. With an intercept-only formula the fitted quantiles
are those of the Wang-Chang weighted risk set. This is the weighted
risk-set (WRS) estimator of Luo, Huang and Wang (2013). Their estimating
equation (their Equations 3-4) is the Peng-Huang (2008) equation with
case weight `1/m*` on each used gap (the terminal censored gap is
dropped for subjects with at least one completed gap), and their Section
5 computes it with
[`quantreg::crq()`](https://rdrr.io/pkg/quantreg/man/crq.html) on that
working data set with the weight vector `1/m*`, as here. With
`log_gap = TRUE` the model is their `Q_tau(T | Z) = exp(Z' beta(tau))`.
Like their bootstrap, ours resamples whole subjects. Their assumptions
are that gaps are i.i.d. given a subject frailty and the covariates (a
conditional renewal process) and that the observation window is
independent of the frailty and the gaps given the covariates.

**Why the weights.** Unweighted censored quantile regression on all gaps
gives subjects with many short gaps more influence, so under frailty it
estimates the gap-weighted (pooled) distribution rather than the
subject-level one. The `1/m*` weights remove that dependence on cluster
size.

**Inference.** Whole subjects are resampled with replacement and the
model is refitted on each resample with the same quantile grid. The
reported standard error is the bootstrap standard deviation and the
interval is the percentile interval. Refits that fail or give non-finite
coefficients at a requested `tau` are dropped and counted in `B_failed`.
Quantiles near the upper end of the identifiable range (where the
weighted Kaplan-Meier curve stops) are estimated poorly; keep `taus`
well below one minus the smallest survival probability reached.

Covariates that vary across a subject's used gaps are allowed but
trigger a warning: the coefficients then no longer compare Wang-Chang
curves for fixed covariate profiles.

## References

Peng L, Huang Y (2008). Survival analysis with quantile regression
models. *Journal of the American Statistical Association*, 103(482),
637-649.
[doi:10.1198/016214508000000355](https://doi.org/10.1198/016214508000000355)
.

Luo X, Huang CY (2011). Analysis of recurrent gap time data using the
weighted risk-set method and the modified within-cluster resampling
method. *Statistics in Medicine*, 30, 301-311.
[doi:10.1002/sim.4074](https://doi.org/10.1002/sim.4074) .

Luo X, Huang CY, Wang L (2013). Quantile regression for recurrent gap
time data. *Biometrics*, 69(2), 375-385.
[doi:10.1111/biom.12010](https://doi.org/10.1111/biom.12010) .

Koenker R (2008). Censored quantile regression redux. *Journal of
Statistical Software*, 27(6), 1-25.
[doi:10.18637/jss.v027.i06](https://doi.org/10.18637/jss.v027.i06) .

## See also

[`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md),
[`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md),
[`recurrent_surv_quantile_ci()`](https://johnmuschelli.com/recurSurvTests/reference/recurrent_surv_quantile_ci.md)

## Examples

``` r
if (requireNamespace("quantreg", quietly = TRUE)) {
  set.seed(1)
  sim <- do.call(rbind, lapply(1:40, function(i) {
    x <- i %% 2
    g <- rexp(30, rate = exp(-0.5 * x) * rlnorm(1, 0, 0.5))
    k <- sum(cumsum(g) < 8) + 1
    g <- g[seq_len(k)]
    g[k] <- 8 - sum(g[-k])
    data.frame(id = i, x = x, gap = g, status = c(rep(1, k - 1), 0))
  }))
  fit <- wc_quantreg(~ x, sim, taus = c(0.25, 0.5), B = 50, seed = 2)
  fit
}
#> Wang-Chang-weighted censored quantile regression (Peng-Huang, 1/m* weights)
#> Response: log(gap)   Subjects: 40   Used gaps: 293 
#>         term  tau estimate std.error conf.low  conf.high
#>  (Intercept) 0.25  -1.1988    0.1865 -1.42902 -0.8779289
#>            x 0.25   0.5556    0.3541 -0.01511  1.2341353
#>  (Intercept) 0.50  -0.3807    0.1561 -0.69695  0.0004505
#>            x 0.50   0.8457    0.3941  0.15746  1.7444743
#> Subject bootstrap: B = 50 ; percentile  95 % intervals
```
