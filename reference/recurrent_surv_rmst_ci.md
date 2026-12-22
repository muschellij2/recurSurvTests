# Restricted mean recurrent gap time with a subject-bootstrap confidence interval

The restricted mean survival time (RMST), here interpreted as a
restricted mean recurrent gap time (RMGT), is the area under a
Wang–Chang or PSH recurrent gap-time survival curve through `tau`:
`integral_0^tau S(u) du`. It is the expected gap time restricted to the
horizon `tau`, not the mean number of recurrent events. This function
obtains a percentile confidence interval by resampling complete subject
histories.

## Usage

``` r
recurrent_surv_rmst_ci(
  data,
  estimator = c("wc", "psh"),
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  tau,
  conf.level = 0.95,
  B = 999,
  seed = NULL
)
```

## Arguments

- data, id, gap, status, episode:

  Passed to
  [`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md)
  or
  [`psh_surv()`](https://johnmuschelli.com/recurSurvTests/reference/psh_surv.md).

- estimator:

  Either `"wc"` or `"psh"`.

- tau:

  Positive restriction time.

- conf.level:

  Confidence level.

- B:

  Number of subject bootstrap resamples; 999 is the default and 2000 or
  more is recommended for stable two-sided 95 percent tails.

- seed:

  Optional random seed.

## Value

A list with the restricted mean `estimate`, percentile limits, fitted
curve, and bootstrap diagnostics.

## Details

The restricted mean gap time is `integral_0^tau S(u) du`. It remains
estimable when a survival median is not reached. Resampling is by
subject, preserving recurrent-gap clustering and WC weights.

## Coverage

In package simulations (`data-raw/ci-coverage-extra/`; lognormal gaps
with a subject random effect, informative gap counts when it is present,
25 to 100 subjects per arm, 2,000 datasets per design, `B = 499`),
nominal 95% Wang-Chang intervals covered 91.8-95.3% (91.8-93.7% at 25
subjects per arm). With informative gap counts the PSH intervals target
their own pooled-curve limit; their coverage of the Wang-Chang marginal
target was low (0.7-60.1%), so use `estimator = "wc"` when the
subject-level marginal gap distribution is the target.
