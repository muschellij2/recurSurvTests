# Subject-bootstrap confidence intervals for two recurrent survival curves

Compares two WC or PSH curves at requested gap times using a cluster
bootstrap. Independent arms are resampled within arm; when `pair` is
given, complete paired clusters are resampled, preserving the paired
visits.

## Usage

``` r
recurrent_surv_contrast_ci(
  data,
  group,
  pair = NULL,
  estimator = c("wc", "psh"),
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  tau = Inf,
  times = NULL,
  contrast = c("difference", "ratio", "log_ratio"),
  interval = c("pointwise", "simultaneous"),
  conf.level = 0.95,
  B = 999,
  seed = NULL
)
```

## Arguments

- data:

  Long recurrent gap-time data.

- group:

  Subject-level two-group column.

- pair:

  Optional paired-cluster column.

- estimator, id, gap, status, episode, tau:

  Passed to curve estimators.

- times:

  Evaluation times; pooled observed event times by default.

- contrast:

  `"difference"`, `"ratio"`, or `"log_ratio"`: the second group minus
  (or divided by) the first, in factor-level order (sorted values for a
  non-factor column); the returned `groups` element gives that order.

- interval:

  Pointwise percentile intervals or simultaneous max-t bands.

- conf.level, B, seed:

  Usual bootstrap controls.

## Value

Observed group curves, a contrast curve with limits, and bootstrap
diagnostics.

## Coverage

In package simulations (`data-raw/ci-coverage-extra/`; lognormal gaps
with a subject random effect, informative gap counts when it is present,
25 to 100 subjects per arm, 2,000 datasets per design, `B = 499`),
nominal 95% Wang-Chang intervals covered 92.3-95.2% pointwise and, as a
simultaneous band, all three evaluation times jointly in 92.2-96.2%.
With informative gap counts the PSH intervals target their own
pooled-curve limit; their coverage of the Wang-Chang marginal target was
low (76.8-94.8% pointwise), so use `estimator = "wc"` when the
subject-level marginal gap distribution is the target.
