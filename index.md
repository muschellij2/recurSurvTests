# recurSurvTests

`recurSurvTests` provides transparent, research-oriented reference
implementations for recurrent **gap-time** survival and recurrent
competing-risk analyses. It deliberately keeps three different
scientific targets separate:

- marginal recurrent gap-time survival;
- mean cumulative recurrent-event burden over calendar time (not
  implemented here); and
- recurrent cause-specific cumulative incidence.

## Methods

- [`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md)
  estimates Wang-Chang marginal recurrent gap-time survival using the
  equivalent Luo-Huang weighted risk set.
- [`psh_surv()`](https://johnmuschelli.com/recurSurvTests/reference/psh_surv.md)
  estimates the Pena-Strawderman-Hollander generalized product-limit
  curve (the pooled gap-record Kaplan-Meier curve).
- [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
  implements Luo-Huang’s two-sample `G_rho*` statistic. With `rho = 0`,
  it is a recurrent gap-time log-rank analogue; it is not claimed to be
  an exact implementation of Zhao et al. (2020).
- [`zhao_rank_test()`](https://johnmuschelli.com/recurSurvTests/reference/zhao_rank_test.md)
  separately implements Zhao et al.’s extended LR/GB/PP score
  construction, using the printed Equation 6 variance denominator by
  default and retaining pooled risk as a sensitivity option.
  [`zhao_rank_simulation()`](https://johnmuschelli.com/recurSurvTests/reference/zhao_rank_simulation.md)
  provides paper and PSG-like null-calibration scenarios.
- [`ss_rcif()`](https://johnmuschelli.com/recurSurvTests/reference/ss_rcif.md)
  estimates Sivadasan-Sankaran recurrent cause-specific cumulative
  incidence functions (RCIFs).
- [`ss_rcif_equal_causes_test()`](https://johnmuschelli.com/recurSurvTests/reference/ss_rcif_equal_causes_test.md)
  is a Wald reconstruction of the Sivadasan-Sankaran/METRON equal-cause
  RCIF test, with a subject jackknife (default) or subject bootstrap
  covariance. It is a weighted CIF contrast, not a log-rank test.

## Installation

You can install the development version of recurSurvTests from
[GitHub](https://github.com/) with:

``` r

# install.packages("pak")
pak::pak("muschellij2/recurSurvTests")
```

## Data convention

Supply one row per observed gap, ordered within subject by `episode` (or
already in episode order). The final row for each subject is a
right-censored gap with `status = 0`; all prior rows have `status = 1`.
`gap` is a duration, not a calendar time. For RCIF analyses, completed
events additionally have `cause`.

See
[`vignette("recurrent-methods", package = "recurSurvTests")`](https://johnmuschelli.com/recurSurvTests/articles/recurrent-methods.md)
for the estimands, formulas, implementation details, and a worked
example.

## Relationship to existing software

This package is a transparent reference collection, not a claim that
every component is a new algorithm. `newTestSurvRec` already provides
Wang-Chang and Pena-Strawderman-Hollander recurrent-curve machinery, so
[`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md)
and
[`psh_surv()`](https://johnmuschelli.com/recurSurvTests/reference/psh_surv.md)
are compatibility/reference implementations. `reda` and `mets` focus on
calendar-time mean cumulative recurrent-event functions; those are a
different estimand and are deliberately not implemented here. The
package’s distinct scope is the Luo-Huang `G_rho*` two- and K-group
tests, the separately labeled Zhao score/variance variants and
simulations, and the Sivadasan-Sankaran recurrent cause-specific
incidence methods. See the [full scope
audit](https://johnmuschelli.com/recurSurvTests/docs/related-software.md)
for the comparison and sources.

In practical terms, use `reda::mcfDiff()` or
`mets::recurrent_marginal()`/`mets::test_logrankRecurrent()` for
calendar-time marginal event means and their AUC/logrank-type
comparisons. Use this package when the target is a marginal **gap-time
survival distribution**, a Luo-Huang/Zhao recurrent-gap rank contrast,
or a recurrent competing-cause incidence curve. The package is intended
to make those distinctions and their variance choices inspectable, not
to duplicate the mean-function ecosystem.

The Zhao implementation is particularly useful because it applies LR,
Gehan-Breslow, and Peto-Prentice weighting to Wang-Chang survival curves
while retaining subject-level recurrent-gap dependence through robust
residual covariance. It therefore answers a different question from a
mean-function test, and exposes the paper’s competing variance
conventions for sensitivity analysis rather than hiding them behind a
generic “recurrent log-rank” label.

## Example

``` r

library(recurSurvTests)
gaps <- data.frame(
  id = rep(1:4, each = 3),
  episode = rep(1:3, 4),
  gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4),
  status = rep(c(1, 1, 0), 4),
  arm = rep(c("A", "A", "B", "B"), each = 3),
  cause = c("A", "B", NA, "A", "A", NA, "B", "A", NA, "B", "B", NA)
)

wc_surv(gaps, episode = "episode")
#>   time risk  dN   dLambda surv_left  surv
#> 1    1  4.0 1.0 0.2500000     1.000 0.750
#> 2    2  3.0 1.5 0.5000000     0.750 0.375
#> 3    3  1.5 1.0 0.6666667     0.375 0.125
#> 4    4  0.5 0.5 1.0000000     0.125 0.000
wc_logrank(gaps, group = "arm", episode = "episode", rho = 0,
           inference = "asymptotic")$p.value
#> [1] 0.0498602
ss_rcif(gaps, episode = "episode")$curve
#>   time risk_mass dG_mass   dLambda   Lambda    S_left          S F_overall dG_A
#> 1    1       4.0     1.0 0.2500000 0.250000 1.0000000 0.77880078 0.2211992  0.5
#> 2    2       3.0     1.5 0.5000000 0.750000 0.7788008 0.47236655 0.5276334  1.0
#> 3    3       1.5     1.0 0.6666667 1.416667 0.4723666 0.24252107 0.7574789  0.0
#> 4    4       0.5     0.5 1.0000000 2.416667 0.2425211 0.08921852 0.9107815  0.5
#>   dLambda_A       dF_A       F_A dG_B dLambda_B       dF_B       F_B
#> 1 0.1250000 0.09735010 0.0973501  0.5 0.1250000 0.09735010 0.0973501
#> 2 0.3333333 0.15745552 0.2548056  0.5 0.1666667 0.07872776 0.1760779
#> 3 0.0000000 0.00000000 0.2548056  1.0 0.6666667 0.16168072 0.3377586
#> 4 1.0000000 0.08921852 0.3440241  0.0 0.0000000 0.00000000 0.3377586
```

## References

- Wang MC, Chang SH (1999). *JASA* 94, 146-153.
- Luo X, Huang CY (2011). *Statistics in Medicine* 30, 301-311.
  <https://doi.org/10.1002/sim.4074>
- Sivadasan SM, Sankaran PG (2023). *Statistica* 83, 3-25.
- Sivadasan SM, Sankaran PG (2022). *METRON*.
  <https://doi.org/10.1007/s40300-022-00228-x>
