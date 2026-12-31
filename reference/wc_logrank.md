# Luo-Huang weighted recurrent gap-time rank test

Implements the two-sample `G_rho*` test of Luo and Huang using the
weighted-risk-set representation of recurrent gap-time data. With
`rho = 0`, the statistic is the recurrent gap-time analogue of the
ordinary log-rank test. With `rho = 1`, it is an analogue of the
Peto-Prentice generalized Wilcoxon test.

## Usage

``` r
wc_logrank(
  data,
  group,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  rho = 0,
  tau = Inf,
  inference = c("jackknife_df", "asymptotic", "hc0_df", "permutation"),
  B = 999,
  seed = NULL
)
```

## Arguments

- data:

  A data frame in long recurrent gap-time format.

- group:

  Character scalar naming a subject-level two-group variable.

- id:

  Character scalar naming the subject identifier column.

- gap:

  Character scalar naming the gap-duration column.

- status:

  Character scalar naming the event indicator column.

- episode:

  Optional character scalar naming the within-subject episode order
  column.

- rho:

  Nonnegative rank-weight parameter. `rho = 0` gives the recurrent
  log-rank analogue; `rho = 1` gives the recurrent Peto-Prentice
  analogue.

- tau:

  Optional upper truncation time.

- inference:

  Reference distribution for the Wald statistic. One of `"jackknife_df"`
  (default; jackknife covariance with an effective-degrees-of-freedom F
  reference), `"asymptotic"` (the chi-square reference with the HC0
  subject sandwich of Luo and Huang, the default in version 0.0.1),
  `"hc0_df"`, or `"permutation"`. See *Small-sample inference*.

- B:

  Number of label permutations for `inference = "permutation"`.

- seed:

  Optional random seed for `inference = "permutation"`. When supplied,
  it is passed to [`set.seed()`](https://rdrr.io/r/base/Random.html),
  which changes the global random-number state.

## Value

A list containing the test statistic `G`, standard error, `z` statistic,
Wald chi-square statistic `chisq` (`= z^2`), p-value, `inference`,
`nu_hat` (effective degrees of freedom of the covariance used),
`statistic_F`, `df1`, `df2` (for the F references), `B` and
`permutation_statistic` (for the permutation reference), subject-level
influence contributions, and event-time details. The standard error is
the HC0 standard error except for `inference = "jackknife_df"`, where it
is the jackknife standard error.

## Details

The variance is estimated from subject-level martingale-style
contributions, retaining the within-subject dependence among recurrent
gaps.

The current implementation requires exactly two groups. The first group
(`group0`, the reference) is the first factor level, or the smallest
value for a non-factor column; `group0` and `group1` are returned
explicitly so the score direction is interpretable. For `K > 2` groups,
use
[`wc_logrank_k()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank_k.md),
which gives the same p-value as this function for two groups under every
`inference` option.

## Small-sample inference

The variance used by Luo and Huang (2011) is the uncentred HC0
subject-level sandwich `V = sum_i psi_i^2 / n^2`, referred to a
chi-square distribution. With few subjects, frailty, and `rho = 0`, a
few subjects with long gaps dominate the late-time contributions
`psi_i`, so the sandwich is noisy (its effective degrees of freedom are
far below `n`) and the chi-square test over-rejects. In package
simulations of PSG-shaped null data, the `"asymptotic"` test rejected
about 7% of samples at the 5% level for 7 vs 21 subjects and 9% for 14
vs 14 subjects.

The options other than `"asymptotic"` are **package extensions, not part
of Luo and Huang (2011)**. Their calibration is supported by package
simulations, not by a published theorem for this statistic:

- `"hc0_df"`: the HC0 covariance with an effective-degrees-of-freedom F
  reference (below).

- `"jackknife_df"`: a leave-one-subject-out jackknife covariance
  `V = (n - 1) / n * sum_i (G_(-i) - mean G_(-))^2`, where each `G_(-i)`
  recomputes the pooled risk set, hazard, survival weight and group
  fractions without subject `i`, with the same F reference. In the
  package simulations this was the best-calibrated analytic option for
  about 30 or more subjects.

- `"permutation"`: a studentized subject-label permutation test. Group
  labels are permuted across subjects, the HC0-studentized Wald
  statistic `T*_b` is recomputed, and
  `p = (1 + #{T*_b >= T}) / (B + 1)`. The test is exact when subjects
  are exchangeable between groups under the null. Because the statistic
  is studentized, it remains asymptotically valid when the groups differ
  in, for example, frailty spread or censoring (Pauly, Brunner and
  Konietschke, 2015; Brendel, Janssen, Mayer and Pauly, 2014, for
  weighted log-rank permutation tests with independent survival data).
  It is the recommended choice with fewer than about 30 subjects or when
  `nu_hat` is below about 20, provided the groups can be assumed
  exchangeable under the null; with 7-14 subjects in the smaller group
  it over-rejected when the groups differed in frailty spread or window
  (see below). The pooled hazard and the rank weights do not depend on
  the labels, so each permutation costs one matrix product.

**Effective degrees of freedom.** Write the covariance as
`V = sum_i c_i c_i'`, with `c_i = psi_i / n` for HC0 and
`c_i = sqrt((n - 1) / n) (G_(-i) - mean G_(-))` for the jackknife.
Matching `V` to a scaled Wishart(`nu`, `Sigma / nu`) distribution, in
the spirit of Satterthwaite (1946) and of the Bell and McCaffrey (2002)
degrees-of-freedom correction for cluster-robust variances, gives
`nu_hat = (tr(V^2) + tr(V)^2) / sum_i ||c_i c_i' - V / n||_F^2`. For
normally distributed contributions `nu_hat` is about `n`; heavy-tailed
contributions give a smaller value. The Wald statistic `T^2 = G' V^- G`,
of rank `q`, is referred through the Hotelling transformation
`T^2 (nu - q + 1) / (nu q) ~ F(q, nu - q + 1)`, with
`nu = max(nu_hat, q + 0.5)`. For two groups (`q = 1`) this is a t test
with `nu` degrees of freedom. A `nu_hat` that is small relative to `n`
signals that the test is driven by a few subjects; it is returned for
every option.

**Defaults and warnings.** The default is `"jackknife_df"`; use
`inference = "asymptotic"` to reproduce the published Luo-Huang test and
results from version 0.0.1. With fewer than 15 subjects in the smallest
group the analytic options warn and suggest `"permutation"` (threshold
set by `options(recurSurvTests.min_arm = )`). The effective-df options
(`"jackknife_df"`, `"hc0_df"`) also warn when `nu_hat < 20`
(`options(recurSurvTests.min_nu = )`): in the package's subject-count by
gap-count null grid
(`data-raw/wc-logrank-null-grid/results-summary.csv`) the jackknife was
within 4.4-6.0% in every cell with median `nu_hat >= 20` and outside
that range in 5 of 7 cells below it, while permutation held in every
cell. The permutation option warns above 2000 subjects
(`options(recurSurvTests.perm_warn_n = )`), where it is slow and agrees
with the analytic options.

**Subject frailty and `rho = 0`.** With subject frailty, the `rho = 0`
jackknife can exceed nominal size even when `nu_hat >= 20`: 6.5% at 14
vs 14 and 6.1% at 28 vs 28 with frailty SD 0.55
(`data-raw/df-correction-14v14/`), and 7.0-8.1% at 14 vs 14, 7 vs 21 and
14 vs 42 with frailty SD 1, balanced or not
(`data-raw/calibration-open-issues/results-summary.csv`). Late risk sets
then hold a few high-frailty subjects, so the score and its variance
estimate are negatively correlated; no degrees-of-freedom correction
removes this. In the same simulations `rho = 1` with the jackknife held
2.4-5.8% in every null design. When frailty is likely, prefer `rho = 1`
([`wc_peto_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_peto_test.md);
it weights early gaps, so it has little power for differences confined
to long gaps, where
[`wc_maxcombo_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_maxcombo_test.md)
is safer), `"permutation"` if the groups can be assumed exchangeable, or
a common-window truncation
([`wc_truncate_window()`](https://johnmuschelli.com/recurSurvTests/reference/wc_truncate_window.md)).

**Groups that differ in frailty spread or window length.** When the
groups share the Wang-Chang curve but differ in frailty spread or
observation window, both `rho = 0` options over-rejected in some designs
with 7 or 14 subjects in the smaller group (jackknife up to 9.6%,
permutation up to 11.2%), because permutation is exact only under
exchangeability. `rho = 1` with the jackknife stayed within 2.4-5.8% in
these designs.

**Calibration (5,000 null replicates per design, PSG-shaped data,
`data-raw/wc-logrank-k-diagnostics/results.csv`).** Rejection rates at
the 5% level, `rho = 0`:

|  |  |  |  |  |
|----|----|----|----|----|
| Design | asymptotic | jackknife_df | hc0_df | permutation |
| K = 3, 30/45/60 subjects | 6.7 | 5.1 | 4.9 | 4.5 |
| K = 3, 45/45/45 | 6.9 | 5.2 | 5.2 | 4.7 |
| K = 3, 60/90/120 | 6.7 | 5.7 | 5.8 | 5.4 |
| K = 3, 120/180/240 | 5.4 | 4.8 | 4.9 | 4.6 |
| 2 groups, 7 vs 21, unequal frailty spread | 5.6 | 3.8 | 4.2 | 3.4 |
| same, large spread in the small group | 12.3 | 9.2 | 7.6 | 11.6 |

At `rho = 1` every option was within 4.5-5.4% except in the last design
(asymptotic 7.6, jackknife 5.5, permutation 7.3). No option is
calibrated when a small group has a much larger frailty spread than a
large group; with 28 vs 84 subjects the jackknife returned to 5.7%
(`data-raw/wc-compare-validation/`). In an 80-cell power study the
jackknife held 4.7-6.5% under the null where the chi-square test gave
5.2-8.2%. Its power was about 4% lower on average, mostly with 25
subjects per group, where part of the chi-square test's apparent power
comes from its excess size.

## References

Luo X, Huang CY (2011). Analysis of recurrent gap time data using the
weighted risk-set method and the modified within-cluster resampling
method. *Statistics in Medicine*, 30, 301-311.
[doi:10.1002/sim.4074](https://doi.org/10.1002/sim.4074) .

Pauly M, Brunner E, Konietschke F (2015). Asymptotic permutation tests
in general factorial designs. *Journal of the Royal Statistical Society:
Series B*, 77(2), 461-473.
[doi:10.1111/rssb.12073](https://doi.org/10.1111/rssb.12073) .

Brendel M, Janssen A, Mayer C-D, Pauly M (2014). Weighted logrank
permutation tests for randomly right censored life science data.
*Scandinavian Journal of Statistics*, 41(3), 742-761.
[doi:10.1111/sjos.12059](https://doi.org/10.1111/sjos.12059) .

Satterthwaite FE (1946). An approximate distribution of estimates of
variance components. *Biometrics Bulletin*, 2(6), 110-114.
[doi:10.2307/3002019](https://doi.org/10.2307/3002019) .

Bell RM, McCaffrey DF (2002). Bias reduction in standard errors for
linear regression with multi-stage samples. *Survey Methodology*, 28(2),
169-181.

## Examples

``` r
dat <- data.frame(
  id = rep(1:4, each = 3),
  episode = rep(1:3, 4),
  gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4),
  status = rep(c(1, 1, 0), 4),
  arm = rep(c("A", "A", "B", "B"), each = 3)
)
# Two subjects per arm: the default jackknife reference warns that
# permutation is safer with this few subjects.
suppressWarnings(wc_logrank(dat, group = "arm", episode = "episode", rho = 0))
#> $method
#> [1] "Luo-Huang WRS G_rho*"
#> 
#> $rho
#> [1] 0
#> 
#> $interpretation
#> [1] "recurrent gap-time log-rank analogue"
#> 
#> $group0
#> [1] "A"
#> 
#> $group1
#> [1] "B"
#> 
#> $n_subjects
#> [1] 4
#> 
#> $G
#> [1] 0.1041667
#> 
#> $se
#> [1] 0.02708333
#> 
#> $z
#> [1] 3.846154
#> 
#> $chisq
#> [1] 14.7929
#> 
#> $df
#> [1] 1
#> 
#> $p.value
#> [1] 0.003752827
#> 
#> $inference
#> [1] "jackknife_df"
#> 
#> $nu_hat
#> [1] 9.224633
#> 
#> $statistic_F
#> [1] 14.7929
#> 
#> $df1
#> [1] 1
#> 
#> $df2
#> [1] 9.224633
#> 
#> $B
#> NULL
#> 
#> $permutation_statistic
#> NULL
#> 
#> $subject_influence
#>   id        psi event_score
#> 1  1 0.06944444  -0.4166667
#> 2  2 0.11111111  -0.2500000
#> 3  3 0.12500000   0.5000000
#> 4  4 0.11111111   0.5833333
#> 
#> $detail
#>   time risk risk_group1 expected_group_fraction  dN  dLambda0 surv_left weight
#> 1    1  4.0         2.0               0.5000000 1.0 0.2500000     1.000      1
#> 2    2  3.0         1.5               0.5000000 1.5 0.5000000     0.750      1
#> 3    3  1.5         0.5               0.3333333 1.0 0.6666667     0.375      1
#> 4    4  0.5         0.0               0.0000000 0.5 1.0000000     0.125      1
#> 
# The published Luo-Huang chi-square test:
wc_logrank(dat, group = "arm", episode = "episode",
  inference = "asymptotic")$p.value
#> Warning: The smallest group has 2 subjects (< 15). Analytic references can over-reject with this few subjects, especially with frailty and rho = 0; consider inference = "permutation". Set options(recurSurvTests.min_arm = 0) to silence.
#> [1] 0.0498602
wc_logrank(dat, group = "arm", episode = "episode",
  inference = "permutation", B = 199, seed = 1)$p.value
#> [1] 0.305
```
