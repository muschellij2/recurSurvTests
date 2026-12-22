# Global and local functional tests of equal Wang-Chang curves

Treats Wang-Chang gap-time survival curves as functional means of
subject-level curves and tests `H0: S_0(t) = S_1(t)` for all `t` on the
completed-gap grid up to `tau`. With `local = TRUE` it also returns a
simultaneous (max-t) band for `Delta(t) = S_1(t) - S_0(t)` and the
gap-time intervals in which the curves differ.

## Usage

``` r
wc_curve_test(
  data,
  group,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  statistic = c("cvm", "ks", "l2", "integrated"),
  tau = Inf,
  inference = c("permutation", "asymptotic", "jackknife_df"),
  local = FALSE,
  conf.level = 0.95,
  B = 999,
  seed = NULL
)
```

## Arguments

- data:

  A data frame in long recurrent gap-time format (one row per gap, final
  row per subject censored).

- group:

  Character scalar naming a subject-level two-group variable. The first
  group (first factor level, or smallest value) is the reference.

- id, gap, status, episode:

  Column names, as for
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- statistic:

  One of

  - `"ks"`: studentized supremum `max_t |Delta(t)| / se(t)`;

  - `"l2"`: `integral Delta(t)^2 dt` (Lebesgue measure on gap time);

  - `"cvm"`: Cramer-von Mises type `integral Delta(t)^2 dF(t)` with `F`
    the pooled Wang-Chang distribution;

  - `"integrated"`: Pepe-Fleming weighted integrated difference
    `integral w(t) Delta(t) dt`.

- tau:

  Upper limit of the gap-time domain. `Inf` uses the largest completed
  gap; a finite `tau` within the bulk of the data is recommended,
  because the far tail rests on few subjects. In package simulations the
  simultaneous band covered the true difference in 72-89% of datasets
  when one group's survival fell to about 1% before `tau`, and in 90-95%
  when only times with that survival at least 0.05 were counted
  (`data-raw/interval-band-check/`).

- inference:

  `"permutation"` (default; studentized subject-label permutation, see
  Details), `"asymptotic"` (Gaussian multiplier for `"ks"`, the
  Welch-Satterthwaite chi-square-mixture approximation for `"l2"` and
  `"cvm"`, normal for `"integrated"`), or `"jackknife_df"`
  (`"integrated"` only: `t` reference with effective df). Analytic
  references warn when the smallest group has fewer than 15 subjects,
  and permutation warns above 2000 subjects; see the *Small-sample
  inference* section of
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- local:

  Logical; if `TRUE`, return a simultaneous max-t band for `Delta(t)`
  and the intervals where zero lies outside it.

- conf.level:

  Confidence level of the simultaneous band.

- B:

  Number of permutations.

- seed:

  Optional random seed.

## Value

A `wc_compare_test` list with the statistic, p-value, the curves
(`curves`: time, `surv0`, `surv1`, `diff`, pointwise `se`), and, if
`local = TRUE`, `band` (with `lower`, `upper`, `differs`), the band
critical value `crit`, and `regions` (contiguous intervals where the
band excludes zero).

## Details

**Functional view.** If every subject has at least one completed gap,
the Wang-Chang curve of a group is exactly the mean of the subject
empirical gap survival curves. The unit of inference is therefore the
subject curve. Subject curves are represented by delete-one-subject
jackknife pseudo-curves, which equal the subject empirical curves in
that case and give the subject-level linearisation otherwise (for
example when some subjects contribute only one censored gap). Each
group's covariance is estimated separately (Behrens-Fisher form), so no
equal-covariance assumption is made.

**L2 / CvM.** The `"asymptotic"` option approximates the null
distribution of `T = sum_j v_j Delta_j^2` by `beta * chi^2_d` matching
the first two cumulants of the Gaussian quadratic form with covariance
`Sigma_1/n_1 + Sigma_0/n_0`, using bias-corrected trace estimators, as
in the L2-norm tests of Zhang (2013) and Zhang et al. (2020). The
two-sample unequal-covariance form is an adaptation to subject curves.

**Studentized permutation.** Group labels are permuted across subjects
and the statistic is recomputed after studentization: pointwise for
`"ks"` (max-t), by the Welch-Satterthwaite p-value (prepivoting) for
`"l2"` and `"cvm"`, and by its pseudo-value standard error for
`"integrated"`. The permutation test is exact when the arms are
exchangeable under the null. Studentization makes the scalar
`"integrated"` test asymptotically valid under unequal censoring or
frailty spread (Janssen 1997); for the functional statistics it corrects
the marginal scale only, so it is approximate when the two groups'
covariance functions differ in shape and the group sizes are unbalanced.

**Small samples.** The analytic references are large-sample
approximations. In the PSG-shaped smoke test the Gaussian-multiplier
`"ks"` reference rejected 13.5% (7 vs 21) and 10.5% (30 vs 90) of null
data sets, and the Welch-Satterthwaite `"l2"` reference 9.5% at 7 vs 21
(5.5% at 30 vs 90); the permutation versions held 4-6%. Prefer
`"permutation"` unless both groups are large.

**Local band.** The band is `Delta(t) +/- c se(t)`, with `c` the
`conf.level` quantile of the permutation (or multiplier) distribution of
the studentized supremum. A gap time is flagged when zero lies outside
the band; under the global null the probability of any flag is at most
`1 - conf.level` (single-step max-t; strong familywise control requires
subset pivotality, Westfall & Young 1993). The global `"ks"` test
rejects at level `1 - conf.level` exactly when some time is flagged.
Global envelope tests (Mrkvicka et al. 2020; GET) and interval-wise
testing (Pini & Vantini 2017) are related alternatives with different
error-rate guarantees; they are not implemented here.

**Pepe-Fleming weight.** `w(t) = C_0 C_1 / (p_1 C_1 + p_0 C_0)` with
`C_g(t) = min(1, Rbar_g(t) / S_g(t-))` the weighted-risk-set analogue of
the censoring survival (`Rbar_g` is the mean subject WRS risk). For data
in which all used gaps are completed, `C_g = 1` and the statistic
reduces to a restricted mean gap-time difference up to `tau` (compare
[`wc_rmst_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_rmst_test.md)).

None of these statistics is a log-rank test; they contrast survival
curves, not hazards.

## Calibration in package simulations

Null rejection rates at the 5% level from 5,000 replicates of PSG-shaped
data (B = 999; `data-raw/wc-compare-validation/`). Exchangeable arms:
equal frailty spread in both arms. Unequal spread: frailty SD 0.9 in the
small arm and 0.3 in the large arm, with the same marginal gap
distribution.

|  |  |  |  |  |
|----|----|----|----|----|
| Statistic, reference | 7 vs 21 | 30 vs 90 | Unequal spread, 7 vs 21 | Unequal spread, 28 vs 84 |
| CvM, permutation | 4.9 | 5.1 | 6.7 | 5.5 |
| L2, permutation | 5.0 | 4.9 | 9.0 | 5.8 |
| L2, Welch-Satterthwaite | 9.6 | 5.8 | 13.7 | 6.7 |
| integrated, permutation | 5.1 | 5.0 | 9.2 | 5.6 |
| KS, permutation | 5.4 | 4.7 | 56.0 | 20.7 |
| KS, multiplier | 12.1 | 8.8 | 58.9 | 22.7 |

The default statistic is `"cvm"`: it was the best calibrated under
unequal frailty spread and had more power than KS against a proportional
change in gap scale (43.8% vs 34.2% at 30 vs 90). KS had more power for
a change confined to the upper tail (17.0% vs 4.7%), but it is not
robust to unequal frailty spread.

## References

Wang MC, Chang SH (1999). *Journal of the American Statistical
Association*, 94, 146-153.

Pepe MS, Fleming TR (1989). Weighted Kaplan-Meier statistics: a class of
distance tests for censored survival data. *Biometrics*, 45, 497-507.
[doi:10.2307/2531492](https://doi.org/10.2307/2531492) .

Zhang JT (2013). *Analysis of Variance for Functional Data*. Chapman &
Hall/CRC, Boca Raton.

Zhang JT, Guo J, Zhou B, Cheng MY (2020). A simple two-sample test in
high dimensions based on L2-norm. *Journal of the American Statistical
Association*, 115, 1011-1027.
[doi:10.1080/01621459.2019.1604366](https://doi.org/10.1080/01621459.2019.1604366)
.

Janssen A (1997). Studentized permutation tests for non-i.i.d.
hypotheses and the generalized Behrens-Fisher problem. *Statistics &
Probability Letters*, 36, 9-21.

Westfall PH, Young SS (1993). *Resampling-Based Multiple Testing*.
Wiley.

Mrkvicka T, Myllymaki M, Jilek M, Hahn U (2020). A one-way ANOVA test
for functional data with graphical interpretation. *Kybernetika*, 56(3),
432-458.
[doi:10.14736/kyb-2020-3-0432](https://doi.org/10.14736/kyb-2020-3-0432)
.

Myllymaki M, Mrkvicka T (2024). GET: Global envelopes in R. *Journal of
Statistical Software*, 111(3), 1-40.
[doi:10.18637/jss.v111.i03](https://doi.org/10.18637/jss.v111.i03) .

Pini A, Vantini S (2017). Interval-wise testing for functional data.
*Journal of Nonparametric Statistics*, 29(2), 407-424.
[doi:10.1080/10485252.2017.1306627](https://doi.org/10.1080/10485252.2017.1306627)
.

Dobler D, Beyersmann J, Pauly M (2017). Non-strange weird resampling for
complex survival data. *Biometrika*, 104, 699-711.

## Examples

``` r
dat <- data.frame(
  id = rep(1:6, each = 3), episode = rep(1:3, 6),
  gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1),
  status = rep(c(1, 1, 0), 6),
  arm = rep(c("A", "B"), each = 9)
)
wc_curve_test(dat, group = "arm", episode = "episode", statistic = "l2",
              inference = "asymptotic")
#> Warning: The smallest group has 3 subjects (< 15). Analytic references can over-reject with this few subjects, especially with frailty and rho = 0; consider inference = "permutation". Set options(recurSurvTests.min_arm = 0) to silence.
#> Wang-Chang functional curve test (l2)
#> Estimand: Wang-Chang marginal recurrent gap-time survival curves (difference S1 - S0)
#> Groups: A (reference) vs B
#> Subjects: 6; inference: asymptotic
#> Statistic: 0.5
#> p-value: 0.07216
```
