# Equivalence (TOST) test for the Wang-Chang restricted mean gap-time difference

Two one-sided tests of `H0: Delta <= lower` or `Delta >= upper` against
`H1: lower < Delta < upper`, where `Delta = mu_1(tau) - mu_0(tau)` is
the difference in Wang-Chang restricted mean gap times (second group
minus reference). Equivalence is concluded at level `alpha` when both
one-sided tests reject, equivalently when the `1 - 2 alpha` confidence
interval lies inside `(lower, upper)`.

## Usage

``` r
wc_tost(
  data,
  group,
  tau,
  margins,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  alpha = 0.05,
  inference = c("jackknife_df", "asymptotic")
)
```

## Arguments

- data:

  A data frame in long recurrent gap-time format (one row per gap, final
  row per subject censored).

- group:

  Character scalar naming a subject-level two-group variable. The first
  group (first factor level, or smallest value) is the reference.

- tau:

  Positive, finite restriction time.

- margins:

  Numeric length-2 vector `c(lower, upper)` with `lower < upper`, in
  gap-time units. Margins must be pre-specified on substantive grounds.

- id, gap, status, episode:

  Column names, as for
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- alpha:

  One-sided level of each test.

- inference:

  `"jackknife_df"` (default; `t` reference with group-wise effective df)
  or `"asymptotic"` (normal). Permutation is not offered, because the
  TOST null hypotheses are not exchangeability hypotheses. Analytic
  references warn when the smallest group has fewer than 15 subjects,
  and permutation warns above 2000 subjects; see the *Small-sample
  inference* section of
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

## Value

A `wc_compare_test` list with the estimate, `se`, both one-sided
p-values, the TOST `p.value` (their maximum), the `1 - 2 alpha` interval
and a logical `equivalent`.

## Details

The restricted mean is a per-subject mean; see
[`wc_rmst_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_rmst_test.md).

## References

Schuirmann DJ (1987). A comparison of the two one-sided tests procedure
and the power approach for assessing the equivalence of average
bioavailability. *Journal of Pharmacokinetics and Biopharmaceutics*, 15,
657-680.

Royston P, Parmar MKB (2013). *BMC Medical Research Methodology*, 13,
152.
[doi:10.1186/1471-2288-13-152](https://doi.org/10.1186/1471-2288-13-152)
.

## Examples

``` r
dat <- data.frame(
  id = rep(1:6, each = 3), episode = rep(1:3, 6),
  gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1),
  status = rep(c(1, 1, 0), 6),
  arm = rep(c("A", "B"), each = 9)
)
wc_tost(dat, group = "arm", episode = "episode", tau = 4,
        margins = c(-1, 1))
#> Warning: The smallest group has 3 subjects (< 15). Analytic references can over-reject with this few subjects, especially with frailty and rho = 0; consider inference = "permutation". Set options(recurSurvTests.min_arm = 0) to silence.
#> Warning: Effective degrees of freedom nu_hat = 2.31 (< 20): a few subjects dominate the variance and the F/t reference can be too liberal or too conservative; consider inference = "permutation". Set options(recurSurvTests.min_nu = 0) to silence.
#> TOST equivalence test for the Wang-Chang restricted mean gap-time difference
#> Estimand: difference in per-subject restricted mean recurrent gap time up to tau (Wang-Chang)
#> Groups: A (reference) vs B
#> Subjects: 6; inference: jackknife_df
#> Estimate: 0.83333
#> Effective df (nu_hat): 2.306
#> p-value: 0.4057
```
