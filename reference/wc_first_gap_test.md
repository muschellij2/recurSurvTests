# Test whether all-gap and first-gap coefficients agree

Fits the same Wang-Chang-weighted regression model twice, to all used
gaps (each weighted \\1/m_i^\*\\) and to each subject's first gap only
(`gaps = "first"`), and tests whether the two coefficient vectors are
equal. The covariance of the difference comes from refitting both models
on the same perturbed subject sets, so the dependence between the two
fits is kept.

## Usage

``` r
wc_first_gap_test(
  formula,
  data,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  model = c("coxph", "aft"),
  variance = c("jackknife", "multiplier"),
  B = 200,
  seed = NULL,
  ...
)
```

## Arguments

- formula:

  One-sided formula giving the covariates, for example `~ arm + age`.
  The survival response is built from `gap` and `status`. Specials such
  as `strata()`, `cluster()`, `frailty()` and `tt()` are not allowed.

- data:

  A data frame in long recurrent gap-time format, with one row per gap
  and the terminal censored gap last within subject.

- id, gap, status:

  Character column names for the subject identifier, gap duration and
  event indicator.

- episode:

  Optional character name of an episode-order column.

- model:

  `"coxph"` for
  [`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md)
  or `"aft"` for
  [`wc_aft()`](https://johnmuschelli.com/recurSurvTests/reference/wc_aft.md).

- variance:

  `"jackknife"` (default) or `"multiplier"`.

- B:

  Number of multiplier refits (ignored by the jackknife).

- seed:

  Optional integer seed for the multiplier weights.

- ...:

  Passed to
  [`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md)
  (for example `ties`).

## Value

An object of class `wc_first_gap_test`, a list with `coefficients` (a
matrix with columns `all`, `first` and `difference`), `var` (covariance
of the difference), `statistic` (the Wald statistic \\W\\), `df`, `df2`
(jackknife only), `p.value`, `p.value.chisq`, `variance`, `model`,
`n_subjects`, `replicates` (the refit differences), and the two fits
`fit_all` and `fit_first`.

## Null hypothesis

If each subject's gaps are exchangeable (for example i.i.d. given a
subject frailty), the 1/m\*-weighted used gaps and the first gaps have
the same marginal distribution given the covariates, even when the
number of gaps depends on the covariates. Both fits then estimate the
same coefficients, including the same working-model projection when the
model is misspecified. Huang, Luo and Follmann (2011) compared the two
fits informally to detect non-exchangeable gaps. A difference points to
gaps whose distribution changes with episode number (a trend, a distinct
first gap) together with gap counts that depend on the covariates; the
1/m\* weighting is then not a contrast of a single gap distribution. A
non-significant result does not establish exchangeability: a trend that
does not interact with the covariates leaves both coefficients the same.

## Variance

Let \\D = \hat\beta\_{all} - \hat\beta\_{first}\\ with \\p\\ components.

- `variance = "jackknife"` (default) refits both models with each
  subject left out once. The covariance of \\D\\ is \\(n-1)/n\\ times
  the sum of squared deviations of the \\n\\ delete-one differences, and
  \\W = D^\top V^{-1} D\\ is referred to \\p(n-1)/(n-p)\\ times an
  \\F(p, n-p)\\ variable (\\t\_{n-1}^2\\ for one coefficient).

- `variance = "multiplier"` refits both models with the same i.i.d.
  Exp(1) subject weights multiplied into the gap weights (Jin, Ying and
  Wei 2001), `B` times, and refers \\W\\ to a chi-square with \\p\\
  degrees of freedom.

Refits reuse the used-gap data and weights of the full fits; leaving a
subject out does not change any other subject's \\1/m^\*\\ weight.

## Calibration

In 2,000 null data sets per cell (exchangeable gaps, gap counts that
grow with the covariate, 50-200 subjects, with and without frailty;
`data-raw/wc-first-gap-test/`), the default jackknife rejected 3.7-5.5%
at the 5% level for the AFT model and 2.4-4.4% for the Cox model. The
multiplier bootstrap with its chi-square reference rejected 5.2-6.9%
(AFT) and 6.2-8.2% (Cox). Power against an episode trend was higher for
the AFT model, especially with frailty. Use the jackknife; prefer
`model = "aft"` to detect non-exchangeable gaps.

## References

Huang CY, Luo X, Follmann DA (2011). A model checking method for the
proportional hazards model with recurrent gap time data.
*Biostatistics*, 12, 535-547.
[doi:10.1093/biostatistics/kxq071](https://doi.org/10.1093/biostatistics/kxq071)
. Jin Z, Ying Z, Wei LJ (2001). A simple resampling method by perturbing
the minimand. *Biometrika*, 88, 381-390.
[doi:10.1093/biomet/88.2.381](https://doi.org/10.1093/biomet/88.2.381) .
Huang Y, Chen YQ (2003). Marginal regression of gaps between recurrent
events. *Lifetime Data Analysis*, 9, 293-303.
[doi:10.1023/A:1025892922453](https://doi.org/10.1023/A%3A1025892922453)
.

## See also

[`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md),
[`wc_aft()`](https://johnmuschelli.com/recurSurvTests/reference/wc_aft.md),
[`wc_cox_check()`](https://johnmuschelli.com/recurSurvTests/reference/wc_cox_check.md),
[`wc_aft_check()`](https://johnmuschelli.com/recurSurvTests/reference/wc_aft_check.md).

## Examples

``` r
set.seed(1)
dat <- do.call(rbind, lapply(1:60, function(i) {
  z <- rnorm(1)
  ev <- cumsum(exp(0.5 * z + rnorm(20, sd = 0.7)))
  ev <- ev[ev < 6]
  g <- diff(c(0, ev, 6))
  data.frame(id = i, gap = g, status = c(rep(1, length(ev)), 0), z = z)
}))
wc_first_gap_test(~ z, dat)
#> All-gap versus first-gap coefficients (Cox, wc_coxph())
#> Variance: subject jackknife; subjects = 60
#> 
#>       all   first difference     se
#> z -0.6515 -0.6626     0.0111 0.1023
#> 
#> Wald = 0.01184, reference F(1, 59), p-value = 0.9137
wc_first_gap_test(~ z, dat, model = "aft")
#> All-gap versus first-gap coefficients (AFT, wc_aft())
#> Variance: subject jackknife; subjects = 60
#> 
#>      all  first difference     se
#> z 0.5246 0.4722     0.0524 0.0788
#> 
#> Wald = 0.4429, reference F(1, 59), p-value = 0.5083
```
