# Averaged-residual model checks for the Wang-Chang-weighted Cox model

Checks the functional form of covariates, the link function, or the
model as a whole for a
[`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md)
fit, using the averaged martingale-like residual processes of Huang, Luo
and Follmann (2011). Proportional hazards is checked by
[`wc_ph_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_ph_test.md),
whose default `"score_process"` method is the pseudo-score process test
of the same paper.

## Usage

``` r
wc_cox_check(
  fit,
  type = c("functional_form", "link", "global"),
  covariate = NULL,
  B = 1000,
  seed = NULL,
  multiplier = c("gaussian", "rademacher"),
  n_paths = 20,
  standardize = FALSE,
  max_grid = 50
)
```

## Arguments

- fit:

  A
  [`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md)
  object.

- type:

  `"functional_form"` (default), `"link"` or `"global"`.

- covariate:

  For `"functional_form"`, covariate names or column indices to check.
  Defaults to all.

- B:

  Number of multiplier replicates.

- seed:

  Optional integer seed for the multipliers.

- multiplier:

  `"gaussian"` or `"rademacher"` subject multipliers.

- n_paths:

  Number of simulated processes to keep for plotting.

- standardize:

  Logical; divide the processes pointwise by their estimated standard
  deviation before taking the supremum. Default `FALSE`, the
  unstandardized test of Huang, Luo and Follmann (2011).

- max_grid:

  For `"global"`, the largest number of gap-time and covariate grid
  points used for the supremum (each is thinned to at most this many
  quantile points).

## Value

An object of class `wc_cox_check`, with:

- `table`: a data frame of statistics and p-values;

- `type`, `B`, `multiplier` and `n_subjects`;

- for `"functional_form"` and `"link"`, `processes`: a list with one
  element per test, each holding `z`, `observed` and `paths`;

- `sup_null`: the simulated suprema.

Methods: [`print()`](https://rdrr.io/r/base/print.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
`broom::tidy()`.

## Averaged residuals

For subject \\i\\, let \\N_i^\*(t)\\ and \\R_i^\*(t)\\ be the averaged
counting and at-risk processes over the \\m_i^\*\\ used gaps, each gap
weighted \\1/m_i^\*\\. The averaged martingale-like residual is \$\$\hat
M_i^\*(t) = N_i^\*(t) - \int_0^t \exp(Z_i^\top \hat\beta) R_i^\*(u)\\
d\hat\Lambda_0^\*(u).\$\$ It is the observed minus the expected
proportion of the subject's used gaps that end in an event by gap time
\\t\\. It is not a martingale.

## Processes

All checks are special cases of \$\$W^\*(t, z) = \sum_i I(V_i \le z)\\
\hat M_i^\*(t),\$\$ for an index \\V_i\\:

- `"functional_form"`: \\V_i = Z\_{ik}\\ at \\t = \tau\\ (the
  partial-mean process), one test per covariate. A systematic trend
  suggests that the covariate needs a transformation.

- `"link"`: \\V_i = Z_i^\top\hat\beta\\ at \\t = \tau\\.

- `"global"`: \\I(Z_i \le z)\\ componentwise, over gap time \\t\\ and
  the observed covariate vectors \\z\\. This omnibus check is sketched
  in the discussion of Huang, Luo and Follmann (2011).

The null distribution is approximated, as in Huang, Luo and Follmann
(2011) and Spiekerman and Lin (1996), by \\\sum_i \xi_i \hat\Psi_i(t,
z)\\ with i.i.d. subject multipliers \\\xi_i\\. Here \\\hat\Psi_i\\ is
the influence function of \\W^\*\\, which corrects for estimating
\\\beta\\ and \\\Lambda_0\\. The statistic is \\\sup \|W^\*\|\\, and
p-values are \\(1 + \\\\T^\*\_b \ge T\\)/(B + 1)\\.

With `standardize = TRUE`, each point of \\W^\*\\ and of the simulated
processes is divided by its estimated standard deviation \\\\\sum_i
\hat\Psi_i(t, z)^2\\^{1/2}\\ before the supremum is taken, as in the
standardized tests of Choi et al. (2024). Points with a negligible
standard deviation (for example the largest \\z\\, where \\W^\*\\ is
identically zero) are excluded. Standardization gives points in the
tails of the covariate distribution more weight; Choi et al. found it
more powerful in the AFT setting.

## Assumptions and calibration

- Covariates must be subject-level (constant across a subject's used
  gaps).

- The method assumes that gap times are exchangeable within a subject
  (for example, a renewal process given a frailty). Huang, Luo and
  Follmann suggest comparing with a Lin-Wei-Ying check on first gaps
  only. A disagreement points to a trend across episodes.

- Like
  [`wc_ph_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_ph_test.md),
  the multiplier keeps \\\hat\Psi_i\\ fixed and inherits first-order
  (HC0-type) calibration. See `data-raw/wc-cox-check-hlf/` for a
  replication of the published simulations.

## References

Huang CY, Luo X, Follmann DA (2011). A model checking method for the
proportional hazards model with recurrent gap time data.
*Biostatistics*, 12, 535-547.
[doi:10.1093/biostatistics/kxq071](https://doi.org/10.1093/biostatistics/kxq071)
.

Lin DY, Wei LJ, Ying Z (1993). Checking the Cox model with cumulative
sums of martingale-based residuals. *Biometrika*, 80, 557-572.
[doi:10.1093/biomet/80.3.557](https://doi.org/10.1093/biomet/80.3.557) .

Choi D, Bae W, Yan J, Kang S (2024). A general model-checking procedure
for semiparametric accelerated failure time models. *Statistics and
Computing*, 34, 117.
[doi:10.1007/s11222-024-10431-7](https://doi.org/10.1007/s11222-024-10431-7)
.

Spiekerman CF, Lin DY (1996). Checking the marginal Cox model for
correlated failure time data. *Biometrika*, 83, 143-156.
[doi:10.1093/biomet/83.1.143](https://doi.org/10.1093/biomet/83.1.143) .

Huang Y, Chen YQ (2003). Marginal regression of gaps between recurrent
events. *Lifetime Data Analysis*, 9, 293-303.
[doi:10.1023/A:1025892922453](https://doi.org/10.1023/A%3A1025892922453)
.

## See also

[`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md),
[`wc_ph_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_ph_test.md).

## Examples

``` r
set.seed(1)
dat <- do.call(rbind, lapply(1:40, function(i) {
  z <- runif(1, 0, 3)
  ev <- cumsum(rexp(20, rate = exp(0.5 * z)))
  ev <- ev[ev < 2]
  g <- diff(c(0, ev, 2))
  data.frame(id = i, gap = g, status = c(rep(1, length(ev)), 0), z = z)
}))
fit <- wc_coxph(~ z, dat)
ff <- wc_cox_check(fit, B = 200, seed = 1)
ff
#> Averaged-residual check of the WC-weighted marginal gap-time Cox model: functional form (partial-mean process) 
#> Unstandardized supremum test, gaussian subject multipliers, B = 200, subjects = 40
#> 
#>  term statistic p.value
#>     z     2.719  0.4527
plot(ff)

wc_cox_check(fit, type = "link", B = 200, seed = 1)
#> Averaged-residual check of the WC-weighted marginal gap-time Cox model: link function 
#> Unstandardized supremum test, gaussian subject multipliers, B = 200, subjects = 40
#> 
#>              term statistic p.value
#>  linear predictor     2.719  0.4527
```
