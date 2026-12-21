# Proportional-hazards checks for the Wang-Chang-weighted Cox model

Tests the proportional-hazards assumption of a
[`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md)
fit, that is, PH for the **Wang-Chang-type marginal gap hazard**. Two
methods are available, and both keep the subject as the resampling or
clustering unit.

## Usage

``` r
wc_ph_test(
  fit,
  method = c("score_process", "schoenfeld"),
  B = 1000,
  seed = NULL,
  multiplier = c("gaussian", "rademacher"),
  n_paths = 50,
  transform = c("km", "identity", "log", "rank")
)
```

## Arguments

- fit:

  A
  [`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md)
  object.

- method:

  `"score_process"` (default) or `"schoenfeld"`.

- B:

  Number of multiplier replicates (score process only).

- seed:

  Optional integer seed for the multipliers.

- multiplier:

  `"gaussian"` or `"rademacher"` subject multipliers.

- n_paths:

  Number of simulated processes to keep for plotting.

- transform:

  Time transform for the Schoenfeld test: `"km"`, `"identity"`, `"log"`
  or `"rank"`.

## Value

An object of class `wc_ph_test`, with:

- `table`: a data frame of per-covariate and `GLOBAL` statistics and
  p-values.

- For `"score_process"`, also:

  - `times`;

  - `observed`, the standardized observed processes (T x p);

  - `paths`, a T x p x `n_paths` array of simulated processes;

  - `sup_null`, the B x p simulated suprema.

- For `"schoenfeld"`, also `schoenfeld`, the weighted Schoenfeld
  residuals.

Methods: [`print()`](https://rdrr.io/r/base/print.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
`broom::tidy()`.

## Cumulative score process (`method = "score_process"`)

This is the pseudo-score process test of Huang, Luo and Follmann (2011),
who adapted the cumulative-residual checks of Lin, Wei and Ying (1993)
and Spiekerman and Lin (1996) to the Huang-Chen estimator. The observed
process is the weighted score process in gap time: \$\$U_k(\hat\beta, t)
= \sum_i \sum\_{j \le m_i^\*} m_i^{\*-1} \int_0^t \\X\_{ijk} - \bar
X_k(\hat\beta, s)\\\\ dN\_{ij}(s),\$\$ which is the cumulative sum of
weighted Schoenfeld residuals. Let \\\psi_i(t)\\ be subject \\i\\'s
aggregated martingale-residual score contribution up to \\t\\, and
\\I(\hat\beta,t)\\ the cumulative weighted information. The null
distribution of \\U\\ is approximated by the multiplier process (Huang,
Luo and Follmann's \\\hat\Psi_i\\ with \\f(Z) = Z\\ and \\z = \infty\\)
\$\$\tilde U(t) = \sum_i \xi_i \psi_i(t) - I(\hat\beta,t)
I(\hat\beta,\infty)^{-1} \sum_i \xi_i \psi_i(\infty),\$\$ with i.i.d.
subject-level multipliers \\\xi_i\\, either standard Gaussian or
Rademacher. Because every multiplier applies to a whole subject,
within-subject dependence among gaps is preserved. Each process is
standardized by the robust score standard deviation \\\\\sum_i
\psi\_{ik}(\infty)^2\\^{1/2}\\. That constant does not change the
p-values. The statistic for covariate \\k\\ is \\\sup_t \|W_k(t)\|\\.
The global statistic is the maximum over covariates; Huang, Luo and
Follmann instead take the supremum of the sum of the standardized
processes, and the two coincide for one covariate. Rademacher
multipliers are an addition. P-values are \\(1 + \\\\T^\*\_b \ge
T\\)/(B + 1)\\.

## Weighted Schoenfeld test (`method = "schoenfeld"`)

A score test of \\\theta = 0\\ in \\\beta(t) = \beta + \theta g(t)\\, in
the manner of Grambsch and Therneau (1994), but with 1/m\* weights and a
subject-level robust variance. It is not in Huang, Luo and Follmann
(2011). The score for \\\theta\\ is \\\sum g(t)\\ m^{\*-1} \times\\
(Schoenfeld residual) over event gaps. The subject influence term is
\\\phi_i = \psi^g_i - I\_{g\beta} I^{-1}\psi_i(\infty)\\, which adjusts
for the estimation of \\\beta\\. The test uses \\U\_\theta^\top (\sum_i
\phi_i\phi_i^\top)^{-1} U\_\theta\\, with 1 df per covariate and p df
for the global test. `transform` chooses \\g\\:

- `"km"`: \\1 - \hat S\_{WC}(t-)\\, from the Wang-Chang weighted
  product-limit;

- `"identity"`: \\t\\;

- `"log"`: \\\log t\\;

- `"rank"`: the rank of the distinct event time.

Note that
[`survival::cox.zph()`](https://rdrr.io/pkg/survival/man/cox.zph.html)
applied to the `fit` component uses the model-based, not cluster-robust,
variance.

## Calibration

Both tests use first-order (HC0-type) subject-level variability.

- The multiplier bootstrap keeps \\\psi_i\\ fixed. It therefore inherits
  the finite-sample behaviour of the sandwich. With few subjects, or a
  heavy-tailed distribution of subject contributions (strong frailty,
  very unequal \\m\\), it can be anti-conservative, as the Luo-Huang
  Wald tests are.

- See `data-raw/wc-regression-validation/` for a simulation of size and
  power.

## Scope

Functional-form, link-function and global checks of the same model are
in
[`wc_cox_check()`](https://johnmuschelli.com/recurSurvTests/reference/wc_cox_check.md).

Andersen-Gill, PWP, WLW or Lin-Wei-Yang-Ying diagnostics, such as
`mets::gof.phreg()`, `goftte` and `reReg`, check models for other
estimands (calendar-time intensities or mean functions). They are
complements, not substitutes.

## References

Huang CY, Luo X, Follmann DA (2011). A model checking method for the
proportional hazards model with recurrent gap time data.
*Biostatistics*, 12, 535-547.
[doi:10.1093/biostatistics/kxq071](https://doi.org/10.1093/biostatistics/kxq071)
.

Lin DY, Wei LJ, Ying Z (1993). Checking the Cox model with cumulative
sums of martingale-based residuals. *Biometrika*, 80, 557-572.
[doi:10.1093/biomet/80.3.557](https://doi.org/10.1093/biomet/80.3.557) .

Spiekerman CF, Lin DY (1996). Checking the marginal Cox model for
correlated failure time data. *Biometrika*, 83, 143-156.
[doi:10.1093/biomet/83.1.143](https://doi.org/10.1093/biomet/83.1.143) .

Grambsch PM, Therneau TM (1994). Proportional hazards tests and
diagnostics based on weighted residuals. *Biometrika*, 81, 515-526.
[doi:10.1093/biomet/81.3.515](https://doi.org/10.1093/biomet/81.3.515) .

Huang Y, Chen YQ (2003). Marginal regression of gaps between recurrent
events. *Lifetime Data Analysis*, 9, 293-303.
[doi:10.1023/A:1025892922453](https://doi.org/10.1023/A%3A1025892922453)
.

## See also

[`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md),
[`wc_cox_check()`](https://johnmuschelli.com/recurSurvTests/reference/wc_cox_check.md).

## Examples

``` r
set.seed(1)
dat <- do.call(rbind, lapply(1:30, function(i) {
  x <- i %% 2
  ev <- cumsum(rexp(20, rate = exp(0.5 * x)))
  ev <- ev[ev < 4]
  g <- diff(c(0, ev, 4))
  data.frame(id = i, gap = g, status = c(rep(1, length(ev)), 0), x = x)
}))
fit <- wc_coxph(~ x, dat)
ph <- wc_ph_test(fit, B = 200, seed = 1)
ph
#> PH check for the WC-weighted marginal gap-time Cox model: cumulative score process
#> Supremum test, gaussian subject multipliers, B = 200, subjects = 30
#> 
#>    term statistic p.value
#>       x     0.598  0.6468
#>  GLOBAL     0.598  0.6468
plot(ph)

wc_ph_test(fit, method = "schoenfeld")
#> PH check for the WC-weighted marginal gap-time Cox model: weighted Schoenfeld test
#> g(t) = km; subject-cluster robust variance; subjects = 30
#> 
#>    term statistic df p.value
#>       x 0.0001026  1  0.9919
#>  GLOBAL 0.0001026  1  0.9919
```
