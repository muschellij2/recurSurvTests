# Averaged-residual model checks for the Wang-Chang-weighted AFT model

Checks the functional form of covariates, the link function, or the
model as a whole for a
[`wc_aft()`](https://johnmuschelli.com/recurSurvTests/reference/wc_aft.md)
fit. It uses the averaged residual that Huang, Luo and Follmann (2011,
Section 6) define for the accelerated failure time model, cumulated over
covariates and residual time as in Choi et al. (2024).

## Usage

``` r
wc_aft_check(
  fit,
  type = "functional_form",
  covariate = NULL,
  B = 500,
  seed = NULL,
  n_paths = 20,
  standardize = FALSE,
  max_grid = 50
)
```

## Arguments

- fit:

  A
  [`wc_aft()`](https://johnmuschelli.com/recurSurvTests/reference/wc_aft.md)
  object.

- type:

  One or more of `"functional_form"` (default), `"link"` and `"global"`.

- covariate:

  For `"functional_form"`, covariate names or column indices to check.
  Defaults to all.

- B:

  Number of resampling replicates (refits).

- seed:

  Optional integer seed.

- n_paths:

  Number of resampled processes to keep for plotting.

- standardize:

  Logical; divide the processes pointwise by their resampling standard
  deviation before taking the supremum.

- max_grid:

  For `"global"`, the largest number of residual-time and covariate grid
  points.

## Value

An object of class `c("wc_aft_check", "wc_cox_check")`, with `table`
(type, term, statistic, p.value), `processes` (for the functional-form
and link checks), `sup_null`, `B` and `n_subjects`. Methods:
[`print()`](https://rdrr.io/r/base/print.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
`broom::tidy()`.

## Averaged residuals

Under \\\log T\_{ij} = Z_i^\top\beta + \epsilon\_{ij}\\, the residual
times \\r\_{ij} = Y\_{ij}\exp(-Z_i^\top\hat\beta)\\ share one
distribution. With the averaged processes \\N_i^\*(t) = \sum_j
w\_{ij}\delta\_{ij} I(r\_{ij} \le t)\\ and \\R_i^\*(t) = \sum_j w\_{ij}
I(r\_{ij} \ge t)\\, \\w\_{ij} = 1/m_i^\*\\, and the weighted
Nelson-Aalen estimate \\\hat\Lambda_0\\ of the residual cumulative
hazard, the averaged residual is \\\hat M_i^\*(t) = N_i^\*(t) - \int_0^t
R_i^\*(u)\\d\hat\Lambda_0(u)\\.

## Processes

As in
[`wc_cox_check()`](https://johnmuschelli.com/recurSurvTests/reference/wc_cox_check.md),
the checks are special cases of \\W^\*(t, z) = \sum_i I(V_i \le z)\hat
M_i^\*(t)\\:

- `"functional_form"`: \\V_i = Z\_{ik}\\ at \\t = \infty\\, one test per
  covariate;

- `"link"`: \\V_i = Z_i^\top\hat\beta\\ at \\t = \infty\\;

- `"global"` (omnibus): \\I(Z_i \le z)\\ componentwise, over residual
  time \\t\\ and the observed covariate vectors \\z\\. Several types can
  be requested at once; they share the resampling.

## Null distribution

The Gehan estimating function is not differentiable, and the influence
of \\\hat\beta\\ on \\W^\*\\ involves the error density. Following the
resampling idea of Jin, Ying and Wei (2001) and the perturbed processes
of Choi et al. (2024, Theorem 2), each replicate draws i.i.d. Exp(1)
subject weights \\\phi_i\\, refits \\\beta\\, \\\Lambda_0\\ and the
residuals with gap weights \\\phi_i/m_i^\*\\, and recomputes \\W^\*\\.
The replicate minus the observed process approximates the null
fluctuation of \\W^\*\\. This avoids kernel density estimates, at the
cost of one refit per replicate. The covariate index of the link check
is held at \\\hat\beta\\.

The statistic is \\\sup\|W^\*\|\\, and p-values are \\(1 + \\\\T^\*\_b
\ge T\\)/(B + 1)\\. With `standardize = TRUE`, each point is divided by
the resampling standard deviation of \\W^\*\\ there, as in the
standardized tests of Choi et al. (2024). The standardized global check
is very conservative: in simulations its null rejection rate was below
1% at the 5% level, as Choi et al. also found for their standardized
omnibus test. Resampled paths that are non-zero at only a few grid
points get large standardized values there. The standardized
functional-form check does not have this problem. See
`data-raw/wc-aft-check/`.

## Assumptions

- Covariates must be subject-level.

- Gap times are assumed exchangeable within a subject. Huang, Luo and
  Follmann suggest comparing with the same check on first gaps only,
  which is the check of Choi et al. (2024).

- The time axis of the global check is residual time
  \\Y\exp(-Z^\top\hat\beta)\\, not gap time.

## References

Huang CY, Luo X, Follmann DA (2011). A model checking method for the
proportional hazards model with recurrent gap time data.
*Biostatistics*, 12, 535-547.
[doi:10.1093/biostatistics/kxq071](https://doi.org/10.1093/biostatistics/kxq071)
.

Choi D, Bae W, Yan J, Kang S (2024). A general model-checking procedure
for semiparametric accelerated failure time models. *Statistics and
Computing*, 34, 117.
[doi:10.1007/s11222-024-10431-7](https://doi.org/10.1007/s11222-024-10431-7)
.

Jin Z, Ying Z, Wei LJ (2001). A simple resampling method by perturbing
the minimand. *Biometrika*, 88, 381-390.
[doi:10.1093/biomet/88.2.381](https://doi.org/10.1093/biomet/88.2.381) .

Lin DY, Wei LJ, Ying Z (1993). Checking the Cox model with cumulative
sums of martingale-based residuals. *Biometrika*, 80, 557-572.
[doi:10.1093/biomet/80.3.557](https://doi.org/10.1093/biomet/80.3.557) .

## See also

[`wc_aft()`](https://johnmuschelli.com/recurSurvTests/reference/wc_aft.md),
[`wc_cox_check()`](https://johnmuschelli.com/recurSurvTests/reference/wc_cox_check.md).

## Examples

``` r
set.seed(1)
dat <- do.call(rbind, lapply(1:40, function(i) {
  z <- runif(1, 0, 2)
  ev <- cumsum(exp(0.5 * z + rnorm(20, sd = 0.7)))
  ev <- ev[ev < 8]
  g <- diff(c(0, ev, 8))
  data.frame(id = i, gap = g, status = c(rep(1, length(ev)), 0), z = z)
}))
fit <- wc_aft(~ z, dat, se = "none")
chk <- wc_aft_check(fit, type = c("functional_form", "global"), B = 100,
                    seed = 1)
chk
#> Averaged-residual check of the WC-weighted marginal gap-time AFT model
#> Unstandardized supremum test, Exp(1) subject-weight refits
#> B = 100, subjects = 40
#> 
#>             type   term statistic p.value
#>  functional_form      z     3.837 0.06931
#>           global GLOBAL     3.837  0.1089
plot(chk)

```
