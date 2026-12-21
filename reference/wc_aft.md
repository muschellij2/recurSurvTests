# Wang-Chang-weighted accelerated failure time model for recurrent gap times

Fits the semiparametric accelerated failure time (AFT) model \$\$\log
T\_{ij} = Z_i^\top \beta + \epsilon\_{ij}\$\$ for the Wang-Chang-type
marginal gap-time distribution, with the \\\epsilon\_{ij}\\ sharing an
unspecified common distribution. The estimate solves the Gehan rank
estimating equation, with each used gap weighted \\1/m_i^\*\\ as in
[`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md).

## Usage

``` r
wc_aft(
  formula,
  data,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  gaps = c("all", "first"),
  se = c("bootstrap", "none"),
  B = 200,
  seed = NULL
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

- gaps:

  `"all"` (default) fits the WC-weighted model to every used gap with
  weights \\1/m_i^\*\\. `"first"` fits the same model to each subject's
  first gap only (one unweighted gap per subject, censored if the
  subject had no event). The first-gap fit needs no exchangeability
  across episodes; Huang, Luo and Follmann (2011) suggest comparing the
  two fits, and the model checks applied to either fit.

- se:

  `"bootstrap"` (default) or `"none"`.

- B:

  Number of bootstrap replicates for the standard errors.

- seed:

  Optional integer seed for the bootstrap weights.

## Value

An object of class `wc_aft`, a list with:

- `coefficients`, `var`: the estimates and their bootstrap variance
  (`NULL` when `se = "none"`);

- `boot`: the bootstrap coefficient matrix;

- `used_data`: the used gaps, with weights;

- `x`: the gap-level model matrix (no intercept);

- counts of subjects, used gaps and events.

Methods: [`print()`](https://rdrr.io/r/base/print.html),
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html) and `broom::tidy()`. Check
the model with
[`wc_aft_check()`](https://johnmuschelli.com/recurSurvTests/reference/wc_aft_check.md).

## Estimator

Let \\e\_{ij}(\beta) = \log Y\_{ij} - Z_i^\top\beta\\ be the residuals
of the used gaps and \\w\_{ij} = 1/m_i^\*\\. The estimate minimizes the
convex Gehan loss \$\$L(\beta) = \sum\_{(i,j)} \sum\_{(k,l)} w\_{ij}
w\_{kl} \delta\_{ij} \\e\_{kl}(\beta) - e\_{ij}(\beta)\\^+,\$\$ whose
subgradient is the weighted Gehan estimating function \\\sum w\_{ij}
w\_{kl} \delta\_{ij} (Z_i - Z_k) I(e\_{kl} \ge e\_{ij})\\. With one gap
per subject this is the usual Gehan estimator (Jin et al. 2003). The
loss and its subgradient are computed in \\O(N \log N)\\ time for \\N\\
used gaps. One covariate uses
[`stats::optimize()`](https://rdrr.io/r/stats/optimize.html); several
use BFGS followed by Nelder-Mead.

The used-gap rule is the one in
[`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md)
and
[`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md):
the terminal censored gap is dropped unless it is the subject's only
gap. This is the AFT model whose averaged residual Huang, Luo and
Follmann (2011, Section 6) define. Chang (2004) studies rank estimation
of AFT models for serial gap times.

## Variance

Standard errors come from the subject-weighted bootstrap of Jin, Ying
and Wei (2001): each replicate draws i.i.d. Exp(1) subject weights,
multiplies them into the gap weights and refits. This needs no density
estimate. Use `se = "none"` to skip it.

Positive \\\beta\\ means longer gaps: \\\exp(\beta_k)\\ is the
multiplicative effect on gap time (time ratio) of a unit increase in
\\Z_k\\. The model has no intercept; the location of the error
distribution is not identified by rank estimation.

Covariates must be subject-level (constant across a subject's used
gaps).

## References

Huang CY, Luo X, Follmann DA (2011). A model checking method for the
proportional hazards model with recurrent gap time data.
*Biostatistics*, 12, 535-547.
[doi:10.1093/biostatistics/kxq071](https://doi.org/10.1093/biostatistics/kxq071)
.

Jin Z, Lin DY, Wei LJ, Ying Z (2003). Rank-based inference for the
accelerated failure time model. *Biometrika*, 90, 341-353.
[doi:10.1093/biomet/90.2.341](https://doi.org/10.1093/biomet/90.2.341) .

Jin Z, Ying Z, Wei LJ (2001). A simple resampling method by perturbing
the minimand. *Biometrika*, 88, 381-390.
[doi:10.1093/biomet/88.2.381](https://doi.org/10.1093/biomet/88.2.381) .

Chang SH (2004). Estimating marginal effects in accelerated failure time
models for serial sojourn times among repeated events. *Lifetime Data
Analysis*, 10, 175-190.

Huang Y, Chen YQ (2003). Marginal regression of gaps between recurrent
events. *Lifetime Data Analysis*, 9, 293-303.
[doi:10.1023/A:1025892922453](https://doi.org/10.1023/A%3A1025892922453)
.

## See also

[`wc_aft_check()`](https://johnmuschelli.com/recurSurvTests/reference/wc_aft_check.md),
[`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md),
[`wc_quantreg()`](https://johnmuschelli.com/recurSurvTests/reference/wc_quantreg.md).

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
fit <- wc_aft(~ z, dat, B = 100, seed = 1)
fit
#> Wang-Chang-weighted (1/m*) Gehan AFT model for recurrent gap times
#> Subjects: 40, used gaps: 174, events: 174
#> Standard errors: subject-weighted bootstrap, B = 100
#> Positive coefficients mean longer gaps (time ratio = exp(coef)).
#> 
#>  term estimate std.error statistic   p.value time.ratio conf.low conf.high
#>     z   0.6391    0.1299      4.92 8.674e-07      1.895   0.3845    0.8937
```
