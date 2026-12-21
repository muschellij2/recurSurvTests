# Wang-Chang-weighted marginal Cox model for recurrent gap times

Fits a proportional-hazards model for the Wang-Chang-type marginal
recurrent gap-time distribution. Each subject's used gaps receive case
weight `1 / m*`, so every subject contributes total weight one.
Inference uses the subject-level (cluster) robust sandwich variance.

## Usage

``` r
wc_coxph(
  formula,
  data,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  gaps = c("all", "first"),
  ties = "breslow",
  timefix = FALSE,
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

- gaps:

  `"all"` (default) fits the WC-weighted model to every used gap with
  weights \\1/m_i^\*\\. `"first"` fits the same model to each subject's
  first gap only (one unweighted gap per subject, censored if the
  subject had no event). The first-gap fit needs no exchangeability
  across episodes; Huang, Luo and Follmann (2011) suggest comparing the
  two fits, and the model checks applied to either fit.

- ties:

  Tie handling passed to
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html):
  `"breslow"` (default, needed for the exact
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
  correspondence) or `"efron"`.

- timefix:

  Logical, passed to
  [`survival::coxph.control()`](https://rdrr.io/pkg/survival/man/coxph.control.html).
  Default `FALSE` treats gap times as tied only when exactly equal, as
  the rest of the package does.

- ...:

  Further arguments passed to
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html),
  for example `init`.

## Value

An object of class `wc_coxph`, a list with:

- `coefficients`, `var`: the estimates and the robust (subject-cluster)
  variance;

- `naive_var`: the model-based variance, which is not valid here;

- `robust_score_test`, `robust_wald_test`;

- `fit`: the underlying
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)
  object;

- `used_data`: the used gaps, with weights;

- `x`: the model matrix;

- counts of subjects, used gaps and events;

- `gap_level_covariates`: the names of any covariates that vary within
  subject.

Methods: [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html) and `broom::tidy()`. Check
proportional hazards with
[`wc_ph_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_ph_test.md).

## Estimand

Let \\S_x(t)\\ be the marginal gap-time survival function for covariate
value \\x\\. It is the subject-population average, with equal subject
weights, of within-subject gap survival. This is the curve that
[`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md)
estimates without covariates. The model is \$\$\lambda_x(t) =
\lambda_0(t)\exp(\beta^\top x), \qquad \lambda_x(t) = -\frac{d}{dt}\log
S_x(t),\$\$ so `exp(beta)` is the hazard ratio of the **Wang-Chang-type
marginal gap hazard**. It is not:

- a **conditional (frailty) hazard ratio**. Conditional proportional
  hazards given a gamma or log-normal frailty does *not* imply marginal
  proportional hazards. Positive-stable frailty is the classical
  exception: there the marginal hazard ratio is the conditional one
  raised to the power \\\alpha\\.

- a **calendar-time effect**. Andersen-Gill, Prentice-Williams-Peterson,
  Wei-Lin-Weissfeld and Lin-Wei-Yang-Ying models target calendar-time
  intensities, mean functions or order-specific hazards. They are useful
  complements, but their hazard ratios estimate different quantities.
  They do not validate, or get validated by, this model.

- the **unweighted gap-level marginal model**
  `coxph(Surv(gap, status) ~ x + cluster(id))`. That model gives each
  subject weight proportional to its number of gaps. It also includes
  the terminal censored gap, which is length-biased when gaps are
  serially associated. When the gap count is informative (for example
  through a frailty), it estimates a different hazard ratio.

## Used gaps and weights

The used-gap rule is the one in
[`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md)
and
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).
A subject with \\m \ge 2\\ observed gaps contributes its first \\m^\* =
m-1\\ completed gaps, and the terminal censored gap is dropped. A
subject with a single (censored) gap contributes that gap, with \\m^\* =
1\\. Each used gap has case weight \\1/m^\*\\. This is the estimator of
Huang and Chen (2003): their estimating function (their Equation 1)
averages over a subject's \\S_i = \max(M_i - 1, 1)\\ used gaps and then
over subjects, which is exactly these weights, and their baseline-hazard
estimator reduces to the Wang-Chang estimator without covariates. Luo
and Huang (2011) give the same estimator in weighted risk-set form, and
Darlington and Dixon (2013) call the same weighting "event-weighted
analysis". The subject-level robust variance corresponds to Huang and
Chen's model-free variance. With weights that are not frequency weights,
the model-based (`naive`) variance is invalid. Only the robust variance
is reported.

## Relation to [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)

Take a single binary subject-level covariate, Breslow ties and
`timefix = FALSE`. Then the weighted Cox score at `beta = 0` is exactly
`n * G`, where `G` is the
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
statistic with `rho = 0`; the sign depends on which group is coded 1.
The subject-aggregated score residuals equal the
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
`psi` contributions. The robust score test of `coxph`
(`robust_score_test`) therefore equals the
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
chi-square exactly. The only differences arise from:

- tie handling: `timefix = TRUE`, the `survival` default, merges
  floating-point near-ties, while
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
  uses exact equality;

- Efron ties;

- `tau` truncation, which
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
  supports and this function does not. The robust **Wald** test at
  `beta_hat` is a different, asymptotically equivalent statistic.

## Covariates

Covariates may be subject-level, or gap-level but constant within a gap.
A covariate that varies across a subject's used gaps triggers a warning.
The 1/m\* weighting then defines a marginal hazard ratio averaged over
the subject's own covariate path. That is no longer a contrast of two
Wang-Chang curves for fixed covariate profiles. Covariates that vary
within a gap (counting-process `(start, stop]` data) are not supported.

## References

Huang Y, Chen YQ (2003). Marginal regression of gaps between recurrent
events. *Lifetime Data Analysis*, 9, 293-303.
[doi:10.1023/A:1025892922453](https://doi.org/10.1023/A%3A1025892922453)
.

Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent
survival function. *Journal of the American Statistical Association*,
94, 146-153.
[doi:10.1080/01621459.1999.10473831](https://doi.org/10.1080/01621459.1999.10473831)
.

Darlington GA, Dixon SN (2013). Event-weighted proportional hazards
modelling for recurrent gap time data. *Statistics in Medicine*, 32,
124-130. [doi:10.1002/sim.5522](https://doi.org/10.1002/sim.5522) .

Luo X, Huang CY (2011). Analysis of recurrent gap time data using the
weighted risk-set method and the modified within-cluster resampling
method. *Statistics in Medicine*, 30, 301-311.
[doi:10.1002/sim.4074](https://doi.org/10.1002/sim.4074) .

Lin DY, Wei LJ (1989). The robust inference for the Cox proportional
hazards model. *Journal of the American Statistical Association*, 84,
1074-1078.
[doi:10.1080/01621459.1989.10478874](https://doi.org/10.1080/01621459.1989.10478874)
.

Hougaard P (1986). Survival models for heterogeneous populations derived
from stable distributions. *Biometrika*, 73, 387-396.
[doi:10.1093/biomet/73.2.387](https://doi.org/10.1093/biomet/73.2.387) .

## See also

[`wc_ph_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_ph_test.md),
[`wc_cox_check()`](https://johnmuschelli.com/recurSurvTests/reference/wc_cox_check.md),
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md),
[`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md).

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
fit
#> Wang-Chang-weighted marginal Cox model for recurrent gap times
#> Estimand: hazard ratio of the WC-type marginal gap hazard (not conditional/frailty, not calendar time)
#> Subjects: 30   used gaps: 154   events: 154   ties: breslow
#> 
#>   estimate hazard_ratio robust_se     z p.value
#> x   0.5194        1.681    0.2357 2.203 0.02757
#> 
#> Robust score test = 5.166 on 1 df, p = 0.02303
summary(fit)
#> Wang-Chang-weighted marginal Cox model for recurrent gap times
#> Call: wc_coxph(formula = ~x, data = dat)
#> Subjects: 30   used gaps: 154   events: 154   ties: breslow
#> Weights 1/m* per used gap; variance: subject-cluster robust sandwich
#> Estimand: hazard ratio of the WC-type marginal gap hazard; not a conditional (frailty)
#> or calendar-time (Andersen-Gill) effect.
#> 
#>   estimate hazard_ratio robust_se     z p.value hr_lower hr_upper
#> x   0.5194        1.681    0.2357 2.203 0.02757    1.059    2.668
#> (hazard-ratio interval: 95%)
#> 
#> Robust score test = 5.166 on 1 df, p = 0.02303
#> Robust Wald test  = 4.855 on 1 df, p = 0.02757
```
