# Review of the papers in `pubs/` (2026-12-17)

`pubs/` is gitignored. These notes record which papers bear on the package,
what we took from them, and what remains open. Earlier papers in the folder
(Wang and Chang 1999, Huang and Chen 2003, Luo, Huang and Wang 2013,
Commenges and Andersen 1995, and Zhao et al. 2020) are already
implemented and cited.

## Directly relevant: model checks for the gap-time Cox model

### Huang, Luo and Follmann (2011), *Biostatistics* 12:535-547 (`kxq071.pdf`)

- They check the Huang-Chen (2003) model, the same 1/m* estimator as
  `wc_coxph()`.
- They build on an "averaged martingale-like" residual
  M_i*(t) = N_i*(t) - int exp(Z_i'b) R_i*(u) dLambda_0*(u), and the family
  W*(t, z) = n^-1 sum_i f(Z_i) I(Z_i <= z) M_i*(t), with Gaussian subject
  multipliers.
- **PH check** (f = Z, z = infinity, the standardized pseudo-score process):
  this is what `wc_ph_test(method = "score_process")` already computed.
  - The documentation now credits them.
  - Our global statistic is the maximum over covariates; theirs is the
    supremum of the summed standardized processes. They are identical for
    one covariate.
- **Functional form** (f = 1, t = tau, the partial-mean process), plus the
  **link** and **global** checks sketched in their discussion: implemented
  as `wc_cox_check()`.
- **Simulations:** their Tables 1 and 2 are replicated in
  `data-raw/wc-cox-check-hlf/`; the results are in
  `docs/small-sample-correction.md`.
- **Data application:** the Danish Psychiatric Central Register data are
  not public, so it is not replicated.
- **Not implemented:**
  - The AFT version of the averaged residual (their Section 6). It could
    check a WC-weighted AFT or quantile model.
  - Their advice to compare with a Lin-Wei-Ying check on first gaps, which
    detects a violation of conditional i.i.d. gaps. Users can do this now by
    fitting `wc_coxph()` to first gaps, as in the simulation script. A helper
    would be a small addition.

### Choi, Bae, Yan and Kang (2024), *Statistics and Computing* 34:117 (`s11222-024-10431-7.pdf`)

- They build omnibus, link and functional-form checks for semiparametric AFT
  models from the same multiparameter process (CRAN package `afttest`).
- Their key finding is that **standardized** supremum statistics (W divided
  by its pointwise SD) are much more powerful than unstandardized ones, which
  can be very conservative. One example gives 0.233 against 0.022.
- Implemented as `wc_cox_check(standardize = TRUE)` and included in the
  replication.

### Lee, Ning and Shen (2019), *Lifetime Data Analysis* 25:79-96 (`s10985-018-9422-y.pdf`)

- PH model diagnostics (functional form and PH) for length-biased data,
  using the same multiparameter-process framework.
- **Simulation alternatives:** indicator, quadratic, square-root, log and
  exponential functional forms, which overlap with Huang, Luo and Follmann's.
  Their PH alternatives include g(t, Z) = Z1 - I(t > 0.7) Z2, with two
  covariates of which only one is time-varying. The Huang, Luo and Follmann
  designs have one covariate, so that case is new to us.
- **Their observations:**
  - mild over-rejection at n = 200 (6.3-6.6%);
  - f(Z) = Z^2 in place of Z changes power little.
- **Possible extension:** the terminal censored gap in recurrent data is
  length-biased. Their weighting could in principle let the terminal gap
  contribute instead of being dropped. This is open.

### Hammuda (2018), PhD dissertation, Missouri S&T (`Cox-type model validation with recurrent event data.pdf`)

- A Cox-type intensity model in calendar time with an effective-age
  process (Pena-Hollander), with Kolmogorov-Smirnov checks of the link
  function and functional form based on martingale residuals.
- This is a different estimand (a calendar-time intensity), so it is a
  complement, not a competitor. Hammuda notes that Huang, Luo and Follmann's
  model "does not account for time elapsed".
- **Taken:** a logit-link alternative (model `t1g` in the replication) to
  test the link check, which Huang, Luo and Follmann did not simulate.

## Tangential

- **Louzada, Macera and Cancho (2017), *SMMR* 26:2000-2010:** a parametric
  (Weibull) gap-time model with a zero-recurrence (cure) fraction.
  - **Scenario idea:** the size and power of `wc_logrank()` and
    `wc_coxph()` when a fraction of subjects never recur. Those subjects
    contribute one censored gap with weight 1, so the WC marginal survival is
    improper. Unequal cure fractions across arms are a realistic alternative.
    This is not yet simulated.
- **Strzalkowska-Kominiak, Molanes-Lopez and Leton (2024), *SORT* 48:183-208:**
  a kernel (Beran-type) estimate of the covariate-conditional bivariate
  distribution of two consecutive gap times. It is out of scope, but bears on
  serial-dependence diagnostics (`wc_diagnostics()`).
- **Odhiambo, Odhiambo and Omolo (2017), *IJSMR* 6:104-113:** a Neyman
  smooth test for a parametric baseline hazard of time to first event under
  BBS minimal repair. It is out of scope.
- **Ji (2014), PhD dissertation, Maryland:** threshold regression, with
  supremum checks based on martingale and censoring-consistent residuals.
  Censoring-consistent residuals are an alternative residual. It is out of
  scope.
