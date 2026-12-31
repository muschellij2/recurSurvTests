# Changelog

## recurSurvTests 0.1.1

- New
  [`wc_peto_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_peto_test.md):
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
  with `rho = 1` (the recurrent Peto-Prentice analogue) as its default,
  for analyses where subject frailty is plausible.
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
  keeps `rho = 0`. Its documentation explains when each weight is
  preferable.

- Print methods show p-values below 0.001 as `<0.001` and others in
  fixed notation, instead of long decimals or scientific notation.
  Returned objects are unchanged.

## recurSurvTests 0.1.0 (2026-12-18)

### Changed defaults (since 0.0.1; defaults follow the best-calibrated option)

- [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
  and
  [`wc_logrank_k()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank_k.md)
  now default to `inference = "jackknife_df"`: a leave-one-subject-out
  jackknife covariance with an effective-degrees-of-freedom F reference.
  Use `inference = "asymptotic"` for Luo and Huang’s published
  chi-square test and to reproduce results from 0.0.1. Other options are
  `"hc0_df"` and `"permutation"` (studentized subject-label
  permutation).

- Analytic references warn when the smallest group has fewer than 15
  subjects (`options(recurSurvTests.min_arm = )`). Permutation
  references warn above 2000 subjects
  (`options(recurSurvTests.perm_warn_n = )`).

- Effective-df references (`"jackknife_df"`, `"hc0_df"`) warn when
  `nu_hat < 20` and suggest `"permutation"`
  (`options(recurSurvTests.min_nu = )`), based on the subject-count by
  gap-count null grid in `data-raw/wc-logrank-null-grid/`.

- [`wc_curve_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_curve_test.md)
  defaults to `statistic = "cvm"` (Cramer-von Mises with a permutation
  reference): it was the best-calibrated curve statistic when arms
  differ in frailty spread and more powerful than KS for a proportional
  change. Calibration tables from the HPC runs are in the help pages of
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md),
  [`wc_fh_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_fh_test.md),
  [`wc_maxcombo_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_maxcombo_test.md),
  [`wc_rmst_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_rmst_test.md)
  and
  [`wc_curve_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_curve_test.md).

- [`ss_rcif_equal_causes_test()`](https://johnmuschelli.com/recurSurvTests/reference/ss_rcif_equal_causes_test.md)
  gains `variance = c("jackknife", "bootstrap")` and defaults to a
  delete-one-subject jackknife covariance with an F reference
  (`t(n - 1)^2` for two causes), reported as `p.value`. The subject
  bootstrap used before underestimated the variance (size 7.3-8.3% at
  the 5% level in `data-raw/ss-rcif-causes/variance-check.R`; jackknife
  mean 6.2%). Use `variance = "bootstrap"` to reproduce 0.0.1; its
  p-value is still returned as `p.value.bootstrap.wald`.

- Two- and K-group functions
  ([`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md),
  [`wc_logrank_k()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank_k.md),
  [`zhao_rank_test()`](https://johnmuschelli.com/recurSurvTests/reference/zhao_rank_test.md),
  [`wc_fh_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_fh_test.md),
  [`wc_maxcombo_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_maxcombo_test.md),
  [`wc_rmst_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_rmst_test.md),
  [`wc_curve_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_curve_test.md),
  [`wc_interval_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_interval_test.md),
  [`wc_stratified_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_stratified_test.md),
  [`recurrent_surv_contrast_ci()`](https://johnmuschelli.com/recurSurvTests/reference/recurrent_surv_contrast_ci.md))
  take the reference group as the first factor level, or the smallest
  value for a non-factor column, instead of the group of the lowest
  subject id. Two-sided p-values are unchanged; signed scores, z
  statistics and contrasts change sign when the two rules disagree. This
  matches
  [`ss_rcif()`](https://johnmuschelli.com/recurSurvTests/reference/ss_rcif.md)
  and
  [`wc_trend_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_trend_test.md).

### Documentation

- [`?wc_logrank`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
  now states that the `rho = 0` jackknife over-rejects with subject
  frailty at any allocation (7.0-8.1% with frailty SD 1), and that
  permutation is not protected when the groups differ in frailty spread
  or window length. It recommends `rho = 1` when frailty is likely
  (2.4-5.8% in every simulated null).
  [`?wc_logrank_k`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank_k.md)
  gains a calibration section for the omnibus test with more than two
  groups. Defaults are unchanged.
- [`?recurrent_surv_contrast_ci`](https://johnmuschelli.com/recurSurvTests/reference/recurrent_surv_contrast_ci.md),
  [`?recurrent_surv_rmst_ci`](https://johnmuschelli.com/recurSurvTests/reference/recurrent_surv_rmst_ci.md)
  and
  [`?recurrent_surv_quantile_ci`](https://johnmuschelli.com/recurSurvTests/reference/recurrent_surv_quantile_ci.md)
  report simulated coverage of the Wang-Chang intervals (about 92-95% at
  the 95% level) and the low coverage of PSH intervals for the
  Wang-Chang target when gap counts are informative.
  [`?wc_truncate_window`](https://johnmuschelli.com/recurSurvTests/reference/wc_truncate_window.md)
  reports the simulated effect of drift with unequal recording windows
  (98-100% rejection of an identical process; 3.8-7.2% after
  truncation).

### Bug fixes

- [`ss_rcif()`](https://johnmuschelli.com/recurSurvTests/reference/ss_rcif.md)
  orders causes by factor levels, or sorted values, instead of order of
  appearance, so curve columns and the sign of the equal-cause contrasts
  no longer depend on row order.
- `recurrent_surv_contrast_ci(contrast = "log_ratio")` no longer errors
  when more than one time is requested. Its documentation now states the
  group order (first appearance after sorting by `id`; see the returned
  `groups`).

### Data

- `newcastle_bouts` and `newcastle_hypnograms`: sleep bouts and
  30-second hypnograms for 28 adults from the Newcastle polysomnography
  data set (van Hees et al. 2015; Zenodo <doi:10.5281/zenodo.1160410>,
  CC BY 4.0). Built by `data-raw/newcastle/make_newcastle.R`. A draft
  vignette, `vignettes/newcastle-psg.Rmd`, analyses the bouts.

### New functions

- Two-group comparison tests (permutation reference by default):
  [`wc_fh_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_fh_test.md),
  [`wc_maxcombo_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_maxcombo_test.md),
  [`wc_rmst_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_rmst_test.md),
  [`wc_curve_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_curve_test.md),
  [`wc_interval_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_interval_test.md),
  [`wc_stratified_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_stratified_test.md),
  [`wc_trend_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_trend_test.md),
  and the equivalence test
  [`wc_tost()`](https://johnmuschelli.com/recurSurvTests/reference/wc_tost.md).

- Assumption diagnostics:
  [`gap_order_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_order_test.md),
  [`gap_serial_association()`](https://johnmuschelli.com/recurSurvTests/reference/gap_serial_association.md),
  [`gap_drift_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_drift_test.md),
  [`wc_psh_contrast_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_psh_contrast_test.md),
  [`gap_frailty_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_frailty_test.md)
  (renewal-null simulation test for between-subject heterogeneity), the
  summary
  [`wc_diagnostics()`](https://johnmuschelli.com/recurSurvTests/reference/wc_diagnostics.md),
  and
  [`wc_truncate_window()`](https://johnmuschelli.com/recurSurvTests/reference/wc_truncate_window.md)
  (not applied by default) to restrict every subject to a common
  recording window.

- Regression:
  [`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md)
  (Cox model with 1/m\* weights and a robust variance; its robust score
  test equals `wc_logrank(inference = "asymptotic")`),
  [`wc_ph_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_ph_test.md)
  for proportional hazards (the pseudo-score process test of Huang, Luo
  and Follmann 2011, or a weighted Grambsch-Therneau test),
  [`wc_cox_check()`](https://johnmuschelli.com/recurSurvTests/reference/wc_cox_check.md)
  for functional-form, link-function and global checks with the averaged
  residuals of Huang, Luo and Follmann (2011), optionally standardized
  as in Choi et al. (2024), and
  [`wc_quantreg()`](https://johnmuschelli.com/recurSurvTests/reference/wc_quantreg.md)
  (Peng-Huang censored quantile regression with 1/m\* weights and a
  subject bootstrap; needs `quantreg`).

- [`wc_aft()`](https://johnmuschelli.com/recurSurvTests/reference/wc_aft.md)
  fits a Wang-Chang-weighted (1/m\*) Gehan rank accelerated failure time
  model for gap times, with subject-weighted bootstrap standard errors.
  [`wc_aft_check()`](https://johnmuschelli.com/recurSurvTests/reference/wc_aft_check.md)
  gives the averaged-residual functional-form, link and global checks of
  that model (Huang, Luo and Follmann 2011, Section 6; Choi et
  al. 2024), calibrated by refits with random subject weights.

- [`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md)
  and
  [`wc_aft()`](https://johnmuschelli.com/recurSurvTests/reference/wc_aft.md)
  gain `gaps = "first"`, which fits the same model to each subject’s
  first gap only, so the model checks can be compared between all gaps
  and first gaps (Huang, Luo and Follmann 2011).

- [`wc_first_gap_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_first_gap_test.md)
  tests whether the all-gap (1/m\*-weighted) and first-gap coefficients
  of
  [`wc_coxph()`](https://johnmuschelli.com/recurSurvTests/reference/wc_coxph.md)
  or
  [`wc_aft()`](https://johnmuschelli.com/recurSurvTests/reference/wc_aft.md)
  agree, which they do when each subject’s gaps are exchangeable. The
  covariance of the difference comes from refitting both models on the
  same subjects: a delete-one-subject jackknife with an F reference
  (default) or Exp(1) multiplier refits with a chi-square reference.

### Internal

- The delete-one-subject jackknife of
  [`wc_fh_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_fh_test.md),
  [`wc_maxcombo_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_maxcombo_test.md),
  [`wc_stratified_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_stratified_test.md)
  and
  [`wc_trend_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_trend_test.md)
  is computed from column sums instead of refitting on every subset:
  identical results (to 1e-12), about 20 times faster at 300 subjects.

- [`ss_rcif()`](https://johnmuschelli.com/recurSurvTests/reference/ss_rcif.md)
  computes its weighted risk and cause increments with sorted cumulative
  sums instead of a loop over subjects and event times (results agree to
  1e-12; about 25 times faster), which makes
  [`ss_rcif_equal_causes_test()`](https://johnmuschelli.com/recurSurvTests/reference/ss_rcif_equal_causes_test.md)
  about 10 times faster.

- [`wc_curve_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_curve_test.md)
  and
  [`wc_rmst_test()`](https://johnmuschelli.com/recurSurvTests/reference/wc_rmst_test.md)
  permutation loops are about 25% faster (column variances without
  [`apply()`](https://rdrr.io/r/base/apply.html), no row-replicated
  matrices); results unchanged.

- Sort-based weighted-risk-set engine (about 90 times faster on
  PSG-sized data) and a faster subject bootstrap that keeps the same
  draws for a given seed.

- `survival` moved from Suggests to Imports; `mvtnorm` and `quantreg`
  added to Suggests.

## recurSurvTests 0.0.1

- Added an explicit related-software scope audit. The documentation now
  identifies the overlap of
  [`wc_surv()`](https://johnmuschelli.com/recurSurvTests/reference/wc_surv.md)
  and
  [`psh_surv()`](https://johnmuschelli.com/recurSurvTests/reference/psh_surv.md)
  with `newTestSurvRec` and distinguishes the calendar-time
  mean-function methods in `reda` and `mets` from this package’s
  gap-time and recurrent-CIF targets.
- Corrected the paper-scenario log-logistic gap generator to match Zhao
  Table 1 (scale exp(4), inverse-survival exponent 1 before the square
  root). Earlier log-logistic simulation results must be regenerated.
  Other baseline distributions and the PSG generator are unchanged.
  Array subset submissions now retain the original 120-task partition,
  and outputs identify the corrected generator for validation reporting.
- Initial CRAN submission.
- added a number of methods and compared those methods to
  `newTestSurvRec` and `survrec`.
