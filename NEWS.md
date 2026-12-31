# recurSurvTests 0.1.1

* New `wc_peto_test()`: `wc_logrank()` with `rho = 1` (the recurrent
  Peto-Prentice analogue) as its default, for analyses where subject frailty
  is plausible. `wc_logrank()` keeps `rho = 0`. Its documentation explains
  when each weight is preferable.

* Print methods show p-values below 0.001 as `<0.001` and others in fixed
  notation, instead of long decimals or scientific notation. Returned
  objects are unchanged.

# recurSurvTests 0.1.0 (2026-12-18)

## Changed defaults (since 0.0.1; defaults follow the best-calibrated option)

* `wc_logrank()` and `wc_logrank_k()` now default to
  `inference = "jackknife_df"`: a leave-one-subject-out jackknife covariance
  with an effective-degrees-of-freedom F reference. Use
  `inference = "asymptotic"` for Luo and Huang's published chi-square test and
  to reproduce results from 0.0.1. Other options are `"hc0_df"` and
  `"permutation"` (studentized subject-label permutation).
* Analytic references warn when the smallest group has fewer than 15 subjects
  (`options(recurSurvTests.min_arm = )`). Permutation references warn above
  2000 subjects (`options(recurSurvTests.perm_warn_n = )`).
* Effective-df references (`"jackknife_df"`, `"hc0_df"`) warn when
  `nu_hat < 20` and suggest `"permutation"` (`options(recurSurvTests.min_nu = )`),
  based on the subject-count by gap-count null grid in
  `data-raw/wc-logrank-null-grid/`.

* `wc_curve_test()` defaults to `statistic = "cvm"` (Cramer-von Mises with a
  permutation reference): it was the best-calibrated curve statistic when
  arms differ in frailty spread and more powerful than KS for a
  proportional change. Calibration tables from the HPC runs are in the help
  pages of `wc_logrank()`, `wc_fh_test()`, `wc_maxcombo_test()`,
  `wc_rmst_test()` and `wc_curve_test()`.
* `ss_rcif_equal_causes_test()` gains `variance = c("jackknife", "bootstrap")`
  and defaults to a delete-one-subject jackknife covariance with an F
  reference (`t(n - 1)^2` for two causes), reported as `p.value`. The subject
  bootstrap used before underestimated the variance (size 7.3-8.3% at the 5%
  level in `data-raw/ss-rcif-causes/variance-check.R`; jackknife mean 6.2%).
  Use `variance = "bootstrap"` to reproduce 0.0.1; its p-value is still
  returned as `p.value.bootstrap.wald`.

* Two- and K-group functions (`wc_logrank()`, `wc_logrank_k()`,
  `zhao_rank_test()`, `wc_fh_test()`, `wc_maxcombo_test()`, `wc_rmst_test()`,
  `wc_curve_test()`, `wc_interval_test()`, `wc_stratified_test()`,
  `recurrent_surv_contrast_ci()`) take the reference group as the first
  factor level, or the smallest value for a non-factor column, instead of
  the group of the lowest subject id. Two-sided p-values are unchanged;
  signed scores, z statistics and contrasts change sign when the two rules
  disagree. This matches `ss_rcif()` and `wc_trend_test()`.

## Documentation

* `?wc_logrank` now states that the `rho = 0` jackknife over-rejects with
  subject frailty at any allocation (7.0-8.1% with frailty SD 1), and that
  permutation is not protected when the groups differ in frailty spread or
  window length. It recommends `rho = 1` when frailty is likely (2.4-5.8% in
  every simulated null). `?wc_logrank_k` gains a calibration section for the
  omnibus test with more than two groups. Defaults are unchanged.
* `?recurrent_surv_contrast_ci`, `?recurrent_surv_rmst_ci` and
  `?recurrent_surv_quantile_ci` report simulated coverage of the Wang-Chang
  intervals (about 92-95% at the 95% level) and the low coverage of PSH
  intervals for the Wang-Chang target when gap counts are informative.
  `?wc_truncate_window` reports the simulated effect of drift with unequal
  recording windows (98-100% rejection of an identical process; 3.8-7.2%
  after truncation).

## Bug fixes

* `ss_rcif()` orders causes by factor levels, or sorted values, instead of
  order of appearance, so curve columns and the sign of the equal-cause
  contrasts no longer depend on row order.
* `recurrent_surv_contrast_ci(contrast = "log_ratio")` no longer errors when
  more than one time is requested. Its documentation now states the group
  order (first appearance after sorting by `id`; see the returned `groups`).

## Data

* `newcastle_bouts` and `newcastle_hypnograms`: sleep bouts and 30-second
  hypnograms for 28 adults from the Newcastle polysomnography data set
  (van Hees et al. 2015; Zenodo doi:10.5281/zenodo.1160410, CC BY 4.0).
  Built by `data-raw/newcastle/make_newcastle.R`. A draft vignette,
  `vignettes/newcastle-psg.Rmd`, analyses the bouts.

## New functions

* Two-group comparison tests (permutation reference by default):
  `wc_fh_test()`, `wc_maxcombo_test()`, `wc_rmst_test()`, `wc_curve_test()`,
  `wc_interval_test()`, `wc_stratified_test()`, `wc_trend_test()`, and the
  equivalence test `wc_tost()`.
* Assumption diagnostics: `gap_order_test()`, `gap_serial_association()`,
  `gap_drift_test()`, `wc_psh_contrast_test()`, `gap_frailty_test()`
  (renewal-null simulation test for between-subject heterogeneity), the
  summary `wc_diagnostics()`, and `wc_truncate_window()` (not applied by
  default) to restrict every subject to a common recording window.
* Regression: `wc_coxph()` (Cox model with 1/m* weights and a robust variance;
  its robust score test equals `wc_logrank(inference = "asymptotic")`),
  `wc_ph_test()` for proportional hazards (the pseudo-score process test of
  Huang, Luo and Follmann 2011, or a weighted Grambsch-Therneau test),
  `wc_cox_check()` for functional-form, link-function and global checks with
  the averaged residuals of Huang, Luo and Follmann (2011), optionally
  standardized as in Choi et al. (2024), and `wc_quantreg()`
  (Peng-Huang censored quantile regression with 1/m* weights and a subject
  bootstrap; needs `quantreg`).

* `wc_aft()` fits a Wang-Chang-weighted (1/m*) Gehan rank accelerated
  failure time model for gap times, with subject-weighted bootstrap standard
  errors. `wc_aft_check()` gives the averaged-residual functional-form, link
  and global checks of that model (Huang, Luo and Follmann 2011, Section 6;
  Choi et al. 2024), calibrated by refits with random subject weights.
* `wc_coxph()` and `wc_aft()` gain `gaps = "first"`, which fits the same
  model to each subject's first gap only, so the model checks can be compared
  between all gaps and first gaps (Huang, Luo and Follmann 2011).
* `wc_first_gap_test()` tests whether the all-gap (1/m*-weighted) and
  first-gap coefficients of `wc_coxph()` or `wc_aft()` agree, which they do
  when each subject's gaps are exchangeable. The covariance of the
  difference comes from refitting both models on the same subjects: a
  delete-one-subject jackknife with an F reference (default) or Exp(1)
  multiplier refits with a chi-square reference.

## Internal

* The delete-one-subject jackknife of `wc_fh_test()`, `wc_maxcombo_test()`,
  `wc_stratified_test()` and `wc_trend_test()` is computed from column sums
  instead of refitting on every subset: identical results (to 1e-12), about
  20 times faster at 300 subjects.

* `ss_rcif()` computes its weighted risk and cause increments with sorted
  cumulative sums instead of a loop over subjects and event times (results
  agree to 1e-12; about 25 times faster), which makes
  `ss_rcif_equal_causes_test()` about 10 times faster.
* `wc_curve_test()` and `wc_rmst_test()` permutation loops are about 25%
  faster (column variances without `apply()`, no row-replicated matrices);
  results unchanged.
* Sort-based weighted-risk-set engine (about 90 times faster on PSG-sized
  data) and a faster subject bootstrap that keeps the same draws for a given
  seed.
* `survival` moved from Suggests to Imports; `mvtnorm` and `quantreg` added to
  Suggests.

# recurSurvTests 0.0.1

* Added an explicit related-software scope audit. The documentation now
  identifies the overlap of `wc_surv()` and `psh_surv()` with `newTestSurvRec`
  and distinguishes the calendar-time mean-function methods in `reda` and
  `mets` from this package's gap-time and recurrent-CIF targets.
* Corrected the paper-scenario log-logistic gap generator to match Zhao
  Table 1 (scale exp(4), inverse-survival exponent 1 before the square root).
  Earlier log-logistic simulation results must be regenerated. Other baseline
  distributions and the PSG generator are unchanged. Array subset submissions
  now retain the original 120-task partition, and outputs identify the corrected
  generator for validation reporting.
* Initial CRAN submission.
* added a number of methods and compared those methods to `newTestSurvRec` and `survrec`.
