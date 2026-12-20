# Context from the September 2026 ChatGPT analysis

This file is a durable handoff for future Codex sessions. It summarizes the
technical conclusions from the source conversation so the repository does not
depend on access to a ChatGPT chat URL.

## Original questions

The project began by asking whether the recurrent cumulative-incidence methods in
Sivadasan/Sankaran had public implementations, whether recurrent survival-curve
tests existed in R or Python, and which methods were true analogues of the
ordinary log-rank test. A later supplement for Zhao et al. (2020) was provided.

## Main statistical conclusions

There are at least three different targets that should not be conflated:

1. **Marginal recurrent gap-time survival.** Wang-Chang estimates the marginal
   survival distribution of recurrent gap times while accounting for informative
   numbers of events. Luo & Huang (2011) give a weighted-risk-set formulation
   that is algebraically Wang-Chang-equivalent and a rank statistic `G_rho*`.
   At `rho = 0`, this is explicitly a recurrent gap-time log-rank analogue.
2. **Mean cumulative recurrent-event burden over calendar time.** Functions such
   as `mets::test_logrankRecurrent()` and methods around mean cumulative
   functions target event accumulation, not the Wang-Chang gap-time survival
   curve. They can be called logrank-type in their own estimand but answer a
   different scientific question.
3. **Cause-specific recurrent cumulative incidence.** Sivadasan/Sankaran define
   RCIFs for recurrent competing-risk gap times. Their METRON test compares
   cause-specific RCIFs to equality (`F_l(t) = F(t)/k` under the formulation
   used here). It is better viewed as a weighted CIF contrast/Wald-type test than
   as a literal log-rank analogue.

## Zhao et al. (2020)

Zhao Q, Zhang B, LaValley MP, Massaro JM, Lunetta KL, Chang M. *Extended Rank
Tests for Analyzing Recurrent Event Data*. Statistics in Biopharmaceutical
Research 12(1):90-98. DOI: 10.1080/19466315.2019.1601596.

The paper's abstract states that it extends three commonly used rank tests to
compare Wang-Chang KM-like survival estimates and handles intra-subject
correlation with a robust variance estimator.

The supplement supplied in the source conversation (`usbr_a_1601596_sm0914.docx`)
contains simulation details, maximum event-count summaries, and comparisons of
subject-level residual distributions. It does **not** provide R/SAS/Python code.
It also does not contain the complete main-paper test formulas. Therefore this
package originally did not claim to contain the exact Zhao test. A later local
copy of the full paper enabled the separate `zhao_rank_test()` implementation;
its Equation 6 group-risk residual and a pooled-risk sensitivity residual must
remain explicitly distinguished and checked by simulation.

The supplement's useful qualitative result is that the authors' new residual
construction is much less heavy-tailed than the Jung-Jeong alternative under
extreme within-subject heterogeneity. This supports reproducing the exact
subject-level score/variance construction if the full paper becomes available.

## Current implementations

### `wc_surv()`
Reference Wang-Chang / weighted-risk-set marginal recurrent gap-time survival
estimator.

### `wc_logrank()`
Luo-Huang `G_rho*` two-sample recurrent gap-time rank test. `rho = 0` is the
main log-rank analogue; `rho = 1` is the Peto-Prentice analogue.

### `ss_rcif()`
Reference recurrent cumulative-incidence estimator based on the
Sivadasan/Sankaran papers.

A known caveat is the printed 2023 Equation 15. Literal use of a cause-specific
`m_il` denominator can make cause-specific event increments fail to sum to the
pooled process. The package therefore defaults to `cause_weighting = "shared"`
and provides `"literal_eq15"` as a sensitivity/reproduction option.

### `ss_rcif_equal_causes_test()`
Subject-level Wald reconstruction of the equal-cause RCIF test. Since
2026-12-20 the covariance defaults to a delete-one-subject jackknife with an
F(r, n - r) reference (`variance = "jackknife"`); the subject bootstrap
(`variance = "bootstrap"`) underestimated the variance by about 20% and gave
7-9% size at 5% (`data-raw/ss-rcif-causes/`). With unit weights and
`tau = Inf` the contrast compares the curves at the last event time, so it has
little power when cause curves cross; choose `tau` in advance. This should be
described as a reconstruction unless validated directly against author code or
published numerical examples.

## Existing software discussed

- `newTestSurvRec` includes recurrent rank tests and separately has a Wang-Chang
  estimator, but inspection during the source analysis indicated its `LRrec`
  pathway used a Pena-Strawderman-Hollander estimator rather than Wang-Chang.
- archived `survrec` included a Wang-Chang estimator and quantile bootstrap
  comparisons, not the same global curve test.
- `mets` and `reda` include tests for mean cumulative recurrent-event functions,
  which are useful but target a different estimand.

## Recommended next development steps

The pooled-risk Zhao published-table validation is complete for all 120 cells;
the current report is generated by `Rscript data-raw/zhao-2020-validation-report.R`
and lives at
[`docs/zhao-validation/report.md`](zhao-validation/report.md). It reports 38
of 120 cells compatible with the published values under its stated Monte Carlo
screen, while all 72 power cells are discrepant. Of the 36 Table 2 cells, 30
are compatible with the transcribed values, but 13 of 36 differ from nominal
one-sided alpha 0.025 after Holm adjustment. The log-logistic generator has
been corrected to `exp(4) * (U^(-1) - 1)^0.5`; all current cells are tagged
with the corrected generator version. Table 2 retains an unconfirmed scale
interpretation (printed values divided by 1000).

The current Zhao run uses `pooled_risk`; it does not settle the variance
convention printed in Equation 6. The simulation driver now supports a separate
`zhao_eq6` output directory so all 120 cells can be rerun on the same
deterministic task seeds without overwriting pooled-risk results. No Equation 6
full-table results have been generated yet. Exact reproduction also remains
limited by the paper's use of `survsim::rec.ev.surv()` and incompletely
specified censoring details; Table 3 agreement cannot be assumed from size
calibration alone.

The PSG-shaped K-group null study has 20,000 replicates from 20 task files.
`wc_logrank_k()` rejects 6.775% at nominal 0.05 (exact 95% interval
6.43%--7.13%); the fixed ordered alternative has power 88.2%. The task-level
output reports are combined by
`Rscript data-raw/wc-logrank-k-validation-aggregate.R`. The observed size
distortion is not resolved by more replicates. The documented K-group test is
a package extension using an asymptotic chi-square Wald reference and needs
null calibration study across larger N and balanced allocation before being
recommended inferentially.

A new two-group Luo--Huang power grid is specified under
`data-raw/wc-logrank-power/`: 25, 50, 100, or 200 subjects per arm; two gap
distributions; two heterogeneity ranges; and five treatment log-time shifts.
Its array simulation has not yet been run. It is an application-specific
power study, not a substitute for reproducing Luo--Huang's published
benchmarks.

1. Run the full Zhao array with `ZHAO_VARIANCE_METHOD=zhao_eq6`, generate its
   separate report, and compare it cellwise with the completed pooled-risk
   report using `data-raw/zhao-variance-comparison.R`. Obtain author code or a
   numerical benchmark if neither convention reproduces Tables 1--3.
2. Run the K-group null diagnostic under
   `data-raw/wc-logrank-k-diagnostics/` to distinguish finite-sample Wald
   calibration from a persistent score/covariance problem.
3. Run the two-group power array under `data-raw/wc-logrank-power/` and report
   size and power with Monte Carlo intervals.
4. Compare the resulting methods to marginal and frailty Cox models on the
   intended sleep-bout datasets.
