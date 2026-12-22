# Validation gaps and plan (2026-12-21)

Audit of what is validated, what is running, and what is left. Every
exported inference function now has a simulation script; the open items
are runs to finish, write-ups, and a few decisions.

## 1. Status by area

| Area | Script | State |
|---|---|---|
| `wc_first_gap_test()` size/power | `data-raw/wc-first-gap-test/` | Running locally (18 cells) |
| Coverage: contrast, RMST, quantile CIs | `data-raw/ci-coverage-extra/` | Ready for JHPCE (`simulate.sbatch`, 12 tasks) |
| Stratified, trend, TOST, interval tests | `data-raw/other-tests-validation/` | Ready for JHPCE (`simulate.sbatch`, 66 tasks) |
| Non-exchangeable nulls (frailty spread, window ratio, imbalance) | `data-raw/calibration-open-issues/` part 1 | Ready for JHPCE (23 tasks) |
| 30-s epoch ties | same, part 2 | Ready for JHPCE (16 tasks) |
| Power of jackknife vs HC0 vs asymptotic vs permutation | same, part 3 | Queued locally |
| Drift x window, alternating renewal, multi-night | `data-raw/dense-structures/` | Ready for JHPCE (28 tasks) |
| Heavy-tailed bouts, terminal events | same | Queued locally |
| Balanced 14 vs 14 over-rejection | `data-raw/df-correction-14v14/` | Done: explained (score-variance dependence); CR2 rejected; advice in `?wc_logrank` |
| Public data vs published results and software | `data-raw/benchmark-datasets/` | Done: bladder1 reproduces Huang & Chen (2003) Table 2; curves and tests match survrec, newTestSurvRec, survival |
| Unit-test coverage | `tests/testthat/test-edge-cases.R` | Done: 91.1% -> 94.4% |

## 2. Remaining gaps

**Needs input from the user**

1. **Sisuma & Sankaran (2022, METRON) paper.** `ss_rcif_equal_causes_test()`
   is a reconstruction of their test. The manuscript says "direct numerical
   validation against author code is still needed". Author code is not
   available. Reproducing the paper's own simulation table and data example
   is the feasible substitute. **In progress 2026-12-22:** the PDF is in
   `pubs/`; the data example (Table 2) uses non-public warranty data, so
   only Table 1 can be reproduced (`data-raw/metron-table1/`, notes in its
   `NOTES.md`; local null cell and JHPCE array).
2. **Group order. Done 2026-12-21:** every two- and K-group function now
   uses factor levels (or sorted values); NEWS lists it under changed
   defaults.
3. **Zhao Equation 6.** Blocked on the authors
   (`docs/zhao-author-clarification-email.md`). Keep it labelled as a
   package reading of the printed formula.

**Code improvements (no new simulation needed)**

4. **k-group jackknife speed. Done 2026-12-21** (`.wcc_core_jackknife()`,
   exact, about 20x faster). Previously `.wcc_kgroup()` (`R/wc_compare.R`) refitted
   `.wcc_core` once per deleted subject: 14 s at 300 subjects and 31 s at
   400, against 0.4 s for `wc_logrank(inference = "jackknife_df")`. The
   influence-function form used by `wc_logrank()` should carry over. This
   matters for users of `wc_stratified_test()` and `wc_trend_test()` and
   for the JHPCE run time.
5. **Permutation speed** for `wc_curve_test()` / `wc_rmst_test()`: an R
   restructure for 2-3x, or Rcpp for 10-30x.

**Cheap follow-ups (minutes)**

6. Shrinking the at-risk fraction toward n1/n inside the variance only
   (the untested idea in `data-raw/df-correction-14v14/NOTES.md`). Run the
   prototype's cells, including the unequal-spread cells. Add only if it
   holds 4.5-5.5% everywhere.

**Out of scope for this paper (Discussion: future work)**

7. NSRR/SHHS hypnograms (data-use agreement), state-specific RCIF (roadmap
   5b), discrete-time hazard (5c), distributional / Frechet tests (5e),
   terminal-event-robust WC (research direction 8). Event-weighted
   alternatives such as Darlington et al. (2012, `pubs/`) are a different
   estimand. Mention them in one sentence; do not benchmark them.

## 3. Write-ups when results arrive

For each finished run:

- add a section to `docs/small-sample-correction.md`;
- add claims to `data-raw/trace-manuscript-numbers.R`;
- add a Codex item.

The manuscript sentence "other observation-window designs remain to be
mapped" should be replaced once the window-ratio (calibration part 1) and
drift x window results are in.

## 4. Order

1. Submit the five JHPCE jobs (commands in each `.sbatch` header).
2. Write up `wc_first_gap_test` (tonight) and the local queue (calibration
   part 3, heavy tails, terminal; done around 22:30).
3. Item 4 (k-group jackknife speed), then item 6.
4. Items 1 and 2 after the user decides.
5. JHPCE write-ups as jobs finish; Codex items for the paper.
6. CRAN: fold in the win-builder results, then submit.
