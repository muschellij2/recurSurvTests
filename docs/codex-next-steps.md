# Next steps for Codex: manuscript TODOs (2026-12-16; updated 2026-12-21)

The manuscript (`vignettes/jss-manuscript.qmd`) has five
`<!-- TODO(roadmap ...) -->` markers, and some new results are not written
up yet. This file:

- sorts that work into what Codex can do now, what is blocked and on whom,
  and what should leave this paper;
- ends with a prompt that can be pasted into Codex.

## Changes made outside Codex (read first; 2026-12-16/17)

Claude made these changes after or alongside Codex's sessions. They are
committed on `manuscript-revamp` (commits 80a3a20 to c4a548f). Do not undo
them, and do not reintroduce the wording they replaced.

- 2026-12-22: Claude reviewed and committed Codex's items N, O, P and Q.
  Claude added a METRON Table 1 paragraph at the end of "Recurrent
  cause-specific incidence" (Simulation section): size reproduces, power
  does not, because the printed design is far more informative than the
  paper's power implies (`data-raw/metron-table1/NOTES.md`). The software
  sentence on `ss_rcif_equal_causes_test()` now points to that paragraph
  instead of saying author-code validation is still needed. Its numbers are
  in the trace script under "METRON Table 1 reproduction". Keep both.
- 2026-12-22 (later): Claude reviewed and committed Codex's item R. Claude
  rewrote the end of the METRON paragraph: the paper's Equation 3.1 hazard
  form and literal Equation 2.13 estimator were also simulated; size
  reproduces under every reading, power under none
  (`data-raw/metron-table1/NOTES.md`). Work is now on `main`;
  `manuscript-revamp` is no longer used.
- 2026-12-23: Claude converted the manuscript to the JSS format
  (`quarto-journals/jss` extension in `vignettes/_extensions/`, format
  `jss-pdf`). The abstract, keywords and author address are now in the YAML
  header; there is no `## Abstract` section. Package names use
  `[pkg]{.pkg}` and the language `[R]{.proglang}`; use the same markup for
  any new package name. Table 6 (`tbl-null-grid`) is raw LaTeX in the PDF
  so it does not split across pages. Render the PDF with
  `quarto render vignettes/jss-manuscript.qmd --to jss-pdf`; the JSS class
  needs `orcidlink.sty` (installed locally in TEXMFHOME; TeX Live 2020 lacks it).
- 2026-12-23 (later): the PDF engine is now pdfLaTeX (JSS requires it).
  Claude added `replication/` (JSS replication materials): `replication.R`
  is GENERATED from the manuscript by `replication/make-replication-script.R`
  (rerun it after changing manuscript code; do not edit `replication.R`);
  `simulations-quick.R`, `run-simulations.sh`, `build-archive.sh` and
  `README.md`. Computational details now names those scripts. A new
  results file used by the manuscript needs a row in the README's study
  table and an entry in `run-simulations.sh`.
- 2026-12-23 (pre-submission review): Claude applied every finding in
  `docs/jss-review-codex.md`. Tables 5 and 6 are raw-LaTeX floats
  (`linesep = ""`) so neither splits; PDF chunks use `R> ` prompts with no
  `##` prefix and width 76 (keep code lines ≤ 77 characters); `rcore`,
  `reda` and `mets` added to `references.bib`; wording softened (B1–B3, E1,
  E3); `wc_truncate_window(data, window = "common")`; the supplement's
  render-inputs table is now "Replication inputs and further validation";
  the trace checks the Newcastle description (now 476 claims) and no longer
  claims to cover table cells; `simulations-quick.R` z uses the nested-subset
  SE sqrt(p(1 − p)(1/n − 1/N)).
- 2026-12-24 (referee-style revision): title is now "Estimation and
  Inference for Recurrent Gap Times in R". New Table 1 (functions) and
  Table 8 (recommendations), so later tables shift by one (README and
  quick script renumbered). Moved to the supplement's "Extended simulation
  results": the Sisuma–Sankaran rerun, the Huang et al. (2011) rerun, the
  AFT-check, two-covariate PH and first-gap studies, and the other
  comparison tests; the main text keeps short summaries. The trace reads
  the supplement too (lines reported as S<n>; 480 claims). Newcastle example
  now uses `rho = 1` (frailty diagnostics reject), with `rho = 0` in the
  text. Print-only lines were removed from visible chunks (values are in the
  prose); setup sets `digits = 4`; no scientific notation in prose. Notation:
  first-gap trend is eta (kappa stays kurtosis); CI coverage uses
  "within-subject correlation", not rho. Discussion gained the
  recommendations table, a light breadth statement and future work.
- 2026-12-30 (review 2, `docs/jss-review-codex-2.md`): with no
  untracked Zhao task files, `manuscript_zhao()` reads the tracked
  `docs/zhao-validation/comparison.csv` (identical to the 120 task files), and
  the supplement stops if fewer than 120 cells are available. Zhao tables in
  the supplement are small-font LaTeX floats (no page splits); the
  replication-inputs table became a list (code paths overflowed). Table 8 is
  pinned (`tbl-pos: H`) after its callout and its rows carry the frailty,
  Cramér–von Mises, exchangeability and equal-cause-tau qualifications. The
  breadth claim now says the studies complement the source papers' designs;
  the window conclusion is limited to "in our decomposition"; related
  software compares estimands with reda/mets and names what the package does
  not do. README says 480 claims and that only p-value display differs from
  CRAN 0.1.0.
- 2026-12-31 (review 3, `docs/jss-review-codex-3.md`): the archive now
  carries `docs/zhao-validation/input-manifest.csv` and `report.md`, and the
  supplement renders from a fresh extraction. Supplement paths sit on their
  own sub-bullet lines; Zhao Tables 3–4 use heterogeneity panel headings in
  place of a column so they fit the text width. Table 8 separates two-group
  (permutation when exchangeable; rho = 1 jackknife under frailty), rho = 0
  default, and K-group (permutation; jackknife over-rejected under frailty)
  advice. Manuscript says the 0.1.1 source accompanies the replication
  materials; README installs it with `R CMD INSTALL .`. K-group test is
  described as this package's extension of Luo–Huang.
- 2026-12-31 (choosing rho): new study `data-raw/two-stage-rho/` (laptop,
  5 cores, 64 min). Gate = `gap_frailty_test()` within each arm, rho = 1 if
  either overdispersion p < 0.05. Null size 3.8%–6.2% (rho = 1 always
  3.2%–6.3%; rho = 0 always 3.7%–8.9%); a pooled gate also held size but
  picks rho = 1 under a group effect. rho = 1 had more power than rho = 0
  under the 1.5-fold lognormal shift, so the gate gained nothing there.
  Manuscript: new paragraph in Sec. 5.3, discussion sentence, Table 8 rows
  (pre-specify rho = 1 when frailty is plausible; rho = 0 users switch if
  the within-arm test rejects), Newcastle rho = 1 described as
  pre-specified with rho = 0 as sensitivity. Trace now 508 claims.
- 2026-12-31 (rho = 1 helper): new `wc_peto_test()` = `wc_logrank()` with
  `rho = 1` default; `wc_logrank()` keeps `rho = 0`. Its docs state when
  rho = 1 loses power (long-gap/tail differences, most crossing designs).
  Table 8 frailty row now conditions rho = 1 on short or typical gap
  differences and points to MaxCombo or rho = 0 with a frailty check for
  long-gap differences. Table 8 moved to the start of the discussion; the
  PDF loads `flafter` (no float before its source position) and sets
  `\floatpagefraction` to 0.8. Newcastle example still calls
  `wc_logrank(rho = 1)` so replication works with 0.1.0.

**Manuscript (`vignettes/jss-manuscript.qmd`), on top of Codex's edits**

- Review fixes to items A–E and G (80a3a20):
  - the engine still stores n × T matrices; do not claim it "avoids dense
    matrices";
  - `wc_coxph()` cites @huang2003;
  - the frailty paragraph describes `gap_frailty_test()` as the leading
    term of the @commenges1995 statistic, with the serial-censoring note;
  - the unweighted quantile-regression SD is 14–30% larger at tau 0.25 and
    0.5 but about 10% smaller at 0.75.
- Items F and K (c4a548f):
  - `tbl-regression` has a `Truth` column;
  - the null-grid caption says the truncation is `tau` at the 90th percentile
    of pooled completed gaps;
  - the null-grid paragraph now has a replication and power-cost sentence
    from `data-raw/wc-logrank-truncation-power/` (below).
- The PDF and TeX were re-rendered; the deleted `figure-html` PNGs were
  restored.
- Pre-submission pass (2026-12-17):
  - abstract rewritten around the calibration results (chi-square
    5.4–7.5%, jackknife 4.8–5.7%, permutation, the unequal-spread failure)
    instead of "motivate calibration work";
  - all rejection rates in the text are percentages (no proportions), with
    Monte Carlo SEs in percentage points;
  - `tbl-psg` is a formatted design × method table (null / longer / shorter);
    `tbl-regression` has short headers and no MC SEs in cells;
  - new subheading "Calibration of the rank tests"; the first subsection is
    now "Renewal diagnostics and regression models";
  - the null-grid replication and truncation recommendation form their own
    paragraph;
  - Computational details name the JHPCE cluster and R versions; a new
    Acknowledgments section credits JHPCE;
  - the drift pilot (`data-raw/exploratory/dense-pilots/tod-check.R`) now
    pins `inference = "asymptotic"` and writes `tod-check-results.csv`; the
    K-group summary `data-raw/wc-logrank-k-validation-results/wc-logrank-k-validation-results.csv`
    is now committed (the rest of that folder stays ignored).
- CRAN preparation: new Title and Description (with DOIs), `LazyData`
  removed, the JSS files under `vignettes/` excluded from the build, and
  `cran-comments.md` added.

**Package code (`R/`)**

- `.inference_nu_check()` (`R/utils.R`) warns when ν̂ < 20 for
  `jackknife_df` and `hc0_df`, option `recurSurvTests.min_nu`; called from
  `wc_logrank()`, `wc_logrank_k()` and the `wc_compare` tests. See
  `AGENTS.md`, "Manuscript and vignette examples".
- Roxygen wording settled from the papers (`docs/citations-audit.md`):
  - `wc_coxph()` is the Huang & Chen (2003) Equation 1 estimator;
  - `gap_frailty_test()` is the leading term of Commenges & Andersen (1995)
    Equation 2, calibrated by simulation;
  - `wc_quantreg()` is the Luo, Huang & Wang (2013) estimator (weighted
    Peng–Huang).

**Simulations and results (`data-raw/`)**

- `data-raw/sim-progress.R`: `sim_lapply()` with progress lines and
  checkpoints, used by every new simulation script. Use it for new ones.
- Weighted Cox / PH checks (run 5): the generator caps each subject at 1,000
  completed gaps (`WC_REG_MAX_GAPS`); results in
  `data-raw/wc-regression-validation/results-2000-{60,120}-999-14-*`.
- Truncated null grid (run 9):
  `data-raw/wc-logrank-null-grid/results-summary-tau90.csv`.
- New: `data-raw/wc-logrank-truncation-power/` (2,000 reps, B = 999). It
  replicates the n = 28/60 null cells and measures the power cost of `tau`
  at the 75th, 90th and 95th percentiles. Key point: q90 leaves 7.0% size
  at 28 subjects with 20 gaps (run 9 gave 5.8%), so do not write that
  truncation "fixes" size at n = 28; write that it reduces it, and that
  permutation is recommended there (ν̂ < 20).
- `data-raw/wc-quantreg-validation/summarise.R`: non-finite fits are `NA`
  and counted in `n_nonfinite`.
- `data-raw/exploratory/working-model-df/`: a prototype alternative df,
  not adopted. Do not describe it as a package option.

**Docs**

- `docs/jackknife-theory.md`: Appendix A (proofs on a finite grid) and the
  run 8/9 checks.
- `docs/small-sample-correction.md`: results of runs 5, 8 and 9 and the
  truncation power run; the source for any new manuscript claim about them.
- `docs/hpc-next-runs.md`: runs 1–9 are all done.

**Model checks and literature (2026-12-17)**

- New exported `wc_cox_check()` (`R/wc_cox_check.R`) covers functional-form,
  link-function and global checks of `wc_coxph()`. It uses the averaged
  residuals of Huang, Luo and Follmann (2011, *Biostatistics*), with
  optional standardization following Choi et al. (2024).
  - `.wc_cox_engine()` now also returns `dM` and `R0`.
  - Tests: `tests/testthat/test-wc-cox-check.R`. They include exact
    agreement with `coxph` weighted martingale residuals and reduction to
    Lin-Wei-Ying on first gaps.
- `wc_ph_test(method = "score_process")` is the Huang, Luo and Follmann
  pseudo-score test. The docs now say so and cite it. Do not describe it as
  new. `wc_coxph()` docs cite Darlington and Dixon (2013), who use the same
  weights.
- The replication of their Tables 1 and 2 is in `data-raw/wc-cox-check-hlf/`;
  results are in `docs/small-sample-correction.md`. Manuscript claims about
  model checks must come from there.
- `docs/pubs-review.md` reviews every paper in `pubs/` (gitignored). It
  lists open extensions: the AFT averaged residual, a first-gap comparison
  helper, use of the terminal gap, and a cure-fraction scenario.

**AFT model and further model-check simulations (2026-12-17)**

- New exported `wc_aft()` (`R/wc_aft.R`): a 1/m*-weighted Gehan AFT fit,
  with the loss and subgradient computed in O(N log N). It agrees with the
  pairwise L1 (quantreg) solution in `tests/testthat/test-wc-aft.R`.
- New exported `wc_aft_check()` (`R/wc_aft_check.R`): calibrated by
  Exp(1) subject-weight refits, not Gaussian multipliers. Its class
  inherits from `wc_cox_check` for `plot()` and `tidy()`.
- Simulations:
  - `data-raw/wc-aft-check/`: null, quadratic, Cox-true, episode-trend
    and cure-fraction scenarios;
  - `data-raw/wc-ph-two-covariate/`: the Lee, Ning and Shen (2019) design.
  - Results are in `docs/small-sample-correction.md`, and the manuscript
    has two new paragraphs.
- The standardized global AFT check almost never rejects (0-0.2% under the
  null). Do not recommend it.

**Release prep, first-gap fits, new simulations (2026-12-18)**

- Version 0.1.0; NEWS heading dated; `cran-comments.md` updated.
- `wc_coxph()` and `wc_aft()` take `gaps = "first"` (each subject's first
  gap, weight 1). The checks read `fit$used_data`, so they work unchanged.
- `ss_rcif()` is vectorized (identical to 1e-12, about 25x faster). Keep
  the `cause_weighting` option.
- `data-raw/trace-manuscript-numbers.R` checks every number in the
  manuscript against committed results (304 claims). Run it after any
  manuscript edit; update its quotes when you reword a sentence.
- Manuscript: an AFT subsection with an executable example, and new
  paragraphs on informative gap counts, cure fractions and informative
  dropout. Local results: `data-raw/wc-aft-informative-counts/`,
  `data-raw/wc-logrank-cure/`, `data-raw/wc-dropout/`.
- JHPCE arrays (results pending): `data-raw/wc-logrank-crossing/` and
  `data-raw/ss-rcif-causes/`.
- `data-raw/benchmark/`: a benchmark interface over the cure, dropout,
  crossing and RCIF studies.
  - `benchmark_data()` regenerates any committed data set exactly.
  - `run_benchmark()` runs any `function(data, cell)` on those data sets.
  - `existing_results()` converts our committed results to a long format.
  - `verify.R` checks the match.
  - New study scripts should seed each replicate with
    `set.seed(seed + 1e6 * k + r)` and be registered there.

**RCIF cause-pattern results (2026-12-20)**

- JHPCE job 38451097 finished: `data-raw/ss-rcif-causes/results-1000-499-summary.csv`.
  Findings are in `docs/small-sample-correction.md`, section "RCIF cause
  patterns". Write the paragraph in item L below.
- `ss_rcif_equal_causes_test()` was oversized with the subject bootstrap
  (6.8-9.1% at 5%). It now has `variance = c("jackknife", "bootstrap")`,
  **jackknife by default** (delete-one-subject covariance, F(r, n - r)
  reference; `p.value` is the reported p-value). Pilot comparison:
  `data-raw/ss-rcif-causes/variance-check-400-199-summary.csv` (jackknife
  mean size 6.2%). The 1000-replicate jackknife rerun on the same data is in
  `results-jackknife-1000-summary.csv`: null 5.3% on average (bootstrap
  7.7%); no further correction needed.
- `ss_rcif()` now orders causes by factor levels or sorted values (it used
  order of appearance).
- `wc_curve_test()` / `wc_rmst_test()` permutation loops are about 25% faster;
  results unchanged.
- Crossing results are in (`data-raw/wc-logrank-crossing/results-1000-999-summary.csv`,
  all 18 cells); findings in `docs/small-sample-correction.md`, section
  "Crossing and delayed effects". Item M is ready.

**Merged 2026-12-21 (PRs #2 and #3)**

- New function `wc_first_gap_test()` (PR #2): tests whether covariate
  effects estimated from all gaps (`wc_coxph()` or `wc_aft()`) equal those
  from first gaps only, with a delete-one-subject jackknife (F reference) by
  default or an exponential multiplier bootstrap. A size and power
  simulation is in progress (`data-raw/wc-first-gap-test/`); until its
  results are committed, describe the function but make no size or power
  claims.
- New data (PR #3): `newcastle_bouts` and `newcastle_hypnograms`, built by
  `data-raw/newcastle/make_newcastle.R` from the Newcastle PSG data (Zenodo
  doi:10.5281/zenodo.1160410, CC BY 4.0; van Hees et al. 2015). Draft
  analysis: `vignettes/newcastle-psg.Rmd`. Item H is now ready.
- CI: the pkgdown workflow removes `jss-manuscript.qmd` and
  `jss-supplement.qmd` before building the site (their `here::i_am()` setup
  fails in pkgdown's temporary copy). Do not add them to `_pkgdown.yml`.

**Later on 2026-12-21**

- `wc_first_gap_test()` simulation finished (`data-raw/wc-first-gap-test/`,
  findings in `docs/small-sample-correction.md`, "All-gap versus first-gap
  test"). Item O below.
- Two- and K-group functions now take the reference group as the first
  factor level (or smallest value), not the lowest-id subject's group.
  Two-sided p-values are unchanged. If the manuscript states a direction
  ("group 1 minus group 0", "first appearance"), check it.
- The jackknife of the FH, MaxCombo, stratified and trend tests is now
  computed without refits (identical results, about 20x faster).
- Local runs finished: calibration part 3 (power by reference), heavy-tailed
  wake bouts and terminal events. Item P below.
- JHPCE calibration parts 1-2 and other-tests finished. `?wc_logrank` and
  `?wc_logrank_k` advice changed (defaults unchanged): the rho = 0 excess
  with frailty is not limited to balanced arms; permutation is calibrated
  only under exchangeability; rho = 1 is recommended when frailty is likely.
  Item Q below.
- JHPCE ci-cov and dense-structure runs finished (2026-12-22). Help pages of
  the three interval functions and `wc_truncate_window()` now report the
  simulated coverage and the drift result. Item R below.

## Status of every item

| # | Item | Status | Inputs | Owner |
|---|---|---|---|---|
| A | Jackknife theory wording (Inference section) | **Ready** | `docs/jackknife-theory.md` §6 (text and 8 verified bib entries) | Codex |
| B | TODO 1e: timing figure | **Ready.** The sort-based engine exists (`.wrs_components`, `R/utils.R`) | `data-raw/timing/results.csv` (Intel i9-9980HK laptop, 2026-12-16); script `data-raw/timing/timing.R` | Codex |
| C | TODO 2a: WC vs pooled-curve (frailty) contrast | **Ready.** Calibrated test exists: `gap_frailty_test()` | `data-raw/frailty-test-validation/results-summary.csv`; `R/diagnostics.R` docs | Codex |
| D | Quantile regression results | **Ready** | `data-raw/wc-quantreg-validation/results-summary.csv`; `?wc_quantreg` | Codex |
| E | Software section: new functions and defaults | **Ready** | `NEWS.md` (0.0.2), roxygen docs | Codex |
| F | Weighted Cox / PH-check results | **Done 2026-12-16** (Codex; reviewed, truth column added) | `data-raw/wc-regression-validation/results-2000-{60,120}-999-14-summary.csv`; findings in `docs/small-sample-correction.md` ("Weighted Cox and proportional-hazards checks") | Codex |
| G | TODO 1c: subject-count × gap-count null grid | **Ready** (run 8 done) | `data-raw/wc-logrank-null-grid/results-summary.csv`; findings in `docs/small-sample-correction.md` ("Subject-count x gap-count null grid") | Codex |
| K | Truncated null grid (run 9) in the null-grid paragraph | **Done 2026-12-16** (Codex; replication and power-cost sentences added from `data-raw/wc-logrank-truncation-power/`) | `data-raw/wc-logrank-null-grid/results-summary-tau90.csv`; findings in `docs/small-sample-correction.md` ("Truncated null grid") | Codex |
| H | TODO 5a: real PSG example | **Done 2026-12-21** (Codex; reviewed, one sentence fixed) | `newcastle_bouts`; `vignettes/newcastle-psg.Rmd`; `?newcastle_bouts` | Codex |
| I | TODO 5b: state-specific RCIF | **Blocked: new code** (origin-state input to `ss_rcif()`, tests) | roadmap 5b | Claude/user; probably a later paper |
| L | RCIF cause-pattern paragraph (Simulation section, after the RCIF estimator text) | **Done 2026-12-21** (Codex; reviewed, one sentence fixed) | `data-raw/ss-rcif-causes/results-1000-499-summary.csv`, `variance-check-400-199-summary.csv`; "RCIF cause patterns" in `docs/small-sample-correction.md` | Codex |
| M | Crossing and delayed effects for `wc_logrank()` and the comparison tests | **Done 2026-12-21** (Codex; reviewed, one sentence fixed) | `data-raw/wc-logrank-crossing/results-1000-999-summary.csv`; "Crossing and delayed effects" in `docs/small-sample-correction.md` | Codex |
| O | `wc_first_gap_test()` size and power (one paragraph, Simulation section) | **Done 2026-12-22** (Codex; reviewed, numbers traced) | `data-raw/wc-first-gap-test/results-2000-1000-200-summary.csv`; "All-gap versus first-gap test" in `docs/small-sample-correction.md` | Codex |
| P | Power by reference, heavy tails, terminal events (Simulation section) | **Done 2026-12-22** (Codex; reviewed, numbers traced) | `data-raw/calibration-open-issues/results-part3-summary.csv`; `data-raw/dense-structures/{heavy_tail,terminal}/results-1000-500-999-summary.csv`; "Power by reference, heavy tails and terminal events" in `docs/small-sample-correction.md` | Codex |
| Q | Calibration of non-exchangeable nulls and of the stratified, trend, TOST and interval tests | **Done 2026-12-22** (Codex; reviewed, numbers traced) | `data-raw/calibration-open-issues/results-summary.csv`; `data-raw/other-tests-validation/results-*-summary.csv`; "Non-exchangeable and discrete-epoch nulls" and "Stratified, trend, TOST and interval tests" in `docs/small-sample-correction.md` | Codex |
| R | Interval coverage and dense-data structures | **Done 2026-12-22** (Codex; reviewed, numbers traced) | `data-raw/ci-coverage-extra/results-2000-499-summary.csv`; `data-raw/dense-structures/{drift_window,alternating,multi_night}/results-1000-500-999-summary.csv`; "Contrast, RMST and quantile interval coverage" and "Dense-data structures" in `docs/small-sample-correction.md` | Codex |
| N | Second applied example: bladder tumour recurrences (`survival::bladder1`) | **Done 2026-12-22** (Codex; reviewed, numbers traced) | `data-raw/benchmark-datasets/NOTES.md`, `results.csv`, `analyse.R` | Codex |
| J | Citation checks | **Done 2026-12-16** (papers read; wording updated in code and manuscript) | `docs/citations-audit.md`: Luo, Huang & Wang 2013 as weighted Peng–Huang; Huang & Chen 2003 1/m* weights and bib title; form of the Commenges–Andersen statistic | User |

Recommendation for I: replace its TODO marker with one or two sentences of
future work in the Discussion, and drop it from this paper's scope. It is
not needed for the paper's claims. H is now ready (below).

## Details for the ready items

**A. Jackknife theory.** Replace the sentence "This reference is our
construction, justified by the simulations below rather than by a published
theorem for $G_\rho^*$" with the paragraph in `docs/jackknife-theory.md` §6.

- Add the bib entries listed there to `vignettes/references.bib`. Use these
  keys: efron1981, shao1995, pustejovsky2018, tipton2015, mackinnon1985,
  hall1992, mancl2001, fay2001. Cite only those actually used.
- Keep the honest limitation: the F reference is approximate in small samples.
- Optional, one sentence: "for two groups $\hat\nu = 2n/(\hat\kappa-1)$",
  which ties the kurtosis already reported (6–9) to $\hat\nu \approx n/3$.

**B. Timing figure (TODO 1e).** Build it from `data-raw/timing/results.csv`:
time against number of gaps, log–log axes, one line per method.

- Methods: asymptotic, jackknife, permutation 999, FH, MaxCombo, curve and RMST.
- Text: the asymptotic and jackknife tests take under 0.5 s at 1,600
  subjects (227,000 gaps).
- Text: the `wc_logrank` permutation cost grows as $n^2$ (about 4 s at 1,600
  subjects). The package warns above 2,000 subjects (option
  `recurSurvTests.perm_warn_n`).
- State the machine. Do not re-run the timings inside the manuscript; read
  the CSV.

**C. Frailty contrast (TODO 2a).** One short subsection or paragraph in the
diagnostics part.

- What the test does: `gap_frailty_test()` simulates the renewal null. It
  draws gaps from the pooled Kaplan–Meier curve inside each subject's own
  window. The statistics are an overdispersion score
  $D=\sum_i(\sum_j M_{ij})^2/\sum N_i$ and the area between WC and the pooled
  curve.
- Size: 5.85% and 4.5% at n = 20; 5.05% and 4.95% at n = 60.
- Power: 100% under frailty.
- Contrast: the earlier subject-bootstrap contrast had 19.6–21.5% size,
  because WC drops the long-biased censored last gap.
- Caveat: the test also rejects under serial dependence without frailty
  (93–95% at n = 20), since its null is the whole renewal model. Say so.
- Commenges–Andersen wording: describe D as "of the Commenges–Andersen
  type" until the user confirms item J.

**D. Quantile regression.** One paragraph:

- method: `wc_quantreg()` is Peng–Huang censored quantile regression with
  1/m* case weights and a subject bootstrap;
- coverage 94.4–95.7%, bias ≤ 0.02;
- unweighted fits were biased (0.012–0.032); their SD was 14–30% larger at
  tau = 0.25 and 0.5 but about 10% smaller at tau = 0.75.

Mention that the package reads the `crq` solution path directly, because
`coef.crq` mislabels columns for small tau. This is a footnote at most. The
draft upstream report is in `docs/quantreg-crq-issue.md`; it is not sent.

**E. Software section.** Cover these changes:

- The `inference` argument and its default, `jackknife_df`.
- The size warnings and their options (`recurSurvTests.min_arm`,
  `recurSurvTests.perm_warn_n`).
- The new functions `gap_frailty_test()`, `wc_quantreg()`, `wc_coxph()` /
  `wc_ph_test()` and `wc_diagnostics()`.
- The `wc_curve_test()` default, now `statistic = "cvm"`.
- That truncation (`tau`) is not applied by default.

## Item L: RCIF cause patterns (ready 2026-12-20)

Add one paragraph (and optionally a small table read in a chunk) after the
existing `ss_rcif()` / `ss_rcif_equal_causes_test()` text. Read every number
from the two CSVs named in the status table. Content:

1. Design in one sentence: pooled gaps log-normal(2, 1); the cause depends on
   gap length through expit(b0 + b1(log t - 2)); equal, unequal (60:40),
   rare (10%) and crossing scenarios; n = 50, 100, 200; 1000 replicates.
2. Default estimator (shared weighting): bias at most about 0.01, falling
   with n; increments additive. Exponential decrement: conservation exact.
3. `cause_weighting = "literal_eq15"`: bias up to about 0.15 that does not
   shrink with n, and F_A + F_B no longer equals 1 - S. This is the
   evidence for keeping it as a sensitivity option only. Phrase it as a
   property of the literal reading of the printed equation, not as an error
   by the authors.
4. Equal-cause test. First fix the existing sentence near line 211 of the
   manuscript ("`ss_rcif_equal_causes_test()` is a subject-bootstrap Wald
   reconstruction ..."): the default covariance is now a delete-one-subject
   jackknife with an F reference, and the bootstrap is an option. Then
   report: power 71-100% for unequal and rare causes (bootstrap run); the
   bootstrap was liberal (6.8-8.9%) because its SE is about 10% too small
   (variance-check SD / mean SE 1.10 versus 1.04 for the jackknife). For
   the jackknife size and power, read `rej_jk_tauInf`, `rej_jk_tau15`,
   `rej_boot` from `data-raw/ss-rcif-causes/results-jackknife-1000-summary.csv`
   (same data sets as the bootstrap run): null 4.7-6.5% (mean 5.3%) for the
   jackknife against 6.8-8.9% for the bootstrap. Do not cite the
   400-replicate variance-check pilot for size.
5. The default contrast compares the curves at the last event time, so it
   has little power when cause-specific curves cross (crossing: 11-12%).
   Use `tau` to target a window: with the jackknife, tau = 15 gives 64.6,
   91.8 and 99.9% against crossing at n = 50, 100, 200 (`rej_jk_tau15`),
   versus 8.5-10.4% with tau = Inf. Recommend choosing tau in advance.
6. Optional, one sentence: observed cause fractions are not the target. In
   crossing 34% of completed gaps are cause A, but F_A(inf) = 0.5, because
   short gaps are observed more often.

Do not call this test a log-rank test. Add each new claim to
`data-raw/trace-manuscript-numbers.R` and run it.

## Item M: crossing and delayed effects (ready 2026-12-21)

Add one paragraph, with a small table read in a chunk from
`data-raw/wc-logrank-crossing/results-1000-999-summary.csv` (columns
`rej_lr0`, `rej_lr1`, `rej_maxcombo`, `rej_cvm`, `rej_rmst`), in the
simulation section near the power results. Content:

1. Design in one sentence: arm B's log gaps are stretched about the p-th
   percentile of arm A (p = 0.25, 0.5, 0.75; stretch s = 1.3, 1.6), so the
   WC curves cross there; a delayed effect stretches only above the median;
   50 or 100 subjects per arm; 1000 replicates; permutation tests with 999
   draws.
2. Size: every test 4.5-5.4% under the null.
3. Which test wins depends on where the curves cross. Read the numbers
   from the CSV; the pattern is in the docs section. rho = 0 misses a late
   crossing, rho = 1 misses a median crossing and delayed effects, RMST
   (tau = 20) is never best, MaxCombo is best in 12 of 16 alternative cells
   (early and median crossing, delayed effects), and Cramer-von Mises is
   best for late crossing (difference in short gaps), beating MaxCombo by
   10-32 points there.
4. Recommendation: pre-specify MaxCombo when the effect shape is unknown,
   add Cramer-von Mises when a difference in short gaps is plausible, and
   report the WC curves with them.

Describe rho = 1 as weighting early gap times. Do not call MaxCombo or the
curve test a log-rank test; `wc_logrank()` is the Luo-Huang G_rho* test.
Add each claim to `data-raw/trace-manuscript-numbers.R` and run it.

## Item O: all-gap versus first-gap test (ready 2026-12-21)

One paragraph in the Simulation section, near the regression-check results,
read from `data-raw/wc-first-gap-test/results-2000-1000-200-summary.csv`
(columns `rej_cox_jk`, `rej_cox_mult`, `rej_aft_jk`, `rej_aft_mult`; values
are proportions, so multiply by 100).

- Design in one sentence (informative gap counts, kappa = 0 null, episode
  trend kappa in {0.2, 0.4}, 50-200 subjects, frailty correlation 0 or 0.5).
- Size: jackknife AFT 3.7-5.5%, Cox 2.4-4.4%; multiplier chi-square
  oversized (Cox 6.2-8.2%), so it is not the default.
- Power: AFT higher than Cox, most with frailty (70% vs 23% at kappa = 0.4,
  rho = 0.5, n = 200); under 15% at 50 subjects. Say that a non-significant
  result does not establish exchangeability.
- Add the claims to the trace script.

## Item P: power by reference, heavy tails, terminal events (ready 2026-12-21)

Two or three short paragraphs in the Simulation section. Read every number
from the CSVs (proportions; multiply by 100), not from the notes.

- Power by reference (`data-raw/calibration-open-issues/results-part3-summary.csv`,
  columns `rej_lr0_*`, `adj_lr0_*`, `rej_lr1_jk`): the asymptotic reference
  is oversized (7-8.6%); after size adjustment the jackknife default costs at
  most about 4 points against permutation. Use this to justify the default.
- Heavy tails (`data-raw/dense-structures/heavy_tail/results-1000-500-999-summary.csv`):
  same median, different tail; rho = 1 and RMST at 5 min lose most power,
  MaxCombo and RMST at 30 min have about 1.5-2 times the power of the rho = 0
  test. Do not report the MaxCombo null value with frailty (7.2%) as a
  finding yet; it awaits the JHPCE other-tests run.
- Terminal events (`data-raw/dense-structures/terminal/results-1000-500-999-summary.csv`):
  all tests 3.9-6.4% when death depends on the frailty and arm B dies three
  times as fast. Say that a death hazard depending on the current gap was not
  simulated.
- Add the claims to the trace script.

## Item Q: non-exchangeable nulls and the other comparison tests (ready 2026-12-21)

Short additions to the Simulation section (and the Inference section where
it gives advice). Read every number from the CSVs (proportions; multiply by
100), not from the notes.

- Calibration parts 1-2 (`data-raw/calibration-open-issues/results-summary.csv`,
  columns `rej_lr0_jk`, `rej_lr0_perm`, `rej_lr1_jk`, `rej_maxcombo`):
  rho = 1 with the jackknife held its level in every null cell; the rho = 0
  jackknife over-rejects with frailty SD 1 at any allocation; permutation is
  calibrated only under exchangeable nulls; discrete epochs do not hurt.
  Update any manuscript sentence that limits the rho = 0 excess to balanced
  arms, or that calls permutation safe when the groups differ in spread or
  window. Match the new advice in `?wc_logrank` (rho = 1 when frailty is
  likely; permutation when the groups can be assumed exchangeable).
- Other tests (`data-raw/other-tests-validation/results-*-summary.csv`):
  one or two sentences each for `wc_stratified_test()`, `wc_trend_test()`,
  `wc_tost()`; note that the `wc_logrank_k()` omnibus jackknife behaves like
  the two-group rho = 0 test and permutation is calibrated.
- `wc_interval_test()`: report global size and false-flag rates. If the
  band coverage under the alternative is mentioned, say that the shortfall
  (70-89% without frailty) comes from the far tail, where one group's
  survival is near zero, and that coverage is 92-95% where that survival is
  at least 0.05 (`data-raw/interval-band-check/results-400-199-summary.csv`,
  "Interval band coverage under the alternative" in
  `docs/small-sample-correction.md`).
- Add the claims to the trace script.

## Item R: interval coverage and dense-data structures (ready 2026-12-22)

Short additions to the Simulation section. Read every number from the CSVs
(proportions; multiply by 100).

- Coverage (`data-raw/ci-coverage-extra/results-2000-499-summary.csv`):
  WC contrast, RMST and quantile intervals cover about 92-95%; PSH
  intervals have low coverage of the WC marginal target with informative
  counts (rho = 0.5). For the simultaneous band, report the joint rows
  (`quantity == "joint"`, `interval == "simultaneous"`); the pointwise joint
  rows (83-88%) are not a claim the package makes.
- Drift with unequal windows (`drift_window`): an identical process is
  rejected in 98-100% of datasets without frailty when windows differ;
  `wc_truncate_window("common")` restores 3.8-7.2%. This belongs near the
  PSG example's recording-length discussion.
- Several nights per subject (`multi_night`): keep nights in one subject
  history (4.0-5.8%); treating nights as subjects gives 13-21% under the
  null.
- Alternating bouts (`alternating`): size 3.2-5.9% for every bout-handling
  choice; one sentence.
- Add the claims to the trace script.

## Item N: bladder tumour example (ready 2026-12-21)

A short second example (one subsection, two or three chunks) after the
Newcastle example, using `survival::bladder1` (118 subjects, three arms). It
is the one public data set with a published gap-time analysis, and the
package reproduces it exactly.

- Convert to gap form as in `data-raw/benchmark-datasets/analyse.R` (copy
  the conversion into a visible chunk; deaths censor the current gap; a
  subject whose last row is a recurrence gets a zero-length censored gap,
  the Wang-Chang and Huang-Chen convention). Two subjects with no follow-up
  can stay for the curves and Cox fit.
- Show WC versus pooled Kaplan-Meier medians by arm, `wc_coxph()` with
  treatment, `number` and `size` (Breslow ties), and `wc_logrank_k()` for
  the three arms.
- Say, citing @huang2003, that the weighted Cox estimates and standard
  errors equal their Table 2 to the printed three decimals. Compute the
  package values inline; the published values may be typed once in a small
  comparison table, with the source given in the caption.
- One sentence from `results.csv`: the curves equal `survrec` and
  `newTestSurvRec` to machine precision. Do not add those packages to
  DESCRIPTION; state it as a check made in `data-raw/benchmark-datasets/`.
- Optional, one sentence: in `frailtypack::readmission`, pooling gaps gives
  a much smaller p-value for sex than the WC test (read both from
  `results.csv`); death ends follow-up there, so do not present it as a
  full example.
- Add the claims read from `results.csv` to
  `data-raw/trace-manuscript-numbers.R`.

## Item H: Newcastle PSG example (ready 2026-12-21)

Add a short applied example, "Example: overnight sleep bouts", after the
worked toy example. Base it on `vignettes/newcastle-psg.Rmd`, shortened.

- Data, one paragraph: 28 adults, one PSG night each, 30-second epochs
  (`?newcastle_bouts`). A sleep bout is a run of N1/N2/N3/R epochs between
  sleep onset and final awakening; an awakening is at least 2 consecutive
  wake epochs (a single wake epoch stays inside the bout). The last bout is
  censored at the window end when the night does not end in an awakening.
  Cite the Zenodo data set and van Hees et al. (2015) PLOS ONE,
  doi:10.1371/journal.pone.0142533; add both bib entries (check the
  metadata on the DOI pages; the Zenodo authors are van Hees, Charman and
  Anderson, 2018).
- Analyses, in this order, each in a visible chunk:
  1. `wc_surv()` versus the pooled Kaplan–Meier median bout length;
  2. `gap_frailty_test()`;
  3. the group comparison (`disorder`): `wc_logrank()` with the default
     jackknife, showing the small `nu_hat`, then the permutation
     MaxCombo test as the pre-specified test, with the others mentioned
     in one sentence;
  4. `wc_aft()` with age, sex and disorder.
- Every number inline (`` `r ` ``) from these fits. None is typed. They come
  from package data, so they need no trace-script entry. Use `seed = 1` and
  `B = 999` as in the vignette.
- The hidden setup chunk already sets the `min_arm`/`min_nu` options. The
  no-disorder group has 8 participants; say so in the text, as the
  vignette does.
- Keep the caveats: data-defined windows, alternating sleep and wake bouts,
  30-second ties, pooled diagnoses. Do not claim clinical findings.
- Update the two sentences that say a real PSG illustration needs shared
  data (Introduction, near "a real PSG illustration requires", and the
  Discussion, "A real PSG analysis also needs data access"). Keep the RCIF
  origin-state point (item I) as future work.

## Item G: null grid results (run 8 done, 2026-12-16)

Resolve TODO(roadmap 1c) with a table built in a chunk that reads
`data-raw/wc-logrank-null-grid/results-summary.csv`. Rows are n; columns are
gaps per subject; each cell shows the chi-square, jackknife and permutation
sizes. Show rho = 0 in the main text and summarise rho = 1. Add three or four
sentences, taken from `docs/small-sample-correction.md` ("Subject-count x
gap-count null grid"):

- permutation holds in every cell;
- the jackknife is conservative with 3 vs 9 subjects and over-rejects at
  rho = 0 in most cells with ν̂ < 20 (5 of 7 outside 4.4–6.0%), but is
  within 4.4–6.0% in every cell with ν̂ ≥ 20;
- at rho = 1, size depends on n and not on gaps per subject, as the theory
  predicts (ν̂/n = 2/(κ−1));
- at rho = 0 without truncation, the kurtosis keeps growing with n, so
  convergence is slower.

This qualifies the earlier "4.8–5.7%" sentence: it holds for those designs,
not for all n. Do not claim more than that.

## Item F: weighted Cox and PH checks (run 5 done, 2026-12-16)

Replace the `TODO(run 5)` comment with a short paragraph and one table built
in a chunk that reads both `results-2000-*-999-14-summary.csv` files. Use
`docs/small-sample-correction.md` ("Weighted Cox and proportional-hazards
checks") as the source of the claims:

- `wc_coxph()` is unbiased for the WC marginal log HR (0.4 under PS frailty),
  with Wald coverage 93.4–94.0%;
- the unweighted gap-level Cox fit is more precise without frailty but
  targets a size-biased quantity under frailty;
- `wc_ph_test()` null size is 6.3–8.2% at 60 subjects and 5.5–7.1% at 120,
  and frailty does not inflate it, while naive `cox.zph` on the unweighted
  fit rejects 83–89%;
- the score process has more power against a fading effect.

State that each subject was capped at 1,000 completed gaps in the generator
and why this leaves the WC target unchanged. Call the PH checks "slightly
liberal", not "calibrated".

## Item K: truncated null grid (run 9 done, 2026-12-16)

Extend the null-grid paragraph and table from item G (do not add a new
section). Either add the truncated jackknife size as a fourth value in each
rho = 0 cell, or add a short second table; read the numbers from
`results-summary-tau90.csv` in the same chunk. Add two or three sentences:

- with `tau` at the 90th percentile of pooled gaps, the rho = 0 jackknife
  size is 4.0–5.9% for 28 or more subjects, including the two cells that
  over-rejected without truncation;
- the kurtosis of the subject scores then converges and the effective df
  grow nearly in proportion to n, as the theory predicts for bounded scores;
- at 12 subjects the jackknife stays conservative and permutation is the
  recommended reference;
- truncation is recommended as a sensitivity analysis at rho = 0 with few
  subjects; it is not the default.

## Guardrails for Codex

- Follow `AGENTS.md`:
  - do not call `wc_logrank()` an exact Zhao et al. (2020) implementation;
  - do not call the METRON RCIF test a log-rank test;
  - keep WC gap-time survival, mean cumulative functions and RCIFs distinct.
- Follow `docs/manuscript-style-guide.md`.
- Every number in the text must come from a committed results file or a chunk
  that reads one. Do not type numbers that cannot be traced. Do not edit
  results files.
- Do not change code under `R/`. Report suspected code problems instead.
- Any new example that uses the default `inference` must set
  `options(recurSurvTests.min_nu = 0)` in the hidden setup chunk, next to the
  existing `options(recurSurvTests.min_arm = 0)`. Otherwise the rendered paper
  prints the `nu_hat < 20` warning. See `AGENTS.md`, "Manuscript and vignette
  examples".
- Render with
  `/Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto render vignettes/jss-manuscript.qmd`.
  Check that tracked files under `vignettes/` (e.g. `figure-html/` PNGs) are
  not deleted by the render; restore them with `git checkout` if they are.
- Replace I with Discussion sentences, unless told otherwise. H is ready.

## Prompt to paste into Codex

```text
You are working in the R package recurSurvTests on branch main.
Run git pull first. Read AGENTS.md, docs/manuscript-style-guide.md and
docs/codex-next-steps.md. The "Guardrails for Codex" section is binding, and
"Changes made outside Codex" lists work you must not revert. Items L, M,
H, N, O, P, Q and R are done; do not redo them.

Do item R of docs/codex-next-steps.md: interval coverage (contrast, RMST,
quantile) and dense-data structures (drift with unequal windows,
alternating states, multi-night). Follow its bullet list. Add every number
you introduce to data-raw/trace-manuscript-numbers.R and run it; all claims
must match.

Do not call the METRON RCIF test, MaxCombo or the curve test a log-rank
test. wc_logrank() is the Luo-Huang G_rho* test. Do not edit R/ or
data-raw/ except the trace script.

Render vignettes/jss-manuscript.qmd with the Quarto path in the
guardrails, then run
git checkout -- vignettes/jss-manuscript_files/figure-html/
and confirm no tracked file was deleted. Proofread the rendered text of
every paragraph you changed for leftover words from replaced sentences.

Finish with every changed paragraph, every number you introduced with its
source, the trace-script result, and anything you could not verify.
```
