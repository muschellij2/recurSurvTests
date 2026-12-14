# Manuscript revamp plan: `vignettes/jss-manuscript.qmd`

Written 2026-12-14 after a full read of the manuscript, together with
`docs/roadmap.md`. Line numbers below refer to the `.qmd` at commit `1987eb6`.

## 1. Diagnosis

### 1.1 The paper reads like a validation log, not an article

Execution metadata appears in the body:
- "at this render", "Results placeholder", "Pending", "the importer rejects
  mixtures";
- md5 manifests;
- a whole subsection titled "What must be run before a complete manuscript
  render" (about line 783).

A reader of *JSS* needs the method, the software, an illustration, and
evidence. Run status belongs in `data-raw/` READMEs and `todo.txt`.

### 1.2 Defensive repetition

"Not a log-rank test", "not an exact implementation", "not a claim",
"should not be presented as byte-for-byte" appear 15+ times. The
`AGENTS.md` distinctions must be kept, but **stated once, precisely**:
- in an estimand table;
- in each function's description.

After that the prose can be declarative. Repeated hedging signals doubt
about the software itself.

### 1.3 The centre of gravity is wrong

Roughly 40% of the text is the Zhao published-table comparison. Its
headline is that all 72 power cells are discrepant and the variance
convention is unresolved. A reader comes away with "the authors could not
reproduce Zhao". This is valuable, but it is supplement material.

The core contribution receives far less space:
- estimand-aligned WC curves plus calibrated clustered tests;
- PSG-type data.

### 1.4 No real illustration

The abstract promises "an example similar to data analysis from
polysomnography sleep data". The body has:
- a 4-subject toy data set;
- simulation tables.

*JSS* reviewers expect an end-to-end worked analysis with visible code.

### 1.5 Unresolved negative results in the main text

The K-group test over-rejects (6.775%), and two-group `G_0*` is at 5.77% in
the PSG design. Both are reported, but the paper offers no remedy.

Roadmap Phase 1 (multiplier, studentized-permutation and CR2 inference)
should land first. The paper can then report the problem *and* its fix,
which turns a weakness into a contribution.

### 1.6 Missed unifying insight

Wang-Chang equals the average of per-subject empirical survival curves
(roadmap 0.3, verified to 3e-16). One displayed equation would explain three
things:
- why subjects, not gaps, are the unit of inference;
- why `G_rho*` is a contrast of mean subject curves;
- how the package relates to functional and distributional data analysis.

It is also the simplest explanation of WC versus PSH.

### 1.7 *JSS* conventions not followed

- **Document class.** The paper uses `article` with numeric `natbib`.
  *JSS* requires `jss.cls`, available through the Quarto extension
  `quarto-journals/jss`.
- **Citations.** *JSS* uses author-year citations.
- **Markup.** Use `\pkg{}`, `\proglang{R}` and `\code{}`.
- **Section order.** Introduction → Models and software → Illustrations →
  Summary/discussion → Computational details.
- **Layout.** `\linenumbers` and 1.45 spacing are not *JSS* style.

### 1.8 Errors and inconsistencies to fix

- **Supplement conflict.** `psg-validation-supplement.Rmd`: 30/45 subjects
  and 360--480 min. Manuscript and script: 7/21 and 420--800 min.
- **Wrong cross-reference.** The AI section says "The executable checks
  below", but the checks come earlier.
- **Grammar.** "The baseline in the corrected generator match Table 1."
- **Table 2 scale.** The text says the caption is "(*100)" and reads 27 as
  0.027, but the table caption says "divided by 1000". Pick one explanation
  and make the text and caption say the same thing.
- **Stale result.** "Its results remain pending" (curve-CI coverage).
  `todo.txt` says the coverage CSVs exist but show suspicious all-1
  coverage. Either audit and report them, or drop the claim.
- **PSG alternatives.** The multipliers 1.25 and 0.80 are reciprocals
  (log ±0.22). Say so, because the asymmetric power (0.171 vs 0.093) is then
  informative.
- **Intro misplacement.** The intro's `newTestSurvRec` comparison table is
  detailed source-code archaeology. Move it to a short related-software
  section.
- **Bootstrap B.** The two paragraphs on the choice of B (999 vs 2000) can
  be cut to one sentence.
- **Keywords** should include "polysomnography" and "clustered inference".
- **Title** is long and lists methods. Consider:
  *"recurSurvTests: Estimand-Aligned Nonparametric Inference for Recurrent
  Gap Times in R"*.

## 2. Proposed structure

1. **Introduction** (about 1.5 pages).
   - Open with the PSG sleep-bout question: do participants on treatment have
     longer sleep bouts?
   - Show why "recurrent survival curve" is ambiguous: WC, pooled KM,
     calendar-time MCF.
   - End with a four-bullet contribution list.
2. **Estimands and estimators.**
   - WC, PSH/pooled KM, and the mean-of-subject-curves identity.
   - When WC and PSH differ (frailty, informative m).
   - RCIF.
   - **Table 1:** scientific question → estimand → function → test →
     not to be confused with. This replaces most disclaimers.
3. **Inference.**
   - The `G_rho*` score and subject influence functions.
   - Calibration options: asymptotic, CR2, multiplier, studentized
     permutation (after roadmap Phase 1).
   - K groups and trend.
   - Paired visits.
   - Zhao variants in one paragraph.
   - Curve CIs, bands, quantile and RMST intervals.
   - The METRON equal-cause RCIF contrast.
4. **Software design.**
   - Data convention.
   - A function overview table.
   - Return objects (`tidy`, `print`, influence vectors).
   - Performance, once the sort-based engine exists: a timing figure from
     1e4 to 1e6 gaps.
5. **Illustration: sleep bouts.**
   - Either a realistic simulated PSG data set shipped as package data, or
     NSRR/SHHS hypnograms if a data-use agreement allows.
   - End-to-end workflow:
     1. Run-length encode the hypnogram into bouts.
     2. Estimate WC and PSH curves with bands.
     3. Run the WC-vs-PSH diagnostic.
     4. Run `wc_logrank()` with two inference options.
     5. Run the paired-night permutation test.
     6. Estimate RCIFs for how N2 bouts end (wake, N1, REM).
   - All code shown.
6. **Simulation evidence** (concise).
   - Size and power in PSG-like designs, before and after the calibration
     fix.
   - The n × m grid showing that size depends on subjects, not events.
   - One paragraph plus one figure summarising the Zhao reproduction, with
     details in the supplement.
7. **Related software.** A condensed version of `docs/related-software.md`,
   with the `newTestSurvRec` contrast as one table row.
8. **Discussion and limitations.**
   - Assumptions: within-subject exchangeability, non-stationarity across
     the night, and recording windows. Use the `tod.R` pilot finding once
     confirmed.
   - Future work, drawn from roadmap sections 5–6.
9. **Computational details, AI-use statement, references.**

**Supplement / appendix:**
- full Zhao Tables 1–3 comparison and Table 2 scale discussion;
- estimator reference checks against `survrec` and `newTestSurvRec`;
- reproducibility manifest and run instructions.

## 3. What can be written now and what waits on code

| Can rewrite now | Waits on roadmap work |
|---|---|
| Sections 1, 2 (with the identity), 4 (minus timing), 7, 8; the moves to the supplement; all fixes in 1.8; *JSS* template and citation style | Calibration options and fixed size results (Phase 1a–1c) |
| | Timing figure (1e) |
| | WC-vs-PSH diagnostic in the illustration (2a) |
| | State-specific RCIF of bout exits (5a/5b) |
| | Time-of-night limitation (confirm the `tod.R` pilot first) |

Until a result exists, the prose must not describe it. Leave an HTML comment
`<!-- TODO(roadmap 1a): ... -->` instead of a placeholder sentence.
