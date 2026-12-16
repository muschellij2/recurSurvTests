# Next steps for Codex: manuscript TODOs (2026-12-16)

The manuscript (`vignettes/jss-manuscript.qmd`) has five
`<!-- TODO(roadmap ...) -->` markers, and some new results are not written
up yet. This file:

- sorts that work into what Codex can do now, what is blocked and on whom,
  and what should leave this paper;
- ends with a prompt that can be pasted into Codex.

## Status of every item

| # | Item | Status | Inputs | Owner |
|---|---|---|---|---|
| A | Jackknife theory wording (Inference section) | **Ready** | `docs/jackknife-theory.md` §6 (text and 8 verified bib entries) | Codex |
| B | TODO 1e: timing figure | **Ready.** The sort-based engine exists (`.wrs_components`, `R/utils.R`) | `data-raw/timing/results.csv` (Intel i9-9980HK laptop, 2026-12-16); script `data-raw/timing/timing.R` | Codex |
| C | TODO 2a: WC vs pooled-curve (frailty) contrast | **Ready.** Calibrated test exists: `gap_frailty_test()` | `data-raw/frailty-test-validation/results-summary.csv`; `R/diagnostics.R` docs | Codex |
| D | Quantile regression results | **Ready** | `data-raw/wc-quantreg-validation/results-summary.csv`; `?wc_quantreg` | Codex |
| E | Software section: new functions and defaults | **Ready** | `NEWS.md` (0.0.2), roxygen docs | Codex |
| F | Weighted Cox / PH-check results | **Blocked: HPC run 5** still running (`wc-reg`, `wc-reg120`) | will be `data-raw/wc-regression-validation/results-2000-*-summary.csv` | User (collect), then Codex |
| G | TODO 1c: subject-count × gap-count null grid | **Blocked: HPC run 8.** Script written: `data-raw/wc-logrank-null-grid/` | will be `data-raw/wc-logrank-null-grid/results-summary.csv` | User (HPC), then Codex |
| H | TODO 5a: real PSG workflow | **Blocked on the user**: data access (e.g. an NSRR data-use agreement) and decisions on bout and used-gap rules | — | User |
| I | TODO 5b: state-specific RCIF | **Blocked: new code** (origin-state input to `ss_rcif()`, tests) | roadmap 5b | Claude/user; probably a later paper |
| J | Citation checks the user must do | **User** (needs the papers) | `docs/citations-audit.md`: Luo, Huang & Wang 2013 as weighted Peng–Huang; Huang & Chen 2003 1/m* weights and bib title; form of the Commenges–Andersen statistic | User |

Recommendation for H and I: replace both TODO markers with one or two
sentences of future work in the Discussion, and drop them from this paper's
scope. Neither is needed for the paper's claims. Both would delay submission
by months.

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
- unweighted fits were biased (0.012–0.032) with 15–30% larger SD.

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

## Item G: the null-grid script (written 2026-12-16; run 8 in hpc-next-runs.md)

`data-raw/wc-logrank-null-grid/simulate.R` should cover:

- **Grid:** n ∈ {14, 28, 60, 135, 270} total subjects (1:3 arms) × mean
  completed gaps per subject ∈ {20, 200, 2000}, obtained by scaling the window.
- **Replicates:** 2,000 null replicates per cell.
- **Methods:** asymptotic, jackknife_df and permutation (B = 999). Skip
  permutation for n·m > about 10⁵ gaps per arm, if too slow.
- **Records per replicate:** $\hat\nu$ and the kurtosis of $\psi$.
- **Infrastructure:** use `data-raw/sim-progress.R` for progress and
  checkpoints, with one SLURM array task per cell.
- **Claim to test:** size depends on n (and on the kurtosis), not on m.
  Proposition 5 / Corollary 6 of `docs/jackknife-theory.md` predicts this:
  $\hat\nu/n \to 2/(\kappa-1)$ does not involve m.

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
- Render with
  `/Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto render vignettes/jss-manuscript.qmd`.
  Check that tracked files under `vignettes/` (e.g. `figure-html/` PNGs) are
  not deleted by the render; restore them with `git checkout` if they are.
- Leave a TODO marker in place for every blocked item (F, G). Replace H and
  I with Discussion sentences, unless told otherwise.

## Prompt to paste into Codex

```text
You are revising the JSS manuscript vignettes/jss-manuscript.qmd in the R
package recurSurvTests (branch manuscript-revamp). Read AGENTS.md,
docs/manuscript-style-guide.md and docs/codex-next-steps.md first; the
latter is your task list and its "Guardrails for Codex" section is binding.

Do items A–E of docs/codex-next-steps.md, in that order:
A. Replace the "justified by the simulations" sentence in the Inference
   section with the theory paragraph in docs/jackknife-theory.md §6 and add
   the bib entries you cite to vignettes/references.bib (DOIs are given).
B. Resolve TODO(roadmap 1e) with a timing figure built in a chunk that reads
   data-raw/timing/results.csv (log-log time vs gaps, one line per method),
   plus two or three sentences; name the machine.
C. Resolve TODO(roadmap 2a) with a short frailty-contrast paragraph based on
   gap_frailty_test() and data-raw/frailty-test-validation/results-summary.csv,
   including the serial-dependence caveat.
D. Add a quantile-regression results paragraph from
   data-raw/wc-quantreg-validation/results-summary.csv.
E. Update the Software section for the defaults and functions listed in
   item E (see NEWS.md 0.0.2).
Then replace TODO(roadmap 5a) and TODO(roadmap 5b) with one or two
future-work sentences in the Discussion. Leave TODO(roadmap 1c) and add
TODO(run 5) where the weighted-Cox results will go.

Every number must be read from a results file in a chunk or be traceable to
one; do not edit R/ or data-raw/. Render the manuscript with the quarto path
in the guardrails, make sure no tracked file was deleted, and finish with a
list of every changed paragraph, every number you introduced with its source
file, and anything you could not verify.
```
