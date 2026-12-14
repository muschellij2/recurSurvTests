# Prompt for Codex: audit the roadmap, then restyle the manuscript

Paste everything below the line into Codex from the repository root.

---

You are working in the `recurSurvTests` R package. Read `AGENTS.md` first and
follow it strictly. Then read:
- `docs/chat-context.md`
- `docs/related-software.md`
- `todo.txt`

Another assistant (Claude) has just produced three documents:
- `docs/roadmap.md`
- `docs/manuscript-revamp.md`
- `data-raw/exploratory/dense-pilots/` (three small pilot scripts)

Your job has two parts:
1. Check that work independently and skeptically.
2. Restyle the manuscript `vignettes/jss-manuscript.qmd`.

Work on a new git branch named `manuscript-revamp`. Do not push. Do not modify
any `R/` source file in this task.

## Part A: audit (write `docs/codex-review.md`)

For every item below, record:
- **CONFIRMED**, **REFUTED** or **UNCLEAR**;
- the command or code you ran;
- the output.

Do not take any claim on trust. If something is refuted, say what is true.

### 1. Code claims in `docs/roadmap.md` section 0

Run R and check each claim:
- (0.1) `wc_logrank_k()` with two groups gives exactly the chi-square of
  `wc_logrank()`.
- (0.2) The variance is an uncentered HC0 sandwich, with `mean(psi) == G`.
  Judge whether this is a plausible cause of the 6.775% K-group size.
  Implement a quick throwaway multiplier-bootstrap and CR2-style check in a
  scratch script under `data-raw/exploratory/`, not in `R/`. Run about 2,000
  null replicates of the PSG-shaped K-group design, or a smaller version,
  and report the sizes.
- (0.3) Wang-Chang equals the average of per-subject empirical survival
  curves when every subject has ≥ 1 completed gap. Also find the exact
  condition under which this fails, for example subjects with
  `m* = 1` and a censored-only record.
- (0.4) Zhao `pooled_risk` at log-rank weight is algebraically identical to
  `G_0*`.
- (0.5–0.6) Time `.wrs_components()` and `.cluster_bootstrap_df()`. Confirm
  their complexity.
- (0.7) The forced-censored last gap with `m* = m - 1`, and whether it is
  wrong for state-specific alternating series.
- (0.8) The Peto-Prentice weight difference between `zhao_rank_test()` and
  `wc_logrank()`.
- (0.9) The supplement-vs-manuscript design inconsistency. Determine which
  numbers the scripts actually use.

### 2. Pilot scripts

Rerun `bias.R`, `tod.R` and `time.R` in `data-raw/exploratory/dense-pilots/`
with set seeds and enough replicates to give Monte Carlo SEs. Then:
- Check whether the generators do what the README says.
- For `tod.R` in particular, decide whether the 48% rejection reflects a
  real estimand dependence on the recording window or is an artifact of the
  script.
- Record the corrected numbers.

### 3. Statistical reasoning

Critique the roadmap's claims about:
- the Wang-Chang assumptions (within-subject exchangeability; censoring
  independent of frailty);
- WC-vs-PSH as a diagnostic: is the null well defined, and what does it
  actually test?
- studentized permutation versus plain permutation for WRS scores;
- the "m → ∞, fixed n" inference claim.

Flag anything overstated or wrong.

### 4. Citations

Verify every reference marked [NV] in `docs/roadmap.md`, and spot-check five
marked [V]: authors, year, journal, volume, pages. Never invent a citation.
If you cannot verify one, say so.

### 5. The revamp plan

Is `docs/manuscript-revamp.md` right about the manuscript's problems? Check
each item in its section 1.8 against the `.qmd`. Add anything it missed.

### 6. Priorities

Do you agree with the order in roadmap section 7? Give reasons.

## Part B: restyle the manuscript

### Step 1: write `docs/manuscript-style-guide.md` (one to two pages)

Base the house style on *Journal of Statistical Software* author guidelines
and good statistical writing. It must cover the following.

**Voice**
- Declarative and active voice. Prefer "we".
- One claim per sentence.
- No filler: "it is important to note", "in particular", "thus" chains.

**Hedging**
- State each estimand distinction and implementation caveat required by
  `AGENTS.md` once, precisely, where it belongs: in the estimand table, or
  in the function's own paragraph.
- Never restate a disclaimer defensively.
- Limitations go in a Limitations subsection.

**Execution metadata**
- Run status, render notes, file paths of results, md5 manifests, and
  "pending" or "placeholder" text never appear in article prose.
- Use HTML `<!-- TODO -->` comments for unfinished results.

**Results**
- Report numbers with Monte Carlo uncertainty.
- Interpret each result in one sentence.
- Put tables in the appendix unless a table carries the argument.

***JSS* mechanics**
- Use `\pkg{}`, `\proglang{}` and `\code{}`, or Quarto equivalents in the
  `quarto-journals/jss` format.
- Use author-year citations.
- Follow the section order: Introduction, models/methods, software,
  illustrations, discussion, computational details.

**Code chunks**
- Show the code a user would run; hide helper plumbing.
- Every displayed chunk must run.

**Terminology**
- Write "Wang-Chang (WC)" once, then "WC".
- Write "subject", not "participant/unit/cluster" interchangeably.
- Write "gap", not "bout/gap/inter-occurrence time" interchangeably. In the
  PSG section only, define the bout as the gap.
- METRON is a journal name. Call the test the "Sivadasan-Sankaran
  equal-cause RCIF test".

Include three before/after rewrites of actual paragraphs from the current
`.qmd` as examples.

### Step 2: restructure and rewrite `vignettes/jss-manuscript.qmd`

Follow `docs/manuscript-revamp.md` section 2 and your style guide, amended
by whatever Part A found. Hard rules:

**1. Content**
- Do not change any numerical result.
- Do not invent results, data sets or citations.
- Where the plan calls for results that do not exist yet (calibration
  options, timing figure, WC-vs-PSH diagnostic, state-specific RCIF, PSG
  illustration on real data), insert
  `<!-- TODO(roadmap X): what goes here -->` and write no prose that implies
  the result exists.
- If Part A refuted a claim in the revamp plan, do not carry it into the
  manuscript.

**2. Estimand and labelling rules from `AGENTS.md`**
- Keep the three-estimand distinction.
- METRON is not a log-rank test.
- `wc_logrank()` is Luo-Huang `G_rho*`, not exact Zhao.
- Keep the Zhao Eq. 6 versus `pooled_risk` distinction.
- Keep the `cause_weighting` caveat.
- Each of these is stated once, clearly.

**3. Moves and new sections**
- Add the WC = mean-of-subject-curves identity as a displayed equation with
  a one-paragraph explanation, but only if Part A confirmed it.
- Move to a supplement or appendix, either a new
  `vignettes/jss-supplement.qmd` or an appendix section:
  - the full Zhao table comparison;
  - the reference-check table;
  - the "What must be run" table;
  - the reproducibility export chunk.
  Keep the export chunk running, but hidden.

**4. Fixes**
- Fix every item in revamp section 1.8 that Part A confirmed.
- Reconcile `vignettes/psg-validation-supplement.Rmd` with the script's
  actual design.

**5. *JSS* format**
- Switch to the `quarto-journals/jss` format if it can be installed
  (`quarto add quarto-journals/jss`).
- If it cannot be installed, keep the current format, switch to author-year
  `natbib`, and remove `\linenumbers` and the custom line spacing.

**6. Length**
- Target a main text no longer than the current one, with the illustration
  section added.
- Cut the bootstrap-B discussion to one sentence.
- Condense the `newTestSurvRec` table into the related-software section.

**7. Render**
- Run `quarto render vignettes/jss-manuscript.qmd --to pdf` and fix every
  error.
- If any `R/` or roxygen file changed (it should not have), also run
  `roxygen2::roxygenise()` and `devtools::check()` as `AGENTS.md` requires.

## Deliverables and final report

- `docs/codex-review.md`: the Part A audit.
- `docs/manuscript-style-guide.md`.
- The rewritten manuscript and supplement, rendered PDF, on branch
  `manuscript-revamp`, committed in logical commits:
  1. audit;
  2. style guide;
  3. structure;
  4. prose;
  5. format.

End with a short report listing:
- which roadmap claims were refuted;
- what you changed in the manuscript;
- every TODO you left;
- anything you were unsure about.
