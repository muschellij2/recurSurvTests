# House style for the `recurSurvTests` manuscript

The [*Journal of Statistical Software* style guide](https://www.jstatsoft.org/style)
requires the JSS LaTeX style, author–year citations, reproducible figures and
tables, and simple markup. The [author instructions](https://www.jstatsoft.org/authors)
require an English LaTeX manuscript and exact reproducibility on at least one
platform. Use the `quarto-journals/jss` format if it renders in this checkout.

## Voice and structure

Write declarative sentences in the active voice; prefer “we” for the authors'
actions. Give each sentence one checkable claim. Remove throat-clearing phrases
such as “it is important to note,” “in particular,” and chains of “thus.” Use
“subject” for the independent sampling unit and “gap” for the recurrent
duration. Define a PSG bout as the gap under analysis in the illustration.
Introduce “Wang–Chang (WC)” once, then write “WC.” METRON is the journal name;
call the procedure the “Sivadasan–Sankaran equal-cause RCIF test.”

Order the main article: Introduction; estimands and methods; inference; software;
illustrations; simulation evidence; related software; discussion and limitations;
computational details and references. Put detailed benchmark tables, source
checks, and run instructions in an appendix or supplement. An abstract should
summarize results that exist, rather than promise an illustration still to be
done.

## Claims and caveats

Distinguish WC marginal recurrent **gap-time survival**, a calendar-time mean
cumulative event function, and recurrent cause-specific cumulative incidence
in one estimand table. Describe `wc_logrank()` as Luo–Huang `G_rho*` in its own
paragraph. Describe `zhao_rank_test()` and its printed Equation 6 and pooled-risk
residuals in its own paragraph. Explain `ss_rcif(cause_weighting =
"literal_eq15")` and its possible nonadditivity in the `ss_rcif()` paragraph.
Describe the METRON equal-cause RCIF contrast once, without calling it a
log-rank test. Keep substantive assumptions and unresolved validation in a
Limitations subsection; do not repeat disclaimers after they have been stated.

For the displayed WC–subject-curve identity, state its finite-sample condition:
every subject has at least one completed gap under the package's used-gap rule.
It does not extend to a censored-only subject, because that subject contributes
to the risk set before censoring but has no empirical completed-gap curve.

## Results and executable material

Report each rejection probability with its replicate count and Monte Carlo SE
or interval. Give one interpretation per result. Keep a table in the main text
only when its rows carry the argument; place full validation grids in the
appendix. Never put file paths, run status, md5 manifests, or “pending” and
“placeholder” text in article prose. Mark absent results with an HTML comment,
for example `<!-- TODO(roadmap 1a): calibrated K-group size results -->`.

Use `\pkg{}`, `\proglang{R}`, and `\code{}` in JSS LaTeX output, or the
equivalent Quarto markup. Use author–year citations. Display short code chunks
that a reader can run from the manuscript's stated data object. Hide helper
functions and export plumbing. Check every displayed chunk during the final
render.

## Three edits from the current manuscript

**Opening.** Before: “Recurrent events occur when a unit can experience an
event repeatedly during observation: hospital admissions, equipment failures,
sleep-stage bouts, and recurrent infections are examples.” After: “A subject
may have several sleep-stage bouts during one recording. Each completed bout
defines a recurrent gap.”

**Inference.** Before: “This distinction creates a practical inferential
problem, not merely a naming problem.” After: “The test must target the curve
plotted for the scientific question.”

**Bootstrap.** Before: “The default number of bootstrap draws is $B=999$,
consistent with common bootstrap and permutation practice. It is adequate for
routine exploration, but a two-sided 95% percentile interval estimates each
2.5% tail from only about 25 draws.” After: “We use $B=999$ subject-bootstrap
draws for exploratory intervals and recommend at least 2,000 for final tail
limits when computation permits.”

## Code chunks and package warnings

Examples must not print the package's sample-size warnings. If an example
uses the default `inference = "jackknife_df"`, the hidden setup chunk must
set `options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)`. The
`min_arm` option is already there; add `min_nu` next to it. See `AGENTS.md`.
