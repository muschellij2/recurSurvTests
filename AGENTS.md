# Codex guide for recurSurvTests

Before modifying statistical code in this repository:

1.  Read `docs/chat-context.md` for the statistical motivation, method
    distinctions, source papers, and known implementation caveats.
2.  Preserve the distinction between:
    - Wang-Chang marginal recurrent **gap-time survival**;
    - mean cumulative recurrent-event functions over calendar time; and
    - recurrent cause-specific cumulative-incidence functions.
3.  Do not call the METRON RCIF test a log-rank test.
4.  Do not call
    [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
    an exact Zhao et al. (2020) implementation. It is the Luo-Huang
    `G_rho*` implementation based on a Wang-Chang-equivalent weighted
    risk set.
5.  The Zhao et al. supplement available during the original chat
    contains simulations/residual diagnostics but no source code and not
    enough formulas by itself to reconstruct the exact test. If the full
    paper becomes available, add a separate implementation and tests.
6.  Preserve the
    [`ss_rcif()`](https://johnmuschelli.com/recurSurvTests/reference/ss_rcif.md)
    `cause_weighting` sensitivity option. The printed Equation 15 in the
    2023 paper is potentially non-additive under literal use.
7.  Run
    [`roxygen2::roxygenise()`](https://roxygen2.r-lib.org/reference/roxygenize.html)
    and `devtools::check()` after changes whenever R is available.

Public functions should retain roxygen2 documentation and references.

## Manuscript and vignette examples

The package warns (class `recurSurvTests_inference_warning`) when the
smallest group has fewer than 15 subjects (`recurSurvTests.min_arm`) and
when an effective-df reference (`"jackknife_df"`, the default, or
`"hc0_df"`) has `nu_hat < 20` (`recurSurvTests.min_nu`). Toy examples
trigger both.

- Any new example in `vignettes/jss-manuscript.qmd` that uses the
  default `inference` must not print these warnings. Set
  `options(recurSurvTests.min_nu = 0)` in the hidden setup chunk, next
  to the existing `options(recurSurvTests.min_arm = 0)`, e.g.
  `options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)`.
- Apply the same rule to `README.qmd` and other vignettes, or pass
  `inference = "asymptotic"` explicitly.
- Do not silence the warnings inside package code or tests other than
  through these options (tests already set them in
  `tests/testthat/setup-options.R`).

## Current status (read before manuscript work)

`docs/codex-next-steps.md` is the task list. Its section “Changes made
outside Codex” lists changes made by others since your last session
(code, simulations, manuscript wording). Read it before editing, and do
not revert those changes.
