# Public recurrent-event data sets: agreement with published results and other software

`Rscript data-raw/benchmark-datasets/analyse.R` (run from the package root;
about 2.5 minutes on one core, seeded) writes `results.csv`. It has one row
per dataset and quantity, with columns `recurSurvTests`, `reference`,
`reference_source`, `agreement` and `note`.

## Data sets and conversion

| Data set | Source | Subjects | Comparison | Notes |
|---|---|---|---|---|
| `bladder1` | `survival::bladder1` | 118 | placebo / pyridoxine / thiotepa | all recurrences; deaths (status 2, 3) treated as censoring |
| `bladder2` | `survival::bladder2` | 85 | placebo / thiotepa | WLW subset: follow-up **stops at the 4th recurrence** |
| `cgd` | `survival::cgd` | 128 | rIFN-g / placebo | serious infections |
| `readmission` | `frailtypack::readmission` | 403 | sex (also chemo, Dukes) | death (109 subjects) ends follow-up |

Each data set comes in counting-process `(start, stop]` form. It is converted
to the package's long gap format as follows:

- `gap = stop - start` and `status = 1` for a recurrence, 0 otherwise. The
  script checks that each `start` equals the previous `stop`, so the
  intervals are contiguous.
- Deaths end follow-up and censor the current gap.
- If a subject's last row ends in a recurrence (13 subjects in `bladder1`,
  19 in `bladder2`, 1 in `cgd`), the script adds a terminal censored gap of
  length 0. The follow-up after the last event is zero, so that last gap is
  complete and counts towards `m*`. This is the convention of Wang & Chang
  (1999), the convention of Huang & Chen (2003, Section 2, where the last gap
  is `T_(M)^+ = C - sum T_(j)`), and the one `survrec::Survr()` requires.
- Two `bladder1` subjects have no follow-up at all (one gap of length 0,
  censored). They are kept, because Huang & Chen count all 118 subjects, and
  they do not change any curve or Cox estimate. `wc_aft()` needs positive
  used gaps, so for the AFT rows only these subjects are dropped.
- For `reda::mcf()`, which needs follow-up to end strictly after the last
  event, each zero-length terminal gap is moved 1e-6 time units later.

## What matched

**Published results: Huang & Chen (2003), Table 2 (`bladder1`).** This is the
only published gap-time analysis of these data that could be checked against
paper text available locally (`pubs/A_1025892922453.pdf`, page 301; the signs
were read from the rendered page because the text layer drops minus signs).
Huang & Chen's `beta-hat` is a Cox model fitted to the used gaps with weights
`1/S_i` (here `S_i = m*`) and a model-free sandwich variance. That is the
estimand of `wc_coxph()`.

- The data match the paper's description exactly: 118 subjects
  (48/32/38 by arm), 189 recurrences in 62 subjects, and 23, 11, 8, 4, 8, 1,
  1, 3, 3 subjects with 1 to 9 recurrences.
- With Breslow ties (the package default), all 16 values match to the
  printed three decimals: the `wc_coxph()` estimates and robust SEs for
  pyridoxine, thiotepa, initial number and initial size, and the same for
  `wc_coxph(gaps = "first")` against `beta-hat_(1)`. For example, thiotepa
  -0.5309 (SE 0.3056) against the printed -0.531 (0.306).
- Huang & Chen's two naive comparators, an unweighted Cox model on all gaps
  and an unweighted Cox model on the used gaps (both with `cluster(id)` in
  `survival::coxph`), match 7 of 8 printed values. The eighth, pyridoxine in
  `beta-tilde_b`, has the right magnitude but the opposite sign (0.037 here,
  -0.037 printed). Because every other entry matches, this is probably a sign
  error in the printed table. It is not a package quantity.
- With Efron ties the values move by up to 0.011 (flagged `close` or
  `differs`), which indicates that Huang & Chen used Breslow ties.

**Software references (all four data sets), all exact:**

- `wc_surv()` matches `survrec::wc.fit()` to within 3.3e-16 and
  `newTestSurvRec::WC.fit()` to within 5e-9. `newTestSurvRec` rounds its
  curve to 8 decimals.
- `psh_surv()` matches `survrec::psh.fit()` exactly, and the pooled KM from
  `survival::survfit()` to within 1e-15. The PSH and pooled-KM medians are
  identical.
- The `wc_logrank(rho = 0, inference = "asymptotic")` chi-square equals the
  robust (cluster) score test, `rscore`, of `survival::coxph()` on the used
  gaps with weights `1/m*`, `cluster(id)` and Breslow ties. The used gaps were
  built independently in the script. The Luo-Huang `G_0*` statistic is that
  weighted Cox score at beta = 0, and its variance is the cluster sandwich.
  This is a new cross-check, beyond the vignettes, of both the score and the
  variance.
- `wc_coxph()` gives the same estimate and robust SE as a manual
  `survival::coxph()` with `1/m*` weights and `cluster(id)`. This only
  confirms the used-gap and weight construction, because `wc_coxph()` calls
  `coxph()`.
- The `wc_aft()` Gehan estimates match an independent minimisation of the
  same weighted Gehan loss: `quantreg::rq()` on all pairs of gaps, with an L1
  pseudo-observation in the style of Jin et al. (2003). They agree to 1e-6 for
  one covariate (four data sets) and for the four-covariate `bladder1` model.

## What differs, and why

- **Different estimands (context rows, not agreement checks).**
  - `reda::mcfDiff.test()` compares calendar-time mean cumulative functions,
    not gap-time survival (see `docs/chat-context.md`).
  - A gamma-frailty `coxph` gives a subject-conditional hazard ratio.
  - An unweighted all-gaps `coxph(cluster(id))` is the Lee-Wei-Amato
    marginal model, which lets subjects with many events dominate and
    includes the terminal censored gaps. Huang & Chen show it is biased for
    the marginal gap hazard.
  - The pooled-gap `survdiff` and the first-gap `survdiff` are different
    tests.
- **readmission: the informative number of gaps matters.** The pooled-gap
  log-rank test gives p = 7.8e-5 for sex. `wc_logrank()` gives p = 0.096
  (jackknife 0.097, permutation 0.101) and the first-gap test p = 0.12.
  The naive Cox log HR (female vs male) is -0.39, against -0.24 for the
  WC-weighted model. Patients with many readmissions, and so short gaps, are
  over-represented in the pooled analysis.
- **cgd: the methods agree.** The naive and WC-weighted log HRs are -1.086 and
  -1.086; the WC log-rank p is 0.0009 (permutation 0.002). The arms differ so
  much that the weighting does not change the conclusion. The WC median gap is
  not reached in the rIFN-g arm.
- **bladder1, placebo vs thiotepa.** The `wc_logrank()` p is 0.25 for every
  reference (asymptotic, jackknife and permutation agree). The permutation
  `wc_maxcombo_test()` p is 0.093, because its late-weighted components pick
  up a difference late in the gap-time scale. The WC median gaps (placebo
  15, pyridoxine 42, thiotepa 26 months) are much longer than the pooled-KM
  medians (9, 6, 17), because frequent recurrers dominate the pooled curve.
- **bladder2 violates the WC censoring assumption.** Follow-up stops at the
  4th recurrence, so censoring depends on the gap times. Its estimates are
  close to the `bladder1` placebo-vs-thiotepa ones (log HR -0.341 against
  -0.338), but `bladder1` is the version to analyse.
- **readmission counts.** There are 199 subjects without a readmission, while
  Louzada et al. (2017) state 200 (49.6%). Since 199/403 = 49.4% and
  200/403 = 49.6%, either the paper's count or the frailtypack copy is off by
  one subject. Louzada et al.'s "861 readmissions" is the number of rows; the
  data have 458 readmissions.

## Unverified or not available

- **cgd:** I could not verify any published Wang-Chang, Huang-Chen or
  Luo-Huang gap-time analysis from local paper text or a web search. All its
  rows use software references only.
- **readmission:** Gonzalez et al. (2005) report a frailty-model HR for men
  of 1.52. That figure is cited secondhand from Louzada et al. (2017, p. 2007)
  and was not checked against Gonzalez et al. It is also a conditional
  estimand, so no agreement flag is given. Louzada et al.'s own estimates
  (Table 2) are for a zero-recurrence-adjusted rate model, a different
  estimand; their table was not transcribed.
- No published p-value is available for `wc_logrank()`, `wc_logrank_k()`,
  `wc_maxcombo_test()` or the `wc_aft()` bootstrap SE on these data. Those
  rows are flagged `no_reference`.
- Huang & Chen's model-based SE (`SE_MB`) is not implemented in the package
  and was not compared.

## Agreement flags

- `exact`: within 1e-8 of a reference computed in the script (1e-7 for the
  8-decimal `newTestSurvRec` output, 1e-6 for the rq and rscore checks).
- `printed_precision`: equals the published value when rounded to the
  printed 3 decimals.
- `close` / `differs`: within / beyond 0.01 of the printed value.
- `sign_only`: the magnitude matches the printed value but the sign does not.
- `context_*`: a different estimand or method, shown for interpretation only.
- `no_reference`: nothing to compare against.

## References

Huang Y, Chen YQ (2003). Marginal regression of gaps between recurrent
events. *Lifetime Data Analysis*, 9, 293-303.

Jin Z, Lin DY, Wei LJ, Ying Z (2003). Rank-based inference for the
accelerated failure time model. *Biometrika*, 90, 341-353.

Louzada F, Macera MAC, Cancho VG (2017). A gap time model based on a
multiplicative marginal rate function that accounts for zero-recurrence
units. *Statistical Methods in Medical Research*, 26, 2000-2010.

Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent survival
function. *JASA*, 94, 146-153.

Byar DP (1980). The Veterans Administration study of chemoprophylaxis for
recurrent stage I bladder tumors. In *Bladder Tumors and Other Topics in
Urological Oncology*, Plenum, 363-370.
