# Small-sample correction for the Luo-Huang WRS rank tests

Exploratory study, 2026-12-14. Code is in `data-raw/exploratory/small-sample/`:

| File | Role |
|---|---|
| `engine.R` | Fast WRS score. Matches `wc_logrank_k()` exactly for rho = 0 and 1. |
| `gen.R` | The PSG-shaped generator from `data-raw/wc-logrank-k-validation-simulation.R`, with options added. |
| `calib.R` | Calibration of the candidate corrections. |
| `calib-df.R` | Effective-df study. |
| `summarize.R` | Summarises the runs. |
| `results/` | Raw outputs. |

All designs below use the null: identical arms, frailty lognormal SD 0.55,
burst/recovery states, 360--480-minute windows, 30-second epochs.

## 1. What is wrong

### 1a. Correction candidates (`calib.R`)

Rejection % at alpha = 0.05.

| Design | rho | HC0 chi-sq (current) | HC1 | HC0 + F(n-K) | Group-centered Welch | Jackknife | Jackknife + F(n-K) | Sign-flip bootstrap | Studentized permutation* |
|---|---|---|---|---|---|---|---|---|---|
| K=3, 30/45/60 (4000 reps) | 0 | **6.90** | 6.75 | 6.38 | 7.92 | 6.93 | 6.60 | 7.10 | 4.55 |
| | 1 | 5.08 | 4.88 | 4.72 | 5.85 | 5.45 | 4.95 | 4.82 | 4.42 |
| K=3, 60/90/120 | 0 | 6.00 | 6.00 | 5.75 | 6.50 | 6.05 | 5.75 | 5.95 | 3.95 |
| K=3, no frailty | 0 | 4.80 | 4.55 | 4.30 | 5.75 | 5.35 | 4.75 | 4.75 | 4.00 |
| 7 vs 21 (4000 reps) | 0 | **7.30** | 6.65 | 5.42 | 10.75 | 7.42 | 5.95 | 7.80 | 4.30 |
| | 1 | 5.47 | 4.78 | 4.03 | 8.40 | 5.92 | 4.62 | 5.75 | 4.78 |
| 14 vs 14 | 0 | **9.30** | 8.60 | 7.45 | 10.50 | 9.00 | 7.40 | 9.30 | 4.65 |
| | 1 | 6.85 | 6.50 | 5.70 | 7.75 | 7.10 | 6.10 | 6.85 | 5.25 |
| 30 vs 90 | 0 | 5.90 | 5.70 | 5.45 | 6.45 | 5.70 | 5.35 | 5.85 | 3.60 |

\* The permutation test uses B = 199 and the rule `p < .05`. Its exact size
is therefore 9/200 = **4.5%**; it is exact under this exchangeable null.
Except where stated, each row uses 2000 replicates, so the MCSE is about 0.5
percentage points.

### 1b. Variance bias versus variance noise

The ratio of mean estimated variance to the empirical Var(G) shows how much
of the problem is bias:
- HC0: 0.96 (K=3), 0.90 (7/21), 0.82 (14/14).
- Jackknife: 1.00--1.06.

So the jackknife removes the bias. **Yet the jackknife Wald test still
over-rejects (6.93% for K=3).**

The kurtosis of G is about 3, so G itself is normal. The remaining problem is
that the variance estimator is noisy.

### 1c. Mechanism

**Over-rejection appears only for rho = 0 with frailty.** It disappears with
rho = 1 or with no frailty.

At rho = 0, late event times keep full weight. Only a few subjects are still
at risk there: those with long gaps, that is, a large frailty scale. Those
few subjects dominate the subject contributions psi_i:
- the median kurtosis of psi is 6.6 at rho = 0, against 3.5 at rho = 1, for
  K=3;
- it is 8.5 at rho = 0 for 30/90.

The sandwich is a sum of n terms, but it behaves like a chi-square with far
fewer degrees of freedom. The estimated effective df is about 47 of 135
subjects for K=3, rho = 0, against about 120 for rho = 1.

This is the familiar t-versus-z problem with an estimated df, not a
leverage bias. That is why HC1, CR2-style scaling and the jackknife alone do
not fix it.

Two further results:
- **Group-centered (Welch) covariances are worse.** They add estimation
  noise.
- **The sign-flip wild bootstrap does not help.** With fixed psi, it
  reproduces the HC0 reference.

## 2. Proposed correction: effective-df F reference ("JK-nuF")

Let c_i be the subject's contribution to the variance estimate, so that
V = sum_i c_i c_i'. Options:
- HC0: c_i = psi_i / n.
- Jackknife: c_i = sqrt((n-1)/n) (G_(-i) - mean G_(-))

Match V to a scaled Wishart(nu, Sigma/nu). Under that model,
E||V - Sigma||_F^2 = (tr Sigma^2 + (tr Sigma)^2) / nu. This gives

    nu_hat = (tr(V^2) + tr(V)^2) / sum_i || c_i c_i' - V/n ||_F^2

For normal psi, nu_hat is approximately n.

Refer the Wald statistic T^2 = G' V^{-1} G, with q = K - 1, through the
Hotelling transformation:

    T^2 (nu_hat - q + 1) / (nu_hat q) ~ F(q, nu_hat - q + 1)

`calib-df.R`, 3000 reps per design:

| Design | rho | HC0 chi-sq | HC0 + nu-F | **Jackknife + nu-F** | Jackknife + F(n-K) | median nu_hat |
|---|---|---|---|---|---|---|
| K=3, 30/45/60 | 0 | 6.90 | 5.30 | **5.27** | 6.47 | 44 |
| | 1 | 5.10 | 4.37 | **4.83** | 4.93 | 119 |
| 30 vs 90 | 0 | 5.97 | 5.03 | **4.93** | 5.47 | 30 |
| | 1 | 4.90 | 4.30 | **4.37** | 4.60 | 54 |
| 7 vs 21 | 0 | 7.57 | 4.67 | **5.63** | 6.20 | 15 |
| | 1 | 5.57 | 2.83 | **4.30** | 4.83 | 16 |
| 14 vs 14 | 0 | 8.33 | 6.90 | 6.73 | 6.67 | 20 |
| | 1 | 5.70 | 5.13 | 5.30 | 5.17 | 39 |

| K=3, 60/90/120 | 0 | 5.97 | 5.00 | **4.87** | 5.67 | 76 (of 270) |
| | 1 | 4.60 | 4.47 | **4.53** | 4.53 | 236 |

Doubling n only moves HC0 from 6.9% to 6.0%. The effective df for rho = 0
stays at about 28% of n, so the excess size shrinks slowly with sample
size. The nu-F reference fixes it at both sample sizes.

### Recommendation

**Default analytic test: jackknife variance with the effective-df F
reference.**
- It removes the documented K-group excess: 6.9% falls to 5.3%.
- It fixes the unbalanced two-group design: 5.97% falls to 4.93%.
- It is not conservative at rho = 1.
- Cost: n refits of a matrix operation. That is cheap once the engine is
  sort-based.

**HC0 + nu-F** is a cheaper fallback with no refits. It can be conservative
for small, unbalanced samples (2.83% at 7/21, rho = 1).

**Below about 30 subjects, or when nu_hat < about 20: use studentized
permutation.**
- It was exact in every design here, including 14 vs 14, where both
  analytic versions still reach 6.7--6.9%.
- Studentization keeps it asymptotically valid when the arms differ in
  frailty spread or censoring (Pauly, Brunner & Konietschke 2015 *JRSS-B*
  77:461; Brendel et al. 2014 *SJS* 41:742).
- **This study did not check validity when the arms are not exchangeable.**
  The Behrens-Fisher design in roadmap 1d still has to be run.

**Report nu_hat** next to every p-value. A small nu_hat relative to n says
the test is driven by a few subjects. That is useful information in its own
right for dense PSG data.

### HPC results (2026-12-16)

Source: `data-raw/wc-logrank-k-diagnostics/results.csv` (5,000 replicates
per design, B = 999), `data-raw/wc-logrank-power/results.csv` (80 cells) and
`data-raw/wc-compare-validation/results/`.

- **The jackknife default holds.** At rho = 0, the K = 3 designs gave
  4.8–5.7% (chi-square 5.4–6.9%). 7 vs 21 with equal frailty spread gave
  5.7% (chi-square 7.5%); 30 vs 90 gave 5.1% (6.1%). The power-study nulls
  gave 4.7–6.5% (5.2–8.2%). The one cell whose confidence interval excludes
  5% is K = 3 at 60/90/120: 5.7% (5.1–6.4%).
- **Power cost.** The jackknife's power was about 4% lower than the
  chi-square test's on average (rho = 0), concentrated at 25 subjects per
  group (19.2% vs 22.1%), where the chi-square test's size is 6.5–8.2%.
- **Permutation is exact only for exchangeable arms.**
  - Exchangeable arms: 4.5–5.4%.
  - Unequal frailty spread with the small spread in the small arm: 3.4%
    (conservative).
  - Large spread in the small arm: 11.6%, worse than the jackknife (9.2%)
    and HC0-df (7.6%). Plain (unstudentized) permutation gave 24%.
  - That design is the one remaining failure, and it shrinks with n: at
    28 vs 84 the jackknife gives 5.7% and permutation 6.5%.
- **Comparison tests.**
  - Late-weighted and supremum statistics (FH(0,1), KS, MaxCombo) are fine
    with permutation when the arms are exchangeable (4.9–5.4%).
  - They fail badly under unequal frailty spread: 29%, 56% and 29% at 7 vs
    21; still 13.5%, 21% and 13% at 28 vs 84.
  - The integrated statistics stay close to nominal in that design: RMST
    (permutation 9.3% → 5.5%; jackknife 8.3% → 5.3%), CvM (6.7% → 5.5%),
    L2 and the integrated difference (about 9% → 5.6–5.8%).
  - So `wc_curve_test()` now defaults to `statistic = "cvm"`.
- **Frailty test (2,000 replicates).** `gap_frailty_test()` gave 5.85% and
  4.5% at 20 subjects and 5.05% and 4.95% at 60 (overdispersion, area), with
  100% power. The old subject bootstrap gave 19.6–21.5%.
- **Quantile regression (1,000 replicates).** `wc_quantreg()` coverage was
  94.4–95.7%, with bias at most 0.021 in magnitude. The unweighted fit had
  bias 0.012–0.032. Its SD was 14–30% larger at tau = 0.25 and 0.5 but about
  10% smaller at tau = 0.75, so the weighting buys bias reduction, not
  precision. 4 of 1,000 fits at n = 40, tau = 0.75 had non-finite estimates;
  they are now returned as `NA` and excluded from bias and SD
  (`n_nonfinite` in the summary, re-summarised by
  `data-raw/wc-quantreg-validation/summarise.R`).

### Weighted Cox and proportional-hazards checks (run 5, 2026-12-16)

Source: `data-raw/wc-regression-validation/results-2000-{60,120}-999-14-summary.csv`
(with `-raw.rds`). Run locally on 14 cores (about 18 min at 60 subjects,
85 min at 120) after the HPC jobs stalled on the positive-stable frailty
tail; each subject is capped at 1,000 completed gaps (`WC_REG_MAX_GAPS`).
The cap touched 0% of PH-none and PH-gam replicates, 20% / 37% of PH-PS
(n = 60 / 120), and at most 5 subjects in any replicate. Given the frailty,
gaps form a renewal process, so the cap only drops later gaps of extreme
subjects; WC weights each subject equally, so their contribution is
unchanged. 2,000 replicates per cell, B = 999, no errors; MC SE about 0.5
points for sizes.

`wc_coxph()` estimation (truth is the WC marginal log HR):

| Design | n | Truth | Mean (WC) | SD | Mean SE | Wald cover | Mean (unweighted) | SD (unweighted) |
|---|---|---|---|---|---|---|---|---|
| PH-none | 60 | 0.5 | 0.503 | 0.144 | 0.135 | 93.6% | 0.503 | 0.107 |
| PH-none | 120 | 0.5 | 0.502 | 0.104 | 0.099 | 93.5% | 0.503 | 0.077 |
| PH-PS | 60 | 0.4 | 0.405 | 0.208 | 0.194 | 93.4% | 0.260 | 0.644 |
| PH-PS | 120 | 0.4 | 0.405 | 0.146 | 0.141 | 94.0% | 0.225 | 0.549 |

- `wc_coxph()` is unbiased in both designs. The sandwich SE is 3–7% below
  the Monte Carlo SD, giving Wald coverage of 93.4–94.0%.
- Without frailty the unweighted gap-level Cox fit is about 25% more
  precise (same target). Under PS frailty it targets a size-biased quantity
  (mean 0.23–0.26 against WC truth 0.4) and its SD is 3–4 times larger,
  driven by subjects with hundreds of gaps.

`wc_ph_test()` rejection % at 0.05 (score process with Gaussian / Rademacher
multipliers; Schoenfeld with KM / log time; naive `cox.zph` on the
unweighted fit):

| Design | n | SP Gauss | SP Rade | Sch KM | Sch log | naive zph |
|---|---|---|---|---|---|---|
| PH-none | 60 | 6.6 | 7.2 | 8.2 | 6.7 | 4.9 |
| PH-none | 120 | 6.0 | 6.7 | 6.7 | 5.5 | 5.3 |
| PH-PS | 60 | 6.7 | 7.6 | 7.8 | 6.3 | 83.0 |
| PH-PS | 120 | 6.6 | 6.8 | 7.1 | 6.7 | 88.9 |
| PH-gam (mild violation) | 60 | 9.3 | 10.0 | 10.2 | 10.8 | 29.1 |
| PH-gam (mild violation) | 120 | 11.8 | 12.0 | 13.8 | 14.2 | 35.9 |
| NPH-cross | 60 | 98.9 | 99.2 | 99.3 | 99.6 | 96.6 |
| NPH-cross | 120 | 100 | 100 | 100 | 100 | 98.8 |
| NPH-fade | 60 | 68.7 | 69.8 | 52.9 | 47.9 | 89.6 |
| NPH-fade | 120 | 93.5 | 93.8 | 80.4 | 71.9 | 93.2 |

- The question run 5 was meant to settle: the excess size of `wc_ph_test()`
  is real but modest. Under the null it is 6.3–8.2% at 60 subjects and
  5.5–7.1% at 120. The Gaussian score process and log-time Schoenfeld are
  closest to nominal; KM-time Schoenfeld is the most liberal at n = 60.
- Frailty does not inflate the WC checks (PH-PS is close to PH-none). The
  naive `cox.zph` on the unweighted fit rejects 83–89% under PS frailty even
  though the WC marginal model is PH, so it is not a usable check here.
- Power: the score process is clearly better against the fading effect
  (69% → 94% vs 48–53% → 72–80% for Schoenfeld); all tests detect crossing
  hazards.
- A small-sample correction for the PH checks (e.g. a jackknife variance for
  the score process) would remove the last 1–2 points but is low priority;
  the default `method` should stay the score process.

### Informative gap counts, cure fraction and informative dropout (local runs, 2026-12-18)

**Informative gap counts with an episode trend**
(`data-raw/wc-aft-informative-counts/`; 1,000 null and 400 alternative
datasets per cell, B = 200 refits)

- Design: as `data-raw/wc-aft-check`, but follow-up is scaled by
  exp(0.5 (Z - 2)), so the gap count grows with Z (mean 3.0-7.4 gaps), and
  log T_ij = 4 - Z + kappa (j - 1) + eps, with kappa = 0, 0.2 or 0.4.
- Mean coefficients:
  - all gaps: -1.00 at kappa = 0, and -0.93 to -0.89 at kappa > 0;
  - first gaps: -1.01 to -1.00 in every cell.
- The residual checks did not react. All-gap and first-gap functional-form,
  global and standardized checks rejected 1.0-9.2% at kappa > 0, against
  1.8-8.6% at kappa = 0.
- `wc_ph_test()` rejected 53-91%; the log-normal AFT null is not
  proportional hazards.
- Conclusion: the all-gap versus first-gap comparison suggested by Huang, Luo
  and Follmann works through the coefficients, not the checks.

**wc_logrank() with a cure fraction** (`data-raw/wc-logrank-cure/`; 2,000
datasets per cell, B = 499 permutations)

- Design: two arms, log-normal gaps with frailty (rho = 0.5), follow-up
  U(20, 60), and 40, 100 or 200 subjects.

| Scenario | jackknife rho=0 | permutation rho=0 | jackknife rho=1 |
|---|---|---|---|
| no cure | 4.4-7.4 | 4.2-5.2 | 4.3-5.5 |
| 20% cure, both arms | 4.5-6.0 | 3.9-5.0 | 4.5-5.5 |
| cure 10% vs 30% | 29.6-85.2 | 26.9-84.4 | 22.7-73.0 |
| equal cure, B gaps x1.5 | 10.1-30.9 | 9.8-30.1 | 14.9-54.5 |
| both | 49.8-99.2 | 47.7-99.2 | 53.9-99.5 |

- An equal cure fraction does not hurt size.
- A difference in cure fraction alone changes the WC target, so rejection
  there is power.
- rho = 1 has more power for gap effects under a cure fraction.

**Informative dropout** (`data-raw/wc-dropout/`; 1,000 datasets per cell)

- Design: dropout rate u_i^alpha / 60, where u_i is the gap-scale frailty;
  about half of subjects drop out.
- alpha = 0:
  - the WC curve is unbiased (absolute bias at most 0.003);
  - normal 95% pointwise intervals cover 95.2-99.2%, conservative at the
    25th percentile.
- alpha = 1: bias -0.024 to -0.032 at the 75th percentile, coverage
  90.7-92.9%.
- alpha = 2: bias -0.064 to -0.072, coverage 69.9-81.4%.
- alpha = -1: bias +0.013 to +0.019.
- Tests:
  - alpha = 2 in one arm only: size 13.1-20.7% (rho = 0 jackknife), and a
    1.25-fold effect is masked (5.0-6.4% vs 17.2-31.9%);
  - alpha = 1 in one arm: size 5.8-6.1%;
  - alpha = 1 in both arms: size 5.3-6.0%.

### Interval band coverage under the alternative (local run, 2026-12-22)

(`data-raw/interval-band-check/`; the late-difference alternative of
`data-raw/other-tests-validation/` interval block, 400 datasets per cell,
B = 199; for every miss, where along gap time the band first missed.)

| Inference | n per arm | frailty | all times | times t <= 2 | times with true S_1 >= 0.05 | median first-miss t | median true S_1 there |
|---|---|---|---|---|---|---|---|
| asymptotic | 20 / 50 / 100 | none | 72.0 / 82.8 / 88.8 | 87.2 / 91.5 / 93.2 | 92.0 / 93.2 / 94.5 | 2.15 / 2.05 / 1.52 | 0.010 / 0.013 / 0.047 |
| permutation | 20 / 50 / 100 | none | 71.8 / 83.0 / 87.0 | 85.0 / 91.8 / 93.8 | 89.5 / 94.2 / 95.2 | 1.94 / 2.13 / 2.10 | 0.017 / 0.010 / 0.011 |
| asymptotic | 20 / 50 / 100 | 0.5 | 90.0 / 95.0 / 94.0 | 92.2 / 95.2 / 94.5 | 90.0 / 95.0 / 94.0 | 0.37 / 0.64 / 0.26 | 0.71 / 0.50 / 0.79 |
| permutation | 20 / 50 / 100 | 0.5 | 94.8 / 94.8 / 95.0 | 96.2 / 94.8 / 95.2 | 94.8 / 94.8 / 95.0 | 0.62 / 0.13 / 0.08 | 0.51 / 0.88 / 0.92 |

- **Without frailty the misses are in the far tail.** Group B's true
  survival is about 1% where the band first misses (the hazard is 2.5 times
  higher after t0 = 0.5, so S_1(3) = 0.001); the estimated S_1 was exactly 0
  at the first miss in 13-40% of the missed datasets. Restricted to times
  where S_1 >= 0.05, coverage is 92.0-95.2% (89.5% for permutation at 20
  per arm). The JHPCE shortfall (69.9-89.4%) is a tail effect: the band's
  standard error collapses where one group has almost no subjects left.
- **With frailty** the band holds (94.0-95.0%) except the asymptotic
  reference at 20 per arm (90.0%, misses early, where S_1 is about 0.7);
  permutation, the default, held 94.8-95.0%.
- Advice (added to `?wc_interval_test`): choose `tau` inside the bulk of
  both groups' data; the band is not reliable where either group's
  survival is near zero.

### Contrast, RMST and quantile interval coverage (JHPCE, 2026-12-22)

(`data-raw/ci-coverage-extra/results-2000-499-summary.csv`; 2,000 datasets
per cell, B = 499 subject-bootstrap draws; lognormal gaps with subject
random effect variance rho in {0, 0.5}, follow-up U(2, 10), 25, 50 or 100
subjects per arm, null and AFT shift 0.5.)

- **WC intervals hold their level.** Pointwise contrast intervals
  (difference, ratio, log ratio at S_0 about 0.75, 0.50, 0.25) covered
  92.3-95.2%; the simultaneous band covered all three times jointly in
  92.2-96.2%; RMST (tau = 3) 91.8-95.3%; quantiles 91.6-95.2%. The low end
  is at 25 subjects per arm (RMST 91.8-93.7%, quantiles 91.6-94.0%); at 100
  per arm every WC interval covered 93.2-95.2%.
- **PSH intervals cover their own target, not the WC marginal.** With
  rho = 0 (uninformative counts) PSH and WC coincide (91.5-95.3%). With
  rho = 0.5, PSH intervals covered the WC marginal RMST in only 0.7-60.1%
  and quantiles in 1.5-71.0% of datasets, against 88.5-93.1% and
  80.4-94.2% for their own pooled limit.
- Ratio contrasts have a mean bias up to 0.15 (S_1 / S_0 at S_0 = 0.25 is
  skewed); coverage is unaffected.
- `recurrent_surv_contrast_ci()`, `recurrent_surv_rmst_ci()` and
  `recurrent_surv_quantile_ci()` had no simulation evidence before this run.

### Dense-data structures (JHPCE and local, 2026-12-22)

(`data-raw/dense-structures/{drift_window,alternating,multi_night}/results-1000-500-999-summary.csv`;
1,000 null and 500 alternative datasets per cell, 30 subjects per arm,
999 permutations; 30-second epochs. Heavy tails and terminal events are in
the section above.)

- **Drift with unequal recording windows** (all cells are nulls: the same
  process in both arms; the median gap drifts by log 2 or log 3 over 8 h;
  arm B windows 1, 1.5 or 2 times arm A's):
  - no drift: every test 3.5-6.5%;
  - drift, equal windows: 3.3-7.3% (the 7.3% is drift log 3 with frailty);
  - drift, unequal windows: 98.3-100% without frailty and 12.6-67.8% with
    frailty SD 0.5, for every test;
  - after `wc_truncate_window("common")`: 3.8-5.9%, and 7.2% in the drift
    log 3, equal-window, frailty cell.
  - Reading: with drift, the WC curve averages gaps over each subject's
    window, so arms with different windows have different WC curves even
    though the process is the same. The rejection is correct for the WC
    estimand but is not a treatment difference. Truncating to a common
    window removes it. This is the strongest argument for
    `wc_truncate_window()` with PSG data whose recording lengths differ by
    arm.
- **Alternating sleep/wake bouts** (bouts defined as in `newcastle_bouts`;
  null, fragmented-wake null with fewer bouts in arm B, and sleep bouts
  x 1.25; first bout x 1 or 2.5): null size 3.2-5.9% for every test and
  every analysis (all bouts, dropping the first bout, the last bout or
  both); power 30.2-40.6%. Dropping the structural first bout costs a
  little power (30.2-38.8% against 34.0-40.6%) and does not change size.
- **Several nights per subject** (2-3 nights, night effect SD 0.25 or 0.5):
  - pooled per subject (nights concatenated, clustering kept): 4.0-5.8%;
  - one random night per subject: 4.5-5.8%;
  - each night as its own subject (clustering ignored): 13.3-20.7% under
    the null;
  - power at gap scale x 1.25: pooled 20.8-31.0%, one night 16.6-29.4%.
  - Reading: nights of one subject must stay in one subject's history (or
    be reduced to one night); treating nights as subjects is
    pseudo-replication.

### Choosing rho after a frailty test (local run, 2026-12-31)

(`data-raw/two-stage-rho/results-summary.csv`; laptop, 5 cores, 64 min.
Generator of `data-raw/calibration-open-issues/simulate.R`: renewal
lognormal gaps with subject frailty, both arms sharing one WC curve under the
null. 1,000 null datasets per cell, 500 under the alternative; gate tests use
199 renewal draws; all tests are `wc_logrank()` with the jackknife_df
reference.)

- Cells: frailty SD 0, 0.3, 0.55, 1 in both arms at 10, 14, 30 subjects per
  arm; SD 1 vs 0 at 14v14 and 7v21; alternative mult_B = 1.5 at SD 0 and
  0.55, 14 and 30 per arm.
- Procedures (rejection at 5%):

  | Procedure | Null | Alternative | Chose rho = 1 |
  |---|---|---|---|
  | Always rho = 0 | 3.7–8.9 (6.9–8.9 at SD 1) | 31.6–58.4 | – |
  | Always rho = 1 | 3.2–6.3 | 35.8–88.6 | – |
  | Pooled gate, p < 0.05 | 3.7–6.3 | 35.8–70.4 | 4–5 (SD 0); 22–40 under the alternative without frailty |
  | Pooled gate, p < 0.20 | 3.4–6.3 | 35.8–81.8 | 21–22 (SD 0) |
  | Within-arm gate, either p < 0.05 | 3.8–6.2 | 35.8–61.0 | 9.8–10.5 (SD 0); 64.5–93.5 (SD 0.3); 98.8–100 (SD ≥ 0.55) |
  | Within-arm gate, either p < 0.20 | 3.5–6.3 | 35.8–71.2 | 37–39 (SD 0) |

  Monte Carlo SE at most 0.9 points under the null.
- Every gate kept the level. Where the gate misses frailty (SD 0.3), rho = 0
  is not yet liberal; from SD 0.55 the gate almost always fires.
- The pooled gate (ignoring arm) responds to the group difference itself,
  so under an effect without frailty it switches to rho = 1 for a reason
  unrelated to frailty. The within-arm gate does not; it is the procedure
  reported in the manuscript.
- Under this scale shift rho = 1 had more power than rho = 0, so no gate
  beat "always rho = 1". The gate can only pay off when the effect sits in
  long gaps, which rho = 1 down-weights: in the crossing study
  (`wc-logrank-crossing`) rho = 0 had more power than rho = 1 in 12 of
  16 crossing and delayed cells (for example 93.6% against 61.5%), and
  rho = 1 led only in the 4 late-crossing cells, and in the Pareto-tail wake-bout study rho = 1
  had little power. A late-effect alternative was not run with the gate.
- Default: kept at rho = 0 (log-rank convention, power for late and tail
  differences); rho = 1 is recommended when frailty is plausible.

### Non-exchangeable and discrete-epoch nulls (JHPCE, calibration parts 1-2, 2026-12-21)

(`data-raw/calibration-open-issues/results-summary.csv`; 2,000 null and
1,000 alternative datasets per cell, 999 permutations. Arm A is listed
first and is the smaller arm in 7v21 and 14v42.)

- Design: renewal lognormal gaps, log gap = log 10 + log mult + F_i + e_ij,
  with frailty SD s_f and within-subject SD chosen so the marginal gap
  distribution, hence the WC curve, is the same for every s_f. Windows
  U(150, 250) x window ratio (about 11 gaps per subject). Part 1: 23
  non-exchangeable nulls (frailty SD 0 vs 1, window ratio 2:1, or both)
  plus exchangeable reference nulls. Part 2: gaps rounded up to epochs of
  0.05, 0.5 or 1 (median gap 10), frailty SD 0.55, 14 and 30 per arm.

Size (%) at the 5% level:

| Null | LH jk rho=0 | LH perm rho=0 | LH asy rho=0 | LH jk rho=1 | MaxCombo | CvM |
|---|---|---|---|---|---|---|
| exchangeable, no frailty | 3.5-5.0 | 4.2-4.8 | 6.1-7.7 | 3.0-4.1 | 3.4-5.2 | 4.2-4.6 |
| exchangeable, frailty SD 1 | 7.0-8.1 | 5.0-5.1 | 8.8-9.7 | 4.8-5.8 | 4.8-5.6 | 4.2-5.2 |
| frailty SD 1 in A only | 7.3-9.6 | 7.2-10.9 | 9.4-12.4 | 4.6-5.8 | 10.8-19.6 | 4.2-7.4 |
| frailty SD 1 in B only | 3.9-5.0 | 3.0-3.5 | 5.5-6.8 | 2.9-3.8 | 2.6-2.8 | 2.8-3.2 |
| window A longer, no frailty | 3.2-5.3 | 3.7-6.3 | 5.3-7.3 | 2.4-4.5 | 2.8-7.2 | 3.0-5.6 |
| window B longer, no frailty | 7.8-8.2 | 8.5-9.0 | 9.3-9.7 | 3.6-5.0 | 9.2-12.4 | 6.2-6.6 |
| windows differ, frailty SD 1 both | 7.1-8.3 | 4.8-5.2 | 8.6-9.8 | 4.7-5.7 | 4.0-5.4 | 4.2-6.2 |
| frailty in A and windows differ (7v21) | 8.6-8.8 | 10.0-11.2 | 10.8-11.4 | 4.5-5.1 | 19.4-24.8 | 6.4-7.6 |
| epochs none / 0.05 / 0.5 / 1 | 4.7-6.0 | 4.0-5.5 | 6.5-8.5 | 4.0-5.5 | 3.2-6.8 | 3.2-6.6 |

Findings:

- **rho = 1 with the jackknife held 2.4-5.8% in every null cell** of parts
  1-3, exchangeable or not; it is the only option that did.
- **The rho = 0 excess with frailty is not limited to balanced arms.** With
  frailty SD 1 in both arms the jackknife gave 7.0-8.1% at 14v14, 7v21 and
  14v42 (permutation 5.0-5.1%). Open issue 1 (6.5% at 14v14 with SD 0.55)
  is the mild end of the same effect.
- **Permutation protects only exchangeable nulls.** When the small arm has
  the larger frailty spread or the shorter window (fewer gaps per subject),
  rho = 0 permutation reached 7.2-11.2%, as bad as or worse than the
  jackknife. This repeats the Phase 1 Behrens-Fisher finding.
- **MaxCombo** is calibrated under exchangeable nulls (3.4-5.6%) and reaches
  9-25% in non-exchangeable cells, as its help page warns. Its 7.2% in the
  heavy-tail null with frailty is therefore probably chance or specific to
  heavy tails, not a general excess.
- **Discrete epochs do not hurt.** Rounding to epochs of 0.05-1 median-gap
  units gave jackknife size 4.7-6.0% against 5.4-5.7% for continuous times;
  power at mult 1.25 fell slightly with coarse epochs (n = 30: 22.8% none,
  17.3% at res = 1).
- Help pages changed: `?wc_logrank` now recommends rho = 1 when frailty is
  likely, permutation only when the groups can be assumed exchangeable, and
  states the non-exchangeable excess. Defaults unchanged.

### Stratified, trend, TOST and interval tests (JHPCE, 2026-12-21)

(`data-raw/other-tests-validation/results-{stratified,trend,tost,interval}-2000-1000-199-summary.csv`;
2,000 null and 1,000 alternative datasets per cell, B = 199; exponential
gaps with gamma frailty variance theta in {0, 0.5}, follow-up U(2, 8), n
per group or stratum 20, 50, 100.)

- **`wc_stratified_test()`** (3 strata, group confounded with stratum):
  size jackknife 3.9-4.8%, permutation 4.6-5.4%, asymptotic 5.9-8.3%. The
  unstratified `wc_logrank()` rejected 29.6-99.8% under this null, so the
  stratification is needed. Power (n = 50, no frailty): 87.5-89.4% with the
  confounding, 69.9-73.2% against it.
- **`wc_trend_test()`** (4 ordered groups): size jackknife 4.0-5.7%,
  permutation 4.0-5.8%, asymptotic 5.0-7.4%; no power against a U shape
  (jackknife and permutation 3.0-4.8%), as intended; monotone power 60-100% without frailty, 19-69%
  with it.
- **`wc_logrank_k()` 3-df omnibus**, the comparator: size jackknife
  2.9-5.3% without frailty and 6.6-8.0% with it, asymptotic 8.1-13.7%,
  permutation 4.8-5.7%. Same pattern as the two-group rho = 0 test.
  `?wc_logrank_k` now has a calibration section recommending permutation
  when frailty is likely.
- **`wc_tost()`** (margin 15% of the restricted mean, tau = 2): size at the
  margins at most 5.6-5.8% (n = 100, no frailty), 0-3.9% otherwise. Power
  to declare equivalence is low at this tight margin (jackknife): 49.5% at
  n = 100 without frailty, 16.0% with it, 0-4.4% at n <= 50.
- **`wc_interval_test()`** (tau = 3; alternative: hazard x 2.5 after
  t0 = 0.5 only): global size 4.2-6.5%; familywise rate of falsely flagged
  times (t <= t0) 3.2-5.4% under the alternative (under the null it equals
  the global size). The simultaneous band covered the true Delta(t) at
  every grid time in 93.5-95.9% of null datasets, but only 69.9-89.4% under
  the alternative without frailty (92.9-95.1% with frailty). The shortfall
  is in the far tail, where one group's survival is near zero; see
  "Interval band coverage under the alternative" above.

### Power by reference, heavy tails and terminal events (local runs, 2026-12-21)

**Power versus reference distribution** (calibration part 3;
`data-raw/calibration-open-issues/results-part3-summary.csv`; 2,000 null and
1,000 alternative datasets per cell, 999 permutations)

- Design: two equal arms (10, 20 or 50 subjects), equal windows, frailty SD
  0 or 0.55, arm B gaps x 1 (null), 1.25 or 1.5. Size-adjusted power rejects
  when p is below the 5% quantile of p in the matching null cell.
- Size at rho = 0:

| Frailty | jackknife | HC0 | asymptotic | permutation |
|---|---|---|---|---|
| 0 | 4.2-6.0 | 4.6-6.0 | 7.0-8.6 | 4.9-6.1 |
| 0.55 | 5.7-6.5 | 6.5 | 7.9-8.4 | 4.8-5.3 |

- Raw power at rho = 0, gaps x 1.5: 37 / 52 / 74% (jackknife) against
  41 / 60 / 78% (permutation) at 10 / 20 / 50 per arm without frailty;
  26 / 40 / 63% against 22 / 39 / 65% with frailty.
- Size-adjusted power at rho = 0 is close for all four references. At
  gaps x 1.25 they are within about 2 points. At gaps x 1.5 the jackknife
  is 1.4-3.7 points below permutation (no frailty: 33 / 53 / 76% against
  36 / 56 / 78%) and up to 5.6 points below the asymptotic reference. The
  asymptotic reference's higher raw power comes mostly from its size.
- rho = 1 is calibrated (jackknife 4.3-5.5%) and has more power for this
  scale shift (gaps x 1.5, no frailty: 50 / 75 / 98%).
- The jackknife df stays small without frailty (median 12-14 at every n);
  with frailty it grows with n (14 at 10 per arm, 20-24 at 50). Not yet
  explained.
- The frailty rows repeat the balanced-arm, frailty, rho = 0 excess (open
  issue 1): jackknife 5.7-6.5%, permutation 4.8-5.3%.

**Heavy-tailed wake bouts** (`data-raw/dense-structures/heavy_tail/`;
1,000 null and 500 alternative datasets per cell, 30 subjects per arm,
999 permutations)

- Design: wake bout = 1 + Y, Y a 50/50 splice of a uniform body below the
  median and a Pareto tail above it, so the median is the same in both arms
  and only the tail index differs (null 1.5 vs 1.5; alternatives 1.2 and
  1.0 in arm B). Frailty SD 0 or 0.4.

| Cell | LH jk rho=0 | LH perm rho=0 | LH jk rho=1 | MaxCombo | RMST 5 | RMST 30 | CvM | KS |
|---|---|---|---|---|---|---|---|---|
| null, no frailty | 4.0 | 4.9 | 3.6 | 4.3 | 4.2 | 4.5 | 4.3 | 4.2 |
| null, frailty 0.4 | 5.4 | 5.5 | 5.0 | 7.2 | 5.2 | 5.6 | 5.5 | 5.2 |
| alpha_B 1.2, no frailty | 28.2 | 35.4 | 10.6 | 45.0 | 11.8 | 46.4 | 17.0 | 37.4 |
| alpha_B 1.0, no frailty | 57.4 | 69.2 | 19.6 | 84.6 | 17.6 | 85.4 | 45.2 | 77.0 |
| alpha_B 1.2, frailty 0.4 | 13.8 | 13.8 | 6.8 | 26.4 | 7.0 | 22.6 | 7.4 | 22.4 |
| alpha_B 1.0, frailty 0.4 | 34.0 | 38.0 | 12.4 | 63.0 | 9.6 | 51.8 | 14.2 | 53.6 |

- A tail-only difference is late: rho = 1 and the short RMST lose most of
  their power; MaxCombo and RMST at 30 min have 1.5-2 times the power of
  the rho = 0 log-rank-type test.
- MaxCombo rejected 7.2% under the null with frailty (about 3 SE above 5%).
  Compare with the MaxCombo null rows of `data-raw/other-tests-validation/`
  (JHPCE) before treating this as a calibration problem.

**Terminal event correlated with frailty** (`data-raw/dense-structures/terminal/`;
1,000 null datasets per cell, 30 subjects per arm, 999 permutations)

- Design: same gap process in both arms (lognormal, median 15 u days,
  u ~ lognormal(0, 0.6)); death hazard lambda0 HR u^(-gamma), so frail
  subjects (short gaps) die sooner when gamma > 0; arm B death HR 1 or 3;
  about 30% of arm A dies by day 365. Death ends follow-up.

| gamma | HR | died A / B | LH jk | LH perm | MaxCombo | RMST 15 | RMST 45 | CvM |
|---|---|---|---|---|---|---|---|---|
| 0 | 1 | 30 / 30% | 6.4 | 6.1 | 5.4 | 5.6 | 5.1 | 5.7 |
| 1 | 1 | 29 / 28% | 4.9 | 4.1 | 4.0 | 3.9 | 4.6 | 4.2 |
| 2 | 1 | 23 / 24% | 5.7 | 4.6 | 5.2 | 4.7 | 5.1 | 4.8 |
| 0 | 3 | 30 / 66% | 5.4 | 5.2 | 4.6 | 5.3 | 4.7 | 4.5 |
| 1 | 3 | 28 / 60% | 5.3 | 4.6 | 5.2 | 5.6 | 5.1 | 5.6 |
| 2 | 3 | 23 / 45% | 6.2 | 5.8 | 5.6 | 4.4 | 5.1 | 4.5 |

- Every test holds its level (3.9-6.4%), even when arm B dies three times as
  fast and death depends on the frailty. Death ends the window and the WC
  estimator drops the censored last gap, so a terminal event that depends
  on the frailty only, not on the current gap, does not bias the
  comparison. A death hazard that depends on the current gap length was not
  simulated.

### All-gap versus first-gap test (local run, 2026-12-21)

`data-raw/wc-first-gap-test/` (2,000 null / 1,000 alternative replicates per
cell, B = 200 multiplier refits; 133 min on 5 cores). Generator: the
informative-counts design of `data-raw/wc-aft-informative-counts/`,
Z ~ N(2, 1), log T_ij = 4 - Z + kappa (j - 1) + eps_ij, follow-up growing
with Z so gap counts depend on Z, frailty correlation rho in {0, 0.5}, 20%
of subjects with no event. kappa = 0 is the null (exchangeable gaps; the
Cox model is a misspecified working model, so its cells also test that both
fits share one projection). No fit failed.

Null rejection (%) at 5%, n = 50 / 100 / 200 subjects:

| rho | Cox jackknife | Cox multiplier | AFT jackknife | AFT multiplier |
|---|---|---|---|---|
| 0 | 3.6 / 3.7 / 4.4 | 8.2 / 7.6 / 7.6 | 5.1 / 5.0 / 5.5 | 6.9 / 5.7 / 6.1 |
| 0.5 | 2.4 / 3.2 / 3.5 | 7.3 / 7.5 / 6.2 | 3.7 / 3.7 / 4.3 | 5.5 / 5.2 / 5.4 |

Power (%) of the jackknife, n = 50 / 100 / 200:

| kappa, rho | Cox | AFT |
|---|---|---|
| 0.2, 0 | 5.8 / 10.8 / 20.9 | 7.3 / 15.0 / 26.4 |
| 0.4, 0 | 8.0 / 19.2 / 40.7 | 9.5 / 22.6 / 43.5 |
| 0.2, 0.5 | 4.1 / 5.8 / 9.9 | 11.0 / 25.0 / 49.8 |
| 0.4, 0.5 | 5.5 / 13.6 / 22.8 | 14.2 / 39.3 / 70.1 |

Findings:

- The jackknife F reference is the right default: AFT 3.7-5.5%, Cox
  2.4-4.4% (conservative). Referring the jackknife Wald statistic to a
  chi-square instead adds at most 0.6 points under the null.
- The multiplier bootstrap with a chi-square reference over-rejects, most
  for Cox (6.2-8.2%), so it stays an option only.
- The mean Cox difference under the null is -0.035 at n = 50 and -0.004 at
  n = 200: finite-sample bias of the first-gap fit, which has one gap per
  subject. The AFT difference is within 0.006 of zero throughout.
- The AFT version has more power, and the gap widens with frailty (70% vs
  23% at kappa = 0.4, rho = 0.5, n = 200). With frailty the Cox all-gap and
  first-gap coefficients move together, so their difference is small.
- Power is modest at 50 subjects (under 15%). The test detects
  non-exchangeability only with a strong trend or a large sample; a
  non-significant result does not show that gaps are exchangeable (as the
  help page says).

### Crossing and delayed effects (JHPCE, 2026-12-21)

Script `data-raw/wc-logrank-crossing/simulate.R`; results
`results-1000-999-summary.csv` (1000 reps per cell, B = 999 permutations,
18 cells). Arm A gaps log-normal(2, 1) on the WC target; arm B transforms
log gaps about c = 2 + qnorm(p): crossing L_B = c + s (L - c), so curves
cross at the p-th percentile of arm A (B shorter below, longer above);
delayed L_B = L below the median and stretched above it. n per arm 50 or
100; about 5.6-7.9 gaps per subject. Tests at 5%: `wc_logrank()` rho = 0
and rho = 1 (jackknife_df), `wc_maxcombo_test()` (FH (0,0), (0,1), (1,0),
(1,1), permutation), `wc_curve_test()` (Cramer-von Mises, permutation),
`wc_rmst_test()` (tau = 20, permutation). MC SE about 0.7 points at 5%.

- **Null:** 4.5-5.4% for every test at both sizes.
- **Crossing early (p = 0.25; most of the difference is longer late
  gaps):** rho = 0 32.1/56.5% (s = 1.3; n = 50/100) and 69.2/93.6%
  (s = 1.6); MaxCombo best, 38.4/65.1% and 81.4/98.4%; rho = 1 weakest
  (15.5-61.5%).
- **Crossing at the median (p = 0.5):** directional tests nearly fail
  (rho = 1 3.9-6.8%, RMST 5.9-7.1%, rho = 0 11.1-33.3%). MaxCombo
  18.3-79.9% (best) and Cramer-von Mises 8.7-70.3% are the only useful
  tests.
- **Crossing late (p = 0.75; most of the difference is shorter early
  gaps):** rho = 0 fails (4.8-8.5%); rho = 1 18.0-69.2%; Cramer-von Mises
  best, 23.4/45.1% (s = 1.3) and 69.6/98.2% (s = 1.6); MaxCombo
  13.8-78.3% (2nd or 3rd).
- **Delayed (late stretch only):** rho = 0 12.5-50.2%; MaxCombo best,
  14.1-64.4%; rho = 1, Cramer-von Mises and RMST weak (6.4-24.9%).
- RMST at tau = 20 is never the best test here; a crossing difference
  largely cancels in the restricted mean.

Recommendations:
- MaxCombo is the most powerful test in 12 of the 16 alternative cells
  (every early, median and delayed cell). In the 4 late-crossing cells
  Cramer-von Mises beats it by 10-32 points (MaxCombo ranks 2nd or 3rd).
- Pre-specify MaxCombo when the effect shape is unknown; add Cramer-von
  Mises when a difference in short (early) gaps is plausible.
- rho = 0 alone can miss a late crossing completely, and rho = 1 alone a
  median crossing or a delayed effect.
- Note on direction: rho = 1 weights early gap times (S^rho), so it gains
  when the difference is in short gaps (p = 0.75) and loses for delayed
  effects; rho = 0 is the reverse.

Summary-file fix (2026-12-21): the first combine wrote a spurious
`rej_cross` column (the design parameter `p_cross` was read as a p-value
column). `SIM_SUMMARY_ONLY=1` rebuilt the summary from the committed raw
file, which is unchanged. `data-raw/benchmark/verify.R` passes for this
study (data identical; rho = 1 jackknife p-values reproduced).

### RCIF cause patterns (JHPCE job 38451097, 2026-12-20)

Script `data-raw/ss-rcif-causes/simulate.R`; results
`results-1000-499-summary.csv` (1000 reps, B = 499). Pooled gaps are
log-normal(2, 1) in every scenario; a completed gap ends in cause A with
probability expit(b0 + b1 (log t - 2)). About 6.2 gap records per subject.

- **Estimators.**
  - (shared, paper), the default: absolute bias at most 0.013 at n = 50 and
    0.004 at n = 200. Probability-conservation error max_t |F_A + F_B - (1 - S)|
    averages 0.022, 0.014 and 0.009 at n = 50, 100 and 200 (about
    1/sqrt(n)). Increments are additive (additivity error 0).
  - (shared, exponential_decrement): absolute bias at most 0.004;
    conservation exact (about 1e-16); additive.
  - (literal_eq15, paper): biased by +0.06 to +0.15 except in the rare
    scenario, and the bias does not shrink with n. Conservation error
    0.26-0.33 (0.10-0.12 for rare); the additivity error is about 1.
    This confirms the AGENTS.md caveat: keep `literal_eq15` as a
    sensitivity option only.
- **Equal-cause test** (`ss_rcif_equal_causes_test()`, default tau = Inf):
  - null (equal): 7.3, 8.9 and 6.8% (bootstrap Wald; chi-square 7.5, 9.1,
    7.5%) at n = 50, 100, 200. The excess does not shrink with n; p-values
    fail a KS test for uniformity at every n.
  - unequal (60:40): 70.9, 91.0, 99.6%. Rare cause A (10%): 100%.
  - crossing (b1 = 1.5): 10.9-12.1%. The default contrast is
    sum_t (dF_A - dF/2) = F_A(t_max) - F(t_max)/2, the difference at the
    **last** event time; crossing curves nearly meet there, so this is close
    to a null, and the test cannot see the crossing.
  - Observed cause fractions differ from the target: in crossing only 34%
    of completed gaps are cause A (short gaps are observed more often),
    although F_A(inf) = F_B(inf) = 0.5.

#### Why the test is oversized (local check, 2026-12-20)

`data-raw/ss-rcif-causes/variance-check.R` compares, on the same data, the
Monte Carlo SD of the contrast with the subject-bootstrap SE (as shipped)
and a delete-one-subject jackknife SE. Results:
`variance-check-400-199-summary.csv` (400 reps, B = 199, seed 20261225;
68 min on 5 cores). Equal-cause null, n in {50, 100, 200} x tau in
{Inf, 15}:

- bootstrap SE too small: SD / mean SE = 1.06-1.12 (mean 1.10); size
  7.3-8.3% (bootstrap Wald) and 7.5-9.0% (chi-square), mean 7.7% and 8.1%;
- jackknife SE closer: SD / mean SE = 1.01-1.09 (mean 1.04); jackknife Wald
  with t(n - 1) rejects 5.0-8.0% (mean 6.2%);
- neither improves with n (the n = 200, tau = 15 cell is the worst for the
  jackknife, 8.0%). MC SE of each rate is about 1.1 points and of each SD
  ratio about 3.5%.
- Crossing at n = 100: tau = Inf rejects 10.0% (bootstrap) and 7.5%
  (jackknife), a weak signal because the curves nearly meet at the last
  event time; tau = 15 rejects 94-95% with every variance.

Interpretation: the shipped bootstrap underestimates the variance by about
20% (10% on the SE scale). The jackknife removes most of that and is
cheaper (n refits rather than B). A remaining ~4% SE deficit suggests a
small-sample correction (for example an HC3-style inflation or the
effective-df t reference used by `wc_logrank()`). Scratch pilots (different
seeds) looked better (jackknife mean 5.0%); do not cite them.

Separate issue (fixed 2026-12-20): `ss_rcif()` ordered causes by first
appearance in the data, so the sign of the returned `contrast` and the
column order of `curve` depended on row order. It now uses factor levels or
sorted values. The test statistic was unaffected.

#### Jackknife default and 1000-replicate rerun (2026-12-20)

- `ss_rcif_equal_causes_test()` now has `variance = c("jackknife",
  "bootstrap")`, jackknife by default: covariance (n - 1)/n times the sum of
  squared deviations of the delete-one estimates, and W referred to
  r(n - 1)/(n - r) F(r, n - r) (t(n - 1)^2 for two causes). The bootstrap
  path reproduces the old p-values for the same seed.
- `data-raw/ss-rcif-causes/jackknife.R` (+ `jackknife.sbatch`, 12 array
  tasks on JHPCE) reruns all 12 cells with the jackknife on exactly the data
  of `results-1000-499-raw.rds` (checked on 9 replicates), at tau = Inf and
  tau = 15, and pairs each p-value with the committed bootstrap one.
  Results: `results-jackknife-1000-summary.csv` (JHPCE, 2026-12-21; no
  failed refits in 24,000 tests).

Paired results (same 1000 data sets per cell; rejection % at 5%):

| scenario | n | bootstrap | jackknife, tau = Inf | jackknife, tau = 15 |
|---|---|---|---|---|
| equal (null) | 50 | 7.3 | 5.3 | 5.3 |
| equal (null) | 100 | 8.9 | 6.5 | 5.6 |
| equal (null) | 200 | 6.8 | 4.7 | 4.6 |
| unequal 60:40 | 50 | 70.9 | 63.4 | 62.4 |
| unequal 60:40 | 100 | 91.0 | 87.7 | 91.4 |
| unequal 60:40 | 200 | 99.6 | 99.5 | 99.9 |
| rare (10%) | all | 100 | 100 | 100 |
| crossing | 50 | 11.6 | 8.5 | 64.6 |
| crossing | 100 | 12.1 | 10.4 | 91.8 |
| crossing | 200 | 10.9 | 9.9 | 99.9 |

- Size: the jackknife F reference averages 5.3% over the six null cells
  (MC SE about 0.3 for the mean), against 7.7% for the bootstrap on the same
  data. The largest cell (n = 100, tau = Inf, 6.5%) is about 2 MC SE above
  5%. **No further small-sample correction is needed**; the jackknife
  default stands.
- Power: the bootstrap's extra power at n = 50 (70.9 vs 63.4%) is mostly its
  liberal size.
- Crossing: with tau = Inf the contrast compares the curves near the last
  event time, where they nearly meet (8.5-10.4%); tau = 15 gives 64.6, 91.8
  and 99.9%. Choose tau in advance.
- The 400-replicate variance check (`variance-check-400-199-summary.csv`)
  gave a higher jackknife mean (6.2%) at B = 199 on different seeds; cite
  this 1000-replicate run.

### AFT averaged-residual check and two-covariate PH checks (local runs, 2026-12-17)

**AFT check** (`data-raw/wc-aft-check/`, `results-1000-400-200-summary.csv`).
- **Design:** Choi et al. (2024) Scenario 1, moved to recurrent gaps:
  - log T = 4 - Z - gamma Z^2 + eps, with Z ~ N(2, 1);
  - eps = A + B is N(0, 1), with the within-subject correlation rho
    carried by A;
  - follow-up is lognormal(mu_c, 1) times the subject's median first gap;
  - 20% or 40% of subjects have no event;
  - n = 100, 200; rho = 0, 0.5;
  - 1,000 data sets per null cell and 400 per alternative; B = 200 refits.
- **Null (AFT true):**

  | Check | Rejection rate |
  |---|---|
  | All gaps, functional form | 5.2-8.4% |
  | All gaps, standardized functional form | 2.3-5.2% |
  | All gaps, global | 3.0-5.3% |
  | All gaps, standardized global | 0-0.2% |
  | First gaps (the Choi et al. check), functional form | 5.6-8.7% |
  | First gaps, standardized functional form | 2.7-5.5% |

  The standardized global check is unusable. Choi et al. also report about
  1% for their standardized omnibus test. Thresholding small SDs did not fix
  it (pilot: 0.7% at every threshold up to 30% of the maximum SD).
- **Quadratic alternative, standardized functional form:** all gaps
  33.2-72.8% (gamma = 0.2) and 77.0-98.5% (gamma = 0.4); first gaps
  29.0-59.5% and 68.2-96.8%.
- **Model selection:**
  - Cox model with a log-normal baseline (Cox true, AFT false): AFT check
    80.2-97.2%; `wc_cox_check` 5.5-8.2%; `wc_ph_test` 5.0-5.8%.
  - AFT null (log-normal, not PH): `wc_ph_test` 33.5-84.8%; `wc_cox_check`
    5.2-8.1%.
- **Episode trend** (log-gap + 0.2 (j - 1)): no check detects it
  (all-gap 4.5-9.8%, first-gap 5.8-9.0%). Because follow-up scales with the
  median gap, the gap count does not depend on Z, so the 1/m*-averaged model
  is still AFT. This design cannot test the Huang, Luo and Follmann
  first-gap comparison; it would need gap counts that depend on Z.
- **Cure fraction** expit(-3.5 + 0.75 Z): AFT check 30.2-47.8%; first-gap
  27.5-46.0%; `wc_ph_test` 97.8-100%.
- **Estimates:** the mean Gehan estimate was -1.00 to -1.01 under the null,
  the same on all gaps and on first gaps.

**Two-covariate PH** (`data-raw/wc-ph-two-covariate/`,
`results-1000-1000-summary.csv`).
- **Design:** Lee, Ning and Shen (2019) Section 4.2, with Huang, Luo and
  Follmann's within-subject correlation:
  - Z1 ~ U(0, 1), Z2 ~ Bernoulli(0.5);
  - null 2t exp(Z1 - Z2);
  - (a) exp[{1 + 2 log t} Z1 - Z2];
  - (b) exp{Z1 - I(t > 0.7) Z2};
  - 30% of subjects have no event; n = 100, 200; rho = 0, 0.5;
  - 1,000 data sets per cell.
- **Score process:**
  - null 5.4-7.2%;
  - (a) Z1 88.7-99.6%, Z2 5.7-7.8%;
  - (b) Z2 17.6-34.0%, Z1 5.4-7.2%, global 14.1-26.5%.
- **Schoenfeld:** null 6.2-8.0%; slightly more power.
- **First gaps only:** null 5.7-6.9%; (a) Z1 75.7-97.9%; (b) Z2 10.6-21.7%.
- **Naive cox.zph:** null 4.2-6.4% at rho = 0 but 14.6-24.7% at rho = 0.5.
  Under (b) it flags Z1, which satisfies PH, in 37.4-41.3% of data sets at
  rho = 0.5.

### Huang, Luo and Follmann (2011) replication: model checks (local run, 2026-12-17)

**Files:** `data-raw/wc-cox-check-hlf/`
- `simulate.R`;
- `results-1000-1000-{raw.rds,summary.csv}`;
- `hlf2011-published.csv`, the published Tables 1 and 2 transcribed;
- `compare.R`, which writes `comparison-with-published.csv` and
  `comparison-summary.csv`.

The run took 151 min on 14 cores, with 1,000 data sets per cell, B = 1,000,
and no failures.

**Design:** the published one.
- A_i ~ N(0, rho) and B_ij ~ N(0, 1 - rho), giving unit exponential gaps
  that are correlated within subject and then transformed to each marginal
  hazard.
- C_i ~ U(0, tau_c), with tau_c calibrated so that 25% of subjects have no
  completed gap.
- n = 50 and 100; rho = 0, 0.25, 0.5 and 0.75.
- "LWY" is the same check applied to first gaps only.
- Mean gaps per subject match the published values (for example 2.90 and
  3.53 for model b), so the data-generating process agrees.

**Table 1 (functional form):**
- **Null (model a):** `wc_cox_check()` rejected 4.3-5.9%; published
  3.1-6.3%.
- **Alternatives:** we are 6.1 points higher on average with n = 50 and 2.0
  points with n = 100. The first-gap LWY test is higher by a similar amount
  (5.3 and 2.4). The difference therefore lies in the data or the
  calibration, not in the averaged check.
- **Gain over LWY:** 6.4 against 5.6 points published with n = 50, and 8.2
  against 8.6 with n = 100.
- **Power falls with rho:** this replicates.

**Table 2 (proportional hazards):**
- **Null:** `wc_ph_test()` score process 4.6-7.2%; published 4.1-5.6%.
  The one high cell is 7.2% at n = 100, rho = 0.5, where LWY also gave 6.4%.
- **Alternatives:** within 0.7 points of the published values on average.

**Beyond the paper:**
- **Weighted Schoenfeld (KM):**
  - null 5.7-7.3%, slightly liberal;
  - more powerful against the log-time effect (model b): 69.8-96.0%,
    against 53.8-92.0% for the score process;
  - about equal for the step effect (model c).
- **Naive `cox.zph`** on all gaps loses size as within-subject correlation
  grows. Its size by rho:

  | n | rho = 0 | 0.25 | 0.5 | 0.75 |
  |---|---|---|---|---|
  | 50 | 6.3% | 8.7% | 17.2% | 33.6% |
  | 100 | 5.5% | 9.3% | 20.6% | 37.8% |

- **Standardized checks (Choi et al. 2024):**
  - **Functional form:** null 7.1-8.9%, which is liberal. Its power is up to
    12.6 points higher (model b, the quadratic). Keep `standardize = FALSE`
    as the default.
  - **Global:** null 3.4-9.8%.
- **Link check:** with one covariate and beta-hat > 0, the linear predictor
  orders subjects exactly as Z does. The link check therefore equals the
  functional-form check up to multiplier draws: the largest difference was
  1.1 points.
- **Global check:** conservative (2.6-4.7%), and 2.2-9.9 points less
  powerful than the functional-form check.
- **Logit link (model t1g, our addition):**
  - functional-form check 24.3-56.3%;
  - standardized 30.8-62.0%;
  - LWY 19.7-39.6%.

**Not replicated:** the Danish Psychiatric Central Register application,
because the data are not public.

### Subject-count x gap-count null grid (HPC run 8, 2026-12-16)

Source: `data-raw/wc-logrank-null-grid/results-summary.csv`.

- Design: 15 cells, 2,000 null replicates each, B = 999.
- Subjects: n = 12–272, arms 1:3.
- Gaps per subject: about 20, 200 and 2,000, set by scaling the window of the
  PSG-shaped generator.
- Arms are exchangeable; MC SE is about 0.5 points.

Rejection % at 0.05 for rho = 0, shown as chi-square / jackknife /
permutation; ν̂ is the cell median.

| n | 20 gaps | 200 gaps | 2,000 gaps | ν̂ (20 / 200 / 2,000) |
|---|---|---|---|---|
| 12  | 3.7 / 2.2 / 5.2 | 3.6 / 2.4 / 5.0 | 2.9 / 1.4 / 4.4 | 10 / 10 / 10 |
| 28  | 9.1 / 7.2 / 5.2 | 6.4 / 5.2 / 4.4 | 7.5 / 5.9 / 5.4 | 14 / 15 / 16 |
| 60  | 8.9 / 7.6 / 5.9 | 7.2 / 5.7 / 4.9 | 7.3 / 6.0 / 5.4 | 18 / 22 / 22 |
| 136 | 7.3 / 6.0 / 5.4 | 6.0 / 5.1 / 4.7 | 6.2 / 4.9 / 4.9 | 27 / 34 / 36 |
| 272 | 6.0 / 5.2 / 5.0 | 5.2 / 4.6 / 4.5 | 4.9 / 4.4 / 4.2 | 40 / 54 / 59 |

At rho = 1 every cell with n ≥ 28 gives:

- chi-square 4.3–6.1%;
- jackknife 3.7–5.1%;
- permutation 4.4–5.7%.

ν̂ is 17, 29, 61 and 119 at n = 28, 60, 136 and 272, the same for all three
gap counts.

Findings:

1. **Permutation holds everywhere with exchangeable arms: 4.2–5.9%.** This
   includes 3 vs 9 subjects, where both analytic references fail.
2. **The jackknife is conservative at 3 vs 9 (1.2–2.4%).** This is the
   Efron–Stein upward bias at its largest.
3. **At rho = 0 with few subjects, the jackknife still over-rejects:** 7.2% at
   28 and 7.6% at 60 subjects with 20 gaps each. This is outside the
   4.8–5.7% reported above for the k-diagnostics designs, which have about
   150 gaps per subject.
   - Every rho = 0 cell with median ν̂ ≥ 20 gave a jackknife size of
     4.4–6.0%.
   - Of the 7 cells with ν̂ < 20, 5 were outside 4.4–6.0%. Three were
     conservative (1.4–2.4% at 12 subjects) and two over-rejected (7.2% and
     7.6%).
   - So the documented rule "use permutation when ν̂ < 20" is supported, at
     the level of cell medians.
4. **The number of gaps per subject matters only through the tail weight of
   the subject scores.**
   - At rho = 1 the kurtosis settles at about 5.5 and ν̂/n tends to 0.44,
     whatever the gap count. That is exactly 2/(κ−1) (0.436 vs 0.436 at 272
     subjects), so size depends on n only.
   - At rho = 0 the kurtosis keeps growing with n (3.6 → 14.3 with 20 gaps,
     3.7 → 10.1 with 2,000). ν̂ grows only like n^0.53 instead of n, and
     fewer gaps per subject make the tail heavier.
   - See `docs/jackknife-theory.md`, "Null-grid check", for why: with no
     truncation, late event times where the weighted risk set is nearly empty
     dominate the rho = 0 score.
5. **Asymptotic validity is not in doubt** (ν̂ still grows), but at rho = 0
   convergence is slow. The chi-square test is still at 6.0% with 272
     subjects and 20 gaps each.

### Truncated null grid (HPC run 9, 2026-12-16)

Source: `data-raw/wc-logrank-null-grid/results-summary-tau90.csv`. Same 15
cells, seeds and settings as run 8, but each data set is truncated at the 90th
percentile of its own pooled completed gaps (`tau`; it uses no arm labels, so
permutation stays exact). 2,000 replicates per cell, B = 999.

Rejection % at 0.05 for rho = 0 (chi-square / jackknife / permutation) and
median ν̂:

| n | 20 gaps | 200 gaps | 2,000 gaps | ν̂ (20 / 200 / 2,000) |
|---|---|---|---|---|
| 12  | 3.3 / 1.9 / 4.9 | 3.1 / 2.3 / 4.9 | 2.5 / 1.6 / 4.6 | 11 / 11 / 10 |
| 28  | 7.1 / 5.8 / 5.4 | 5.2 / 4.4 / 4.2 | 6.0 / 5.2 / 5.6 | 16 / 17 / 18 |
| 60  | 6.9 / 5.9 / 5.8 | 5.8 / 5.0 / 5.3 | 6.2 / 5.5 / 5.7 | 24 / 29 / 31 |
| 136 | 5.9 / 5.4 / 5.3 | 4.9 / 4.7 / 4.7 | 5.4 / 4.9 / 5.0 | 45 / 56 / 62 |
| 272 | 5.3 / 5.0 / 5.1 | 4.7 / 4.5 / 4.6 | 4.3 / 4.0 / 4.0 | 87 / 106 / 118 |

At rho = 1 with n ≥ 28: chi-square 4.5–6.1%, jackknife 3.6–5.2%,
permutation 4.3–5.6%, essentially unchanged from run 8 (the S(t-) weight
already bounds the late increments).

Findings:

1. **Truncation removes the rho = 0 over-rejection of the jackknife.** With
   n ≥ 28 it gives 4.0–5.9% (run 8: 4.4–7.6%). The two failing cells,
   28 and 60 subjects with 20 gaps each, go from 7.2% and 7.6% to 5.8% and
   5.9% (MC SE about 0.5). The chi-square test improves too (9.1 → 7.1,
   8.9 → 6.9) but remains liberal at n ≤ 60.
2. **The kurtosis now converges at rho = 0.** It rises to 7.3, 6.1 and 5.6 at
   272 subjects for 20, 200 and 2,000 gaps (run 8: 14.3, 10.9, 10.1), and
   ν̂/n levels off at 0.32–0.43. Fitted growth over n = 28–272 is
   ν̂ ∝ n^0.75–0.83 at rho = 0 (run 8: about n^0.53) and n^0.87–0.90 at
   rho = 1. 2/(κ−1) is within 0.015 of the median ν̂/n in every cell with
   n ≥ 60. This is the bounded case of Lemma A.2 in
   `docs/jackknife-theory.md`.
3. **The cells with ν̂ < 20 are now n ≤ 28 only.** At 28 subjects the
   jackknife gives 3.6–5.8% (all within 1.5 points of nominal); at 12
   subjects it stays conservative (1.2–2.3%), and permutation (4.6–4.9%)
   remains the right choice there.
4. **Permutation is unaffected: 4.0–5.8% everywhere.**
5. Consequence for the paper: the residual rho = 0 over-rejection in run 8
   comes from the unbounded late tail of the subject scores, not from the
   F reference. Recommend a truncated analysis (e.g. tau at the 90th
   percentile of pooled gaps) or rho > 0 as a sensitivity check when
   n ≤ 60 at rho = 0; truncation stays off by default.

### Truncation: power cost and choice of quantile (local run, 2026-12-16)

Source: `data-raw/wc-logrank-truncation-power/results-2000-999-summary.csv`
(script `simulate.R` there; 14 cores, 68 min). Same PSG-shaped generator and
window scaling as the null grid, arms 1:3, n = 28 and 60, about 20 and 200
gaps per subject, 2,000 replicates per cell (new seeds), B = 999, rho = 0.
Every truncation level is applied to the same data set. Scenarios: `null`;
`scale` (arm B gaps x 1.5 in both states); `long` (arm B gaps x 1.5 only in
the long-gap recovery state, the adversarial case for truncation).

Null rejection % of the jackknife (permutation in brackets):

| n, gaps | none | q75 | q90 | q95 |
|---|---|---|---|---|
| 28, 20  | 7.9 [6.1] | 5.3 [6.0] | 7.0 [5.7] | 7.4 [6.1] |
| 60, 20  | 6.6 [5.3] | 4.8 [5.2] | 5.5 [5.1] | 6.0 [5.4] |
| 28, 200 | 5.1 [4.1] | 3.9 [4.8] | 4.2 [4.0] | 4.8 [4.3] |
| 60, 200 | 6.5 [5.5] | 4.6 [5.4] | 5.0 [5.4] | 5.5 [5.0] |

Permutation power % (exact size, so differences are pure power):

| scenario | n, gaps | none | q75 | q90 | q95 |
|---|---|---|---|---|---|
| scale | 28, 20  | 30.2 | 25.8 | 28.7 | 30.2 |
| scale | 60, 20  | 48.0 | 44.1 | 47.3 | 47.0 |
| scale | 28, 200 | 37.7 | 32.7 | 35.8 | 37.0 |
| scale | 60, 200 | 63.3 | 62.6 | 63.6 | 63.2 |
| long  | 28, 20  | 18.6 | 12.1 | 17.3 | 18.9 |
| long  | 60, 20  | 35.7 | 21.9 | 30.3 | 33.4 |
| long  | 28, 200 | 26.2 | 16.9 | 24.0 | 25.4 |
| long  | 60, 200 | 44.5 | 30.3 | 40.7 | 42.6 |

Findings:

1. **Replication of run 8/9 at these cells.** Untruncated jackknife 5.1–7.9%
   (run 8: 5.2–7.6%); q90 4.2–7.0% (run 9: 4.4–5.9%). The 28-subject,
   20-gap cell came out at 7.0% with q90 here against 5.8% in run 9 (difference
   about 1.5 combined MC SE). Pooled over both runs that cell is about 6.4%,
   so truncation at q90 reduces but does not remove the over-rejection there;
   its median ν̂ is about 15–16, below the ν̂ < 20 threshold where permutation
   is recommended. At 60 subjects q90 gives 5.0–5.9% in both runs.
2. **The quantile trades size for power.** q75 brings every null cell to
   3.9–5.3% but costs up to 5 points of power for a whole-distribution shift
   and 6–14 points when only long gaps differ. q95 barely helps size. q90
   costs at most 1.9 points (scale) and 1.3–5.5 points (long) of exact-test
   power.
3. **Most of the jackknife's apparent power loss under truncation is the
   removal of its size inflation:** e.g. scale, 28 subjects, 20 gaps:
   jackknife 39.6% → 32.5% with q90, permutation 30.2% → 28.7%.
4. Recommendation unchanged: q90 as a sensitivity analysis at rho = 0 with
   few subjects; permutation when ν̂ < 20; truncation off by default.

### Working-model degrees of freedom (prototype, 2026-12-16)

Script and results: `data-raw/exploratory/working-model-df/` (local run,
2,000 replicates per cell, MC SE about 0.5 points).

The idea comes from the Pustejovsky–Tipton AHT test: replace the noisy
empirical fourth moments in ν̂ by model-based per-subject variances $s_i$ of
the scores, then use $\nu = (\sum s_i)^2 / \sum s_i^2$. Two working models:

- "Poisson": independent gaps, so $s_i$ is the predictable variation of $\psi_i$.
- "Cluster": fully dependent gaps, so $s_i$ is the squared compensator.

Both give nearly the same ν, about half the empirical ν̂.

| Cell | Empirical ν̂ | Working-model (cluster) | Median ν̂ / ν_wm |
|---|---|---|---|
| 28 subjects, 20 gaps, rho 0 | 6.95% | 4.0% | 14.3 / 6.3 |
| 60 subjects, 20 gaps, rho 0 | 6.75% | 5.45% | 17.7 / 11.0 |
| 136 subjects, 20 gaps, rho 0 | 5.4% | 5.2% | 26.6 / 20.9 |
| 12 subjects, 200 gaps, rho 0 | 1.85% | 0.35% | 10.6 / 3.7 |
| 28 subjects, 200 gaps, rho 0 | 6.15% | 3.5% | 15.5 / 7.1 |
| 60 subjects, 200 gaps, rho 1 | 4.65% | 4.3% | 29.4 / 20.2 |
| Unequal spread, reversed, 7 vs 21 | 10.3% | **6.3%** | 8.8 / 4.6 |

Findings:

- The working-model ν removes the over-rejection at low ν̂ (6.95% → 4.0%),
  but it is too conservative with very few subjects (0.35% at 3 vs 9).
- With exchangeable arms it is no better than the existing rule (permutation
  when ν̂ < 20), since permutation gave 4.2–5.9% in every such cell.
- **Its one clear gain is the non-exchangeable design.** There permutation
  (11.5%) and the empirical jackknife (9.3–10.3%) both fail, and the
  working-model ν gives 6.3%, the best of any reference tried.

Decision: do not change the default. Record it as a candidate for a
separate "small arms with unequal heterogeneity" option, to be validated on
the Behrens–Fisher cells at scale (HPC) before it enters the package.

### Decision (2026-12-15)

- `wc_logrank()` and `wc_logrank_k()` now default to `"jackknife_df"`;
  `"asymptotic"` reproduces the published test.
- Analytic references warn when the smallest group has fewer than 15
  subjects and suggest permutation.
- The comparison tests in `R/wc_compare.R` keep permutation as the default.
  It warns above 2,000 subjects, where it is slow and agrees with the
  analytic references.
- Timing with B = 999 on PSG-shaped data (about 140 gaps per subject):

  | Subjects | Jackknife | `wc_logrank` permutation | `wc_fh_test` | `wc_rmst_test` | `wc_curve_test` |
  |---|---|---|---|---|---|
  | 800 | 0.19 s | 1.0 s | 3.1 s | 2.8 s | 10 s |
  | 1,600 | 0.5 s | 4.4 s | 4.7 s | 4.5 s | 16 s |
  | 3,200 | 0.8 s | 17 s | 12 s | 8.5 s | 38 s |

  The `wc_logrank` permutation keeps an n-by-n matrix, so its time and
  memory grow with n squared (82 MB at 3,200 subjects; about 0.8 GB at
  10,000). For one analysis, permutation becomes prohibitive somewhere
  between 5,000 and 10,000 subjects. In a 1,000-replicate simulation it is
  already hours per design above about 1,000 subjects.
- The HPC runs that confirm or overturn the default are listed in
  `docs/hpc-next-runs.md`.

### Follow-up from the Phase 1 implementation (2026-12-14)

The Phase 1 implementation is in the worktree branch
`worktree-agent-ac870072b5ef90eeb`. These follow-up results are smoke tests
(200--1500 replicates).

#### 1. JK-nuF is calibrated only on average

The test statistic and its variance are correlated.

| Design | Size by nu_hat tercile (low / mid / high) | Overall size |
|---|---|---|
| 14/14 | 0.8% / 5.4% / 13% | — |
| 30/90 | 1.5% / 1.5% / 13% | 5.3% |

For 14/14, cor(G^2, V_jack) = -0.32.

- When one long-gap subject dominates, it inflates V and the test is
  conservative.
- When no subject dominates, the test is anti-conservative.

A further df correction (Bell-McCaffrey / Pustejovsky-Tipton) cannot fix
this: the design-based df is about n - 2, which is *larger* than nu_hat.

#### 2. Non-exchangeable null (Behrens-Fisher)

Both arms have the same marginal WC curve but a different frailty spread.

**7 subjects (frailty SD 0.3) vs 21 (SD 0.9):**
- Studentized permutation: 5.0% at rho = 0.
- Plain permutation: 1.5%, which is conservative.

**Reversed, 7 (SD 0.9) vs 21 (SD 0.3), at rho = 0:** every option
over-rejects.

| Inference | 7 vs 21 | 28 vs 84 |
|---|---|---|
| chi-sq | 15.5% | 7% |
| JK-nuF | 13% | 6% |
| Studentized permutation | 15.5% | 6% |
| Plain permutation | 25% | — |

The 28 vs 84 figures come from a separate 300-replicate check.

The excess shrinks as n grows, so it is a small-sample problem, not a bias.
**Studentized permutation is exact only under exchangeability.** It is not
safe with about 7 heterogeneous subjects per arm.

#### Revised recommendation

1. Offer JK-nuF and studentized permutation as options. Do not change the
   default yet.
2. Report `nu_hat` with every result, and warn when nu_hat is small or when
   the smallest arm has fewer than about 15 subjects.
3. With very few subjects, prefer rho = 1 (or MaxCombo). The rho = 0
   weighting puts its weight where only a handful of subjects are still at
   risk. A paired or within-subject design, where it is available, avoids
   the problem.
4. Run HPC diagnostic tasks 5 and 6 (`data-raw/wc-logrank-k-diagnostics/`)
   before writing any calibration claims in the paper.

### Open issues

1. Balanced 14/14 at rho = 0 with frailty remains anti-conservative for both
   analytic versions (jackknife 6.5%, 4,000 replicates; 6.1% at 28/28).
   **Explained 2026-12-21** (`data-raw/df-correction-14v14/NOTES.md`): not
   variance bias, df or non-normality, but a negative correlation between the
   score and its variance estimate (cor(G^2, V) = -0.33) through the plug-in
   at-risk fraction e_t. A CR2 / Bell-McCaffrey variance with Satterthwaite
   df was prototyped and rejected (it fixes these cells only by being
   conservative elsewhere: 2.0-2.5% at 7/21). Advice added to `?wc_logrank`:
   prefer permutation or common-window truncation with balanced arms,
   frailty and rho = 0. Shrinking e_t toward n1/n inside the variance was
   tested 2026-12-22 and not adopted: kappa = 10 reduces 14/14 from 6.6% to
   5.5% (HC0), but it does not help the non-exchangeable case and makes
   unbalanced cells more conservative (`data-raw/df-correction-14v14/NOTES.md`
   Section 7). With frailty, `?wc_logrank` now recommends rho = 1.
2. Checked 2026-12-21 (calibration parts 1 and 2, "Non-exchangeable and
   discrete-epoch nulls"): non-exchangeable nulls over-reject at rho = 0 for
   every reference, including permutation, when the small arm has the larger
   frailty spread or the shorter window; rho = 1 with the jackknife held
   2.4-5.8% everywhere. Discrete epochs do not hurt. Power loss relative to HC0 and permutation: checked 2026-12-21 (part 3,
   "Power by reference, heavy tails and terminal events"): at most about
   4 points below permutation after size adjustment.
3. The Zhao Equation 6 / pooled-risk variance has the same structure, so the
   same correction applies there. Keep it labelled as a package addition,
   not Zhao's method.
