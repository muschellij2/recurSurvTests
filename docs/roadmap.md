# recurSurvTests roadmap

Drafted 2026-12-14 from three sources: a review of the package code, a
literature survey of recurrent-event tests and diagnostics, and a survey of
methods for dense recurrent events (PSG, actigraphy, functional data).

Citation flags:
- **[V]**: confirmed by web search during the survey.
- **[NV]**: from memory. Check before citing.

None of this changes the estimand rules in `AGENTS.md`:
- Wang-Chang gap-time survival, calendar-time mean functions, and recurrent
  CIFs are separate targets.
- METRON is not a log-rank test.
- `wc_logrank()` is Luo-Huang `G_rho*`, not exact Zhao.

## 0. What the review found in the code (numerically checked)

1. **`wc_logrank_k()` with two groups is identical to `wc_logrank()`.** On
   simulated data both gave chisq = 1.366546.
2. **The variance is an uncentered HC0 cluster sandwich, but that is not the
   cause of the over-rejection** (corrected 2026-12-15, following the Codex
   audit). The variance uses `mean(psi^2)` and `crossprod(psi)/n^2`, and the
   mean of `psi` equals `G` exactly. Centering would subtract `G^2` and so
   make the variance *smaller*, which would make over-rejection worse, not
   better. The calibration study (`docs/small-sample-correction.md`) found the
   HC0 variance roughly unbiased (ratio 0.82–1.02) but noisy: its effective
   degrees of freedom are 28–35% of n. That is what the `jackknife_df`
   reference corrects. The CR2/Mancl–DeRouen literature (Mancl & DeRouen 2001
   *Biometrics* 57:126; Fay & Graubard 2001 *Biometrics* 57:1198) is still the
   right background for the degrees-of-freedom idea.
3. **Wang-Chang is exactly the average of per-subject empirical survival
   curves** whenever every subject has at least one completed gap. Max
   difference was 3e-16.
   - It follows that `wc_logrank()` is a weighted contrast of two group means
     of subject curves.
   - Its effective sample size is the number of subjects, not the number of
     gaps.
   - "Functional" two-stage analyses are therefore the same estimand, not a
     rival one. This identity should be stated in the paper.
4. **Zhao `pooled_risk` at log-rank weight is algebraically `G_0*` times n.**
   The PSG table rows are identical. The manuscript already says so; keep the
   row only as a software cross-check.
5. **`.wrs_components()` loops over subjects x unique times x gaps in R and
   builds dense n x T matrices.** It took 0.12 s with 30-second epochs and
   16.4 s with continuous times (100 x 200 gaps). Millions of gaps are not
   feasible.
6. **`.cluster_bootstrap_df()` rescans the full data frame for every draw**
   (`d[[id]] == draw[ii]`). Cost is quadratic in n per bootstrap replicate.
7. **Validation forces the final row to be censored, and `m* = m - 1`.** That
   is correct for one renewal stream. It is wrong for state-specific series
   from alternating processes: if a night ends in wake, every sleep bout is
   complete.
8. **Zhao `peto_prentice` uses `exp(-cumhaz)` at the event time.**
   `wc_logrank()` uses the left-continuous product-limit `S(t-)`. Document
   this, or align the two.
9. **Documentation conflict.** `vignettes/psg-validation-supplement.Rmd` says
   30/45 subjects and 360--480 minute recordings. The manuscript and script
   say 7/21 and 420--800 minutes.

## 1. Phase 1: make the existing tests trustworthy (S--M, highest priority)

| Item | What | Why |
|---|---|---|
| 1a | `inference =` argument on `wc_logrank()` and `wc_logrank_k()`, taking `"asymptotic"`, `"CR2"`/`"F"`, `"multiplier"`, `"permutation"`, or `"studentized_permutation"` | Fixes the known size problem.<br>- Multiplier bootstrap: `G* = mean(xi_i psi_i)` with Rademacher/Webb `xi` costs O(nB), with no refitting.<br>- Studentized permutation (Brendel, Janssen, Mayer & Pauly 2014 *SJS* 41:742 [V]) stays valid when censoring or frailty spread differs between arms; plain permutation does not.<br>- CR2/Bell-McCaffrey: Pustejovsky & Tipton 2018 *JBES* 36:672 [V]. |
| 1b | Add 1a's variants to `data-raw/wc-logrank-k-diagnostics/` before running it | One run then settles whether the excess size is finite-sample Wald calibration. |
| 1c | An n x m calibration grid, n in {14, 28, 60, 135, 270} and m in {20, 200, 2000} | Theory says size depends on n, not m. Report the kurtosis of subject contributions. |
| 1d | Behrens-Fisher check: same mean curve, frailty SD 0.3 vs 0.9, 7 vs 21 subjects | Plain permutation versus studentized permutation. |
| 1e | Sort-based engine: weight 1/m* per gap, reverse cumulative sums, `findInterval`, sparse subject x time increments | O(N log N). Needed for every later item. Keep the current code as a reference oracle in tests. |
| 1f | Split-once cluster bootstrap; optionally return influence functions from every estimator | Faster CIs. Enables the analytic variances in Phase 2. |
| 1g | Fix the supplement/manuscript inconsistency (item 0.9) | Credibility. |

## 2. Phase 2: diagnostics of the Wang-Chang assumptions (M)

Wang-Chang requires:
- gaps are exchangeable within a subject (renewal given frailty);
- censoring is independent of frailty;
- the event count is informative only through frailty.

These checks turn "assume WC" into "check WC".

| Item | Method | References | Existing R |
|---|---|---|---|
| 2a | **WC vs PSH contrast test**: integrated or supremum difference with a subject-bootstrap null. A significant result means frailty or informative cluster size matters, which justifies WC over pooled KM. | Wang & Chang 1999 *JASA* 94:146 [V]; Williamson et al. 2008 (informative cluster size) [V]; related: Nevalainen, Oja & Datta 2017 *Stat Med* 36:2630 [V] | None for censored data. **Appears novel.** |
| 2b | **Order-specific equality**: is gap 1 the same as gap 2, and is there a trend over episode? This matters for sleep-onset latency and first bouts. | Lin & Ying 2001 *Biometrics* 57:369 [V]; Wang & Chen 2000 *Biometrics* 56:789 [V] | None found |
| 2c | **Serial association**: IPCW Kendall's tau at lag 1, 2, ... Constant tau across lags fits exchangeable frailty (allowed). Tau decaying with lag means Markov dependence (violates WC). | Lakhal-Chaieb, Cook & Lin 2010 *Biometrics* 66:1145 [V]; Fu, Su & Chang 2016 *Biostatistics* 17:188 [V] | None found |
| 2d | **Time-of-night drift**: per-subject trend of gap quantiles against clock time or cycle index; Laplace-type trend test | Lindqvist, Elvebakk & Heggland 2003 *Technometrics* [NV] | None |
| 2e | `wc_diagnostics()` wrapper reporting 2a--2d, the kurtosis of the subject-contribution distribution, and the share of subjects with m* = 1 | Package-specific | — |

Evidence from a pilot (`data-raw/exploratory/dense-pilots/bias.R`, not a
result): under a persistent burst/recovery Markov process, WC bias stayed at
about 0.012 while pooled KM reached -0.08. WC is robust but not exact under
serial dependence. That is useful for the paper.

## 3. Phase 3: richer comparisons on the same WRS score (S--M)

All of these reuse the subject-level influence vectors.

- **3a. Fleming-Harrington(rho, gamma) weights and a WRS MaxCombo** with the
  exact joint covariance from the stacked `psi`. Existing `nph` and
  `maxcombo` assume independent observations.
- **3b. Pepe-Fleming integrated WC difference and an RMST-gap test.**
  - Use an analytic influence-function variance; the package currently has
    bootstrap CIs only.
  - Royston & Parmar 2016 *BMC MRM* [V] combined log-rank + RMST test.
  - Pepe & Fleming 1989 *Biometrics* 45:497 [NV pages].
  - Document that the WC mean gap is a *per-subject* mean, not a per-event
    mean.
- **3c. Kolmogorov-Smirnov / Cramer-von Mises supremum tests and analytic
  simultaneous bands** via a multiplier bootstrap (Dobler, Beyersmann & Pauly
  2017 *Biometrika* 104:699 [V]).
- **3d. Stratified WRS test** (for example by site or night) and a **1-df
  ordered trend test** `c'Z`. The trend test also has better calibration than
  the (K-1)-df omnibus test.
- **3e. Equivalence/non-inferiority (TOST)** on the RMST-gap or median-gap
  difference.
- **3f. Cause-specific WRS log-rank for multitype recurrent gaps** (other
  causes treated as censoring). It is a hazard-scale complement to the RCIF.
  Label the estimand.
- **3g. Two-sample RCIF tests**: Pepe-type integrated difference and KS with
  a wild bootstrap. The METRON test is a *within-group* equal-cause test; a
  *between-group* RCIF comparison does not exist. A Gray-type recurrent
  subdistribution test appears not to be in the literature (L, novel). Call
  none of these log-rank tests.

## 4. Phase 4: regression and PH checks for the WC estimand (M--L, new module)

Users currently fit `coxph(Surv(gap, status) ~ x + cluster(id))`. That
weights subjects by gap count, which is exactly what WC is designed to undo.
Existing PH checks (`cox.zph`, `mets::gof.phreg` [V], `goftte`, `reReg`)
target that unweighted or calendar-time model.

- **4a. WC-weighted marginal Cox model for gap times**:
  - inverse-`m*` case weights with a cluster sandwich (Huang & Chen 2003 *LDA*
    9:293 [V]);
  - **cumulative-score / martingale-residual PH tests** with a multiplier
    bootstrap (Lin, Wei & Ying 1993 *Biometrika* 80:557 [V]; Spiekerman & Lin
    1996 *Biometrika* 83:143 [V]);
  - a Schoenfeld-type test with the clustered variance.
  - This would be the first PH check for the WC gap-time estimand.
- **4b. Quantile regression for gap times** with WRS weights (Luo, Huang &
  Wang 2013 *Biometrics* 69:375 [V]). Check whether `quantreg::crq` accepts
  the weights [NV].
- **4c. AFT gap regression** (Chang 2004 *LDA* 10:175 [V]; Strawderman 2005
  *Biometrika* 92:647 [V]). Avoid Clement & Strawderman 2009: it needs a
  parametric model for the censored last gap.
- **Out of scope:** AG, PWP, WLW and Lin-Wei-Yang-Ying diagnostics. Their
  estimands are calendar-time or conditional rates. Document them as
  complements. Their hazard ratios must not be presented as validating WC
  tests.

## 5. Phase 5: dense recurrent events (PSG, sleep, actigraphy, functional data)

### 5.1 Failure modes to expose by simulation

| Failure mode | Diagnostic simulation |
|---|---|
| Asymptotics run in subjects, not events | The n x m grid (1c). |
| Non-stationarity plus unequal recording windows. In the pilot `tod.R`, the same process with different recording lengths gave 48% rejection in 200 replicates. **This is the most serious applied threat.** | Vary drift and window length separately. Truncated common-window sensitivity analysis. |
| Structural first and last gaps (sleep-onset latency, final wake) | Simulate an alternating renewal process; compare state-specific WC with and without the forced last-gap drop. |
| 30-second ties and grouped-data rank tests | `psg_200` with `time_resolution` in {NULL, 0.05, 0.5, 1}. Compare rho = 0/1 with a discrete-time hazard score test. |
| Heavy-tailed (power-law) wake bouts (Lo et al. 2002 *EPL* 57:625 [V]; 2004 *PNAS* 101:17545 [V]) | Pareto tail shift only. Compare rho, RMST with varying tau, and the WC KS test. |
| Treatment changes fragmentation, and so changes m | Report WC next to the pooled curve, with 2a. |
| Scale | Benchmark 1e4 / 1e5 / 1e6 gaps on an epoch grid and with continuous times (needs 1e). |

### 5.2 New functionality for dense data

- **5a. State-aware input.** A `state=` argument and explicit used-gap rules:
  drop or keep onset latency; whether the last gap is complete. Provides
  state-specific `wc_surv()` / `wc_logrank()`. Related work: Huang & Wang 2005
  *Biometrics* 61:392 [V]; `BivRec` (Lee et al. 2018 *Stat Med* 37:996 [V])
  covers bivariate alternating gaps, a different estimand.
- **5b. State-specific RCIF for bout exits**, for example N2 ends in wake vs
  N1 vs REM. This is `ss_rcif()` restricted to bouts of state s with
  `cause_weighting = "shared"`. A joint test across all origin-destination
  curves uses a block subject-level covariance; it is a CIF contrast.
  Connects to Swihart et al. 2008 *JCSM* 4:349 [V] and Swihart, Punjabi &
  Crainiceanu 2015 *CSDA* 89:1 [V].
- **5c. Discrete-time (epoch) gap hazard** with 1/m weights, a cluster score
  test, and an optional time-of-night covariate (Tutz & Schmid 2016 [NV];
  `discSurv`).
- **5d. Multiple nights**: a nights-within-subject hierarchy, a choice of
  night- or subject-level weights, and pairing at the subject level (Di,
  Crainiceanu, Caffo & Punjabi 2009 *AoAS* 3:458 [V]).
- **5e. Distributional / functional tests.**
  - Wasserstein Frechet ANOVA on subject gap quantile functions (Dubey &
    Muller 2019 *Biometrika* 106:803 [V]; `frechet::DenANOVA`) and quantile
    function-on-scalar regression (Yang et al. 2020 *JASA* 115:90 [V]).
  - These test spread and shape, not only the mean curve.
  - Because WC is the L2 mean of subject curves (item 0.3), WC is the
    "first-moment" member of this family. That puts the package in the FDA
    framework with no change of estimand.
- **5f. Per-subject distributional form** (exponential vs power law vs
  mixture of exponentials) that accounts for window censoring (Clauset et al.
  2009 [NV]; Chu-Shore et al. 2010 *PLoS One* 5:e14204 [V]). `poweRlaw`
  ignores censoring.
- **5g. Renewal check by time rescaling**: a KS test of rescaled times from a
  fitted modulated-renewal hazard (Brown et al. 2002 *Neural Comput* 14:325
  [V]).

## 6. Research directions that could become papers

1. **WC as a functional mean, with inference as m goes to infinity at fixed
   n.** State the identity in 0.3. Show that the score's variance becomes
   pure between-subject variance and that size error depends on n alone.
   Prove that studentized permutation or CR2 restores calibration at 7 + 21
   subjects. Include a heterogeneity-versus-within-subject-noise
   decomposition that tells users when more events stop helping.
2. **Finite-sample-corrected WRS sandwich and power formulas.** A
   leverage-type correction for WRS rank scores, explaining why inflation
   grows with K and with the variance of m. Add Schoenfeld-type sample-size
   formulas in terms of the m distribution and frailty variance; nothing like
   this exists.
3. **An omnibus test of the WC model.** Combine order-specific equality,
   lag-invariant Kendall's tau, and the WC-vs-PSH contrast under one
   subject-level resampling null.
4. **Time-of-night-standardized gap survival.** Estimate S(t | gap start u),
   standardize over a reference start-time distribution, and test with
   1/m-weighted stratified risk sets. Directly addresses the `tod.R` failure.
5. **Hypnogram state-specific RCIF with a joint transition test.** A
   nonparametric gap-time counterpart to multistate and Swihart-style
   intensity models. Validate on simulations fitted to NSRR/SHHS hypnograms.
6. **Combined rank and distributional test.** MaxCombo-style combination of
   `G_0*`, `G_1*` and the Wasserstein Frechet statistic, calibrated by one
   subject-level permutation. Sensitive to fragmentation phenotypes (spread
   and tail).
7. **Two-sample RCIF inference.** A Gray-type subdistribution score test,
   plus KS and Pepe tests for recurrent cause-specific gap times, with the
   `cause_weighting` sensitivity option.
8. **Terminal-event-robust WC.** Inverse-probability-of-censoring weighting
   by death, or a joint-frailty-anchored curve with a sensitivity parameter.

## 7. Suggested order

1. Phase 1 (1a, 1b, 1e first). Every later item depends on calibrated tests
   and a fast engine.
2. Diagnostic 2a and 2b, plus the time-of-night simulation from 5.1. These
   are cheap and change how the paper frames PSG use.
3. Phase 3.
4. Then either the Phase 4 regression module or Phase 5 dense/state features,
   depending on whether the next paper is methodological (direction 1 or 4)
   or applied (5a, 5b on NSRR data).

## Citations to verify before use

- Pepe & Fleming 1989 (pages)
- Lin et al. 2020 MaxCombo (pages)
- Gray 1988
- Pepe 1991
- Cameron, Gelbach & Miller 2008
- Janssen 1997
- Lindqvist et al. 2003
- Tutz & Schmid 2016
- Clauset et al. 2009
- Petersen & Muller 2016
- Bell & McCaffrey 2002
- Whether `quantreg::crq` supports WRS weights
- Whether `frailtypack` uses the gap timescale
- The author name order for the 2022 METRON paper ("Sivadasan" vs "Sisuma")
