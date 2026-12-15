# Functional-data view of Wang-Chang curves: what FDA offers that the recurrent-survival literature has not used

Drafted 2026-12-14.

Citation flags:
- **[V]**: verified by web search this session.
- **[NV]**: from memory; check before citing.

## 1. The bridge: Wang-Chang is a functional mean

Let subject $i$ have $m_i^*\ge 1$ completed gaps. Define the subject's
empirical gap survival curve:

$$\hat S_i(t)=\frac{1}{m_i^*}\sum_{j=1}^{m_i^*} I(Y_{ij}>t).$$

**When every used gap is an event**, the weighted risk set is
$R(t)=\sum_i \hat S_i(t-)$. The product-limit then telescopes to

$$\hat S_{WC}(t)=\frac{1}{n}\sum_{i=1}^n \hat S_i(t).$$

This was verified numerically (maximum difference 3e-16).

The same argument shows two further identities:
- **Two groups.** The two-group $G_\rho^*$ score is a weighted contrast of
  the two group means of subject curves.
- **Inference unit.** The unit of inference is the subject curve, not the
  gap.

So every two-sample tool built for *samples of curves* applies to the
Wang-Chang estimand **without changing it**. This holds provided the
statistic is a functional of the group mean curves with equal subject
weights.

### Caveats specific to survival curves

1. **Subjects with a single censored gap** ($m_i=1$, $\delta=0$) are
   partially observed curves. They are known on $[0, C_i)$ only.
   - They enter the WC risk set but break the exact identity.
   - FDA has methods for partially observed (fragmentary) functions: Kraus
     2015 *JRSS-B* [NV]; the fragmentary-data bands of Liebl & Reimherr
     (below).
   - In PSG data these subjects are rare. In sparse clinical recurrent data
     they are common.
2. **Subject curves are step functions with binomial-type noise** of
   variance about $S(1-S)/m_i$.
   - This is heteroscedastic measurement error whose size depends on $m_i$.
   - FDA's measurement-error and sparse-curve machinery addresses exactly
     this. One example is PACE: Yao, Müller & Wang 2005 *JASA* [NV].
3. **The curves are monotone and bounded.**
   - Linear FDA operations on $S_i(t)$ are fine for means.
   - For modelling, transform: cloglog, quantile function, or log-quantile
     density (Petersen & Müller 2016 *AoS* [NV]).
4. **Weights.**
   - WC uses equal subject weights. That is what defines the estimand when
     $m_i$ is informative.
   - Precision-weighted FDA means, with weights
     $1/(\sigma_b^2+\sigma_w^2/m_i)$, are more efficient. They estimate a
     *different* curve unless $m_i$ is independent of $S_i$.
   - The difference between the two is itself a test of informative
     cluster size (roadmap 2a).

## 2. FDA tools the recurrent gap-time literature has not used

| # | FDA tool | What it adds for recurrent gap times | References / R |
|---|---|---|---|
| F1 | **L2-norm and F-type global tests with a Welch-Satterthwaite (two-cumulant chi-square-mixture) null approximation**, including Behrens-Fisher (unequal covariance) versions | A small-sample-calibrated global test of equal WC curves on the survival scale. Its target is $\int\{S_1-S_2\}^2$, not a hazard contrast, and it needs no covariance inversion. | Zhang 2013 *Analysis of Variance for Functional Data*, CRC [NV]; Zhang, Guo, Zhou & Cheng 2020 *JASA* 115:1011 (L2 two-sample, W-S approximation) [V]; `fdANOVA` (Górecki & Smaga) [NV] |
| F2 | **Heteroscedastic functional ANOVA and Wald-type permutation (WTPS)** | A studentized permutation that stays valid when group covariances differ: unequal frailty spread or unequal $m$ distributions. Direct small-sample fix for `wc_logrank_k()`. | Pauly, Brunner & Konietschke 2015 *JRSS-B* 77:461 [V]; `GFD`, `MANOVA.RM` [NV] |
| F3 | **Interval-wise testing** | Says *where* in gap time the groups differ (for example short bouts but not long ones), with interval-wise FWER control. Recurrent methods only give global tests or pointwise CIs. | Pini & Vantini 2017 *J Nonparametric Stat* 29:407 [V]; `fdatest` [V] |
| F4 | **Global envelope tests and graphical functional ANOVA** | Rank-envelope test with an exact graphical interpretation: the band shows which t drive rejection, and permutation makes it exact. | Mrkvička, Myllymäki, Jílek & Hahn 2020 *Kybernetika* [V]; `GET` (Myllymäki & Mrkvička, *JSS* 111(3), 2024) [V] |
| F5 | **Fast and fair simultaneous bands** | Closed-form bands that need no full covariance estimate. They handle fragmentary curves (caveat 1) and balance the false-positive rate across intervals of $t$. Alternative to the package's bootstrap max-t band. | Liebl & Reimherr, arXiv:1910.00131 (journal version unconfirmed) [V]; `ffscb` [V]; Degras 2011 *Stat Sinica* [NV] |
| F6 | **FPCA of subject gap curves** | Modes of variation of individual gap distributions, for example overall fragmentation versus tail heaviness, with subject-level scores as phenotypes. Recurrent methods summarise heterogeneity by a single scalar frailty. | Ramsay & Silverman 2005 [NV]; multilevel FPCA for nights within subjects: Di, Crainiceanu, Caffo & Punjabi 2009 *AoAS* 3:458 [V] |
| F7 | **Functional depth, functional boxplots, outlier detection** | Identify subjects or nights with aberrant gap distributions, such as scoring artifacts or apnea-driven fragmentation. Depth-based rank tests give robust group comparisons. | López-Pintado & Romo 2009 *JASA* [NV]; Sun & Genton 2011 *JCGS* [NV] |
| F8 | **Function-on-scalar regression on subject curves** | Covariate-adjusted WC curves **without proportional hazards**. The fitted $\beta(t)$ is the covariate effect on the marginal survival scale at each gap length. It comes with joint CIs. | Cui, Leroux, Smirnova & Crainiceanu 2022 *JCGS* 31:219, `fastFMM::fui` [V]; `refund::pffr` [NV]. Survival-literature analogue: pseudo-observation regression (Andersen, Klein & Rosthøj 2003 *Biometrika*) [NV]. Pseudo-observations for the *WC gap-time curve* appear not to exist. |
| F9 | **Distributional (Wasserstein / Fréchet) analysis** | Treat each subject's gap distribution as an object. Fréchet ANOVA tests mean *and* spread. Fréchet regression handles covariates. | Dubey & Müller 2019 *Biometrika* 106:803 [V per earlier survey]; `frechet` |
| F10 | **Bivariate-domain functional data / time-varying curves** | Index each subject's curve by gap length *and* time of night, $S_i(t\mid u)$. Test a gap-length × time-of-night interaction. Standardise over a common $u$ distribution. This is the principled fix for the recording-length confounding in section 3. | Functional mixed models on 2-D domains (Morris 2015 review [NV]); FUI extends to it |
| F11 | **Registration / time warping** | Align nights by sleep onset or sleep-cycle landmarks before computing curves. Separates phase (timing) variation from amplitude (distribution) variation. | Marron et al. 2015 *Stat Sci* [NV] |
| F12 | **Sparse / shrinkage reconstruction of subject curves** | Borrow strength for subjects with few gaps instead of using noisy step functions. Useful in clinical recurrent data, where $m_i$ is often 1–5. | Yao, Müller & Wang 2005 [NV] |

### Most useful for this package

- **For calibration:** F1 and F2. Both are designed for small-sample,
  unequal-covariance group comparisons of mean curves.
- **For the paper:** F3/F4. "Which bout lengths differ" is the question
  sleep researchers actually ask.
- **For regression:** F8. It answers the roadmap Phase 4 need for
  covariate adjustment without a PH assumption, and it keeps the WC
  estimand.
- **For dense data:** F6/F10. These capture heterogeneity and night
  structure that a scalar frailty cannot.

## 3. Why different recording lengths gave significant tests

Scripts:
- `data-raw/exploratory/recording-length/factorial.R`
- `data-raw/exploratory/recording-length/factorial-tod.R`

Outputs are saved next to them. 1000 replicates per cell, 20 vs 20
subjects, identical process in both arms, HC0 `G_0*`, α = 0.05.

| Generator | No drift, same windows | No drift, different windows | Drift, same windows | **Drift, different windows** | Drift, different windows, truncated to common 360 min |
|---|---|---|---|---|---|
| `tod.R` (no frailty) | 5.3% | 6.2% | 5.3% | **42.8%** | 5.2% |
| Frailty SD 0.55 | 6.8% | 6.5% | 6.6% | 8.1% | 7.0% |

Large-sample WC $S(t)$ at t = 2, 4, 8, 16 min, in the frailty/burst
generator:

| Case | S(2) | S(4) | S(8) | S(16) |
|---|---|---|---|---|
| Drift, 360–420-minute windows | 0.748 | 0.488 | 0.233 | 0.064 |
| Drift, 440–500-minute windows | 0.768 | 0.515 | 0.255 | 0.077 |
| No drift, both window ranges | within 0.007 of each other | | | |

**Explanation.**
- The WC estimand is the average, over subjects, of the distribution of
  *completed gaps observed inside that subject's window*.
- If the gap process is stationary, that distribution does not depend on
  the window. WC's dependent-censoring argument then holds, and different
  windows are harmless (5.3–6.2%).
- If the gap distribution drifts with elapsed time (longer bouts later in
  the night), a longer window adds more late, long gaps. The two arms then
  have **genuinely different WC curves**, even though the underlying
  process is identical.
- The test is not broken. It correctly detects a difference in an
  estimand that has been confounded by recording length.
- Neither drift alone nor different windows alone produces the effect.
  Truncating every record at a common window removes it.

**Why frailty hides it.** Between-subject variation inflates the variance
of the subject contributions $\psi_i$. The same estimand shift is then much
smaller relative to its standard error. The bias is still there, and power
to detect it grows with n.

**Consequences:**
1. Recommend a *common analysis window*, $\min_i C_i$ or a protocol-defined
   sleep period, whenever recording lengths differ by group.
2. Add a `window`/`truncate` helper. The same function serves 5.1 in the
   roadmap.
3. Report a drift diagnostic: gap quantiles against elapsed time.
4. In the long run, use a time-of-night-standardised estimand (F10;
   roadmap direction 4).

In the frailty runs, the 6.5–7% background under every null configuration
is the small-sample over-rejection, not a window effect. See
`docs/small-sample-correction.md`.
