# Balanced 14 vs 14 anomaly of the effective-df references: diagnosis and a CR2 / Bell-McCaffrey prototype

Local exploratory run, 2026-12-21. Script: `prototype.R` in this directory.
Nothing under `R/` was changed. This addresses "Open issues" item 1 of
`docs/small-sample-correction.md`.

**Notation.** `rho` here is the G-rho rank weight of `wc_logrank()` (0 =
log-rank analogue, 1 = Peto-Prentice analogue), as in the docs. It is not a
within-subject correlation. Within-subject correlation comes from the
lognormal frailty, `frail_sd` = 0 (none) or 0.55 (the docs' default,
moderate). The anomaly in the docs occurs with frailty 0.55 and `rho = 0`.
**With no frailty there is no anomaly** (jackknife_df 4.8% at 14 vs 14).

## 1. Reproduction

Generator: `data-raw/exploratory/small-sample/gen.R`, the one behind
`calib.R` and `calib-df.R`. Before running anything, I checked that the
package reproduces the old `calib.R` p-values exactly for the same seeds.

14 vs 14, frailty 0.55, `rho = 0`, 4,000 null replicates (MC SE 0.35):

| asymptotic | hc0_df | jackknife_df |
|---|---|---|
| 7.8 | 6.6 | **6.5** |

- The anomaly reproduces. The docs had 6.7% (3,000 replicates). Pooled over
  both runs, jackknife_df is about 6.6%.
- The first 1,500 replicates alone gave 5.5%, so runs of 1,500 or fewer
  replicates can miss it.
- The same excess appears at 28 vs 28: 6.1% (1,000 replicates, MC SE 0.7).
  It is a property of balanced designs with frailty, not of n = 28.

## 2. Diagnosis

Same 4,000 replicates. "Var(G)" is the Monte Carlo variance of the score.

| Check | Result | Reading |
|---|---|---|
| Bias: mean V / Var(G) | jackknife 1.05; HC0 0.90; CR2 0.99 | Not bias. The jackknife errs upward. |
| Numerator: \|G\| / SD_MC(G) > 1.96 | 4.9%; kurtosis of G 2.77 | G is normal. |
| df: Satterthwaite df of V_jk across replicates, 2 E(V)^2 / Var(V) | 23.0, against a median nu_hat of 20.4 | nu_hat is right or slightly small, so the df is not too large. |
| Jackknife with the oracle fixed df (23) | **6.5%** | Even the correct df does not fix it. |
| Jackknife T with V and nu_hat taken from a different replicate | **4.4%** | Removing the G-V dependence removes the excess. |
| cor(G^2, V_jk) | **-0.33** (HC0 -0.15; 7 vs 21: +0.17) | Large \|G\| comes with small V. |
| Size by nu_hat tercile (low / mid / high) | 2.3 / 5.9 / 11.3% | As in the docs. |
| Label-free variance (exact permutation variance of G) | 4.7%; cor(G^2, V) = +0.17 | Making V label-free restores size. |

**Plain-words diagnosis.**

- The variance estimate is not biased low, its df is not too large, and the
  score numerator is normal.
- The over-rejection comes from **dependence between the score and its
  variance estimate**: samples with a large score tend to have a small
  estimated variance.
- The dependence enters through the plug-in at-risk group fractions e_t
  used in psi_i (and in each jackknife refit). With frailty, a few
  high-frailty subjects make up the late risk sets.
  - When by chance they fall mostly in one arm, the score is large
    (cor(|G|, late-time e_t (1 - e_t)) = -0.45).
  - At the same time e_t is near 0 or 1 there, so Z_i - e_t is near 0 for
    those subjects, and their late-time contribution to psi_i, and hence to
    V, is shrunk.
- Replacing e_t by its null value n1/n makes V label-free in a balanced
  design. That reverses the sign of the correlation and gives 4.7%.
- In unbalanced designs (7 vs 21) the correlation is positive, so the same
  mechanism does not produce over-rejection there.
- This is the "independence of G and V" condition (c) of
  `docs/jackknife-theory.md` Section 5. **No degrees-of-freedom correction
  can remove it.** The theory note's Edgeworth heuristic attributes it to
  skewness, but here the design is balanced and G is symmetric. The cause is
  the label dependence of V.

## 3. CR2 / Bell-McCaffrey prototype (`cr2_bm()` in `prototype.R`)

**The null fit as a linear model.** The null WRS fit is a weighted
least-squares fit of dN_it on R_it, with one coefficient dLambda_t per event
time and weights 1/R_it.

- Its hat matrix is block-diagonal over t, with (H_t)_ij = h_it =
  R_it / risk_t. This is an oblique projection, and dM_hat_t = (I - H_t) dM_t.
- The score is G = sum_i sum_t c_it r_it, with c_it = w_t (Z_i - e_t) / n
  and r = dM_hat.
- Equivalently, G = n^-1 sum_i Z_i a_i, with label-free a_i = sum_t w_t
  dM_hat_it and sum_i a_i = 0.

**Working model and CR2 adjustment.** Take dM_it independent over (i, t),
with variance phi_it.

- "Poisson" working model: phi_it = R_it dLambda_t / m_i*. This is the
  variance of the 1/m*-weighted count.
- Variant "R": phi_it = R_it dLambda_t.

Under the working model, E r_it^2 = phi_it (1 - 2 h_it) + h_it^2 Phi_t, with
Phi_t = sum_j phi_jt. CR2 rescales each residual by A_it = sqrt(phi_it /
E r_it^2). A_i is diagonal because residuals at different times involve
disjoint errors. Then psi2_i = n sum_t c_it A_it r_it, and V_CR2 =
sum_i psi2_i^2 / n^2 is exactly unbiased under the working model.

**Bell-McCaffrey df.** With b_it = c_it A_it, V_CR2 = eps' (sum_i p_i p_i')
eps, and

    Omega_ij = sum_t b_it b_jt [delta_ij phi_it - h_jt phi_it - h_it phi_jt + h_it h_jt Phi_t],
    nu_BM = (tr Omega)^2 / ||Omega||_F^2,

the Satterthwaite df for Gaussian errors (for q = 1, the AHT test reduces to
t(nu_BM)). The cost is O(n^2 T) with no refits.

**Correctness check.** In the pilot, the script's jackknife_df and hc0_df
p-values match `wc_logrank()` to 6 decimals.

## 4. Results

Rejection % at 5%. Cells 1-6 use 1,000 replicates (MC SE 0.69), except
14 vs 14 with frailty 0.55, which uses 4,000 (MC SE 0.35). BF cells are from
the supplementary run (1,000 replicates).

| Cell | rho | jackknife_df | hc0_df | CR2 + nu_BM | CR2(R) + nu_BM | CR2 + nu_hat | jackknife + nu_BM |
|---|---|---|---|---|---|---|---|
| 14v14, no frailty | 0 | 4.8 | 4.7 | 4.1 | 4.1 | 4.6 | 4.9 |
| 14v14, frailty 0.55 | 0 | **6.5** | 6.6 | **4.6** | 5.4 | 5.6 | 5.5 |
| 7v21, no frailty | 0 | 2.7 | 2.4 | 2.0 | 2.0 | 2.4 | 2.8 |
| 7v21, frailty 0.55 | 0 | 4.7 | 3.9 | 2.5 | 3.3 | 3.5 | 3.4 |
| 28v28, no frailty | 0 | 5.4 | 5.0 | 4.7 | 4.7 | 4.8 | 5.4 |
| 28v28, frailty 0.55 | 0 | 6.1 | 6.4 | 4.8 | 5.7 | 5.6 | 5.3 |
| 14v14, no frailty | 1 | 5.3 | 4.4 | 3.5 | 3.5 | 4.0 | 5.2 |
| 14v14, frailty 0.55 | 1 | 5.3 | 5.0 | 3.9 | 4.2 | 4.9 | 4.7 |
| 7v21, no frailty | 1 | 3.0 | 2.2 | 1.7 | 1.6 | 1.8 | 2.3 |
| 7v21, frailty 0.55 | 1 | 3.9 | 3.2 | 2.3 | 2.7 | 3.1 | 3.0 |
| 28v28, no frailty | 1 | 4.4 | 4.4 | 4.1 | 4.1 | 4.2 | 4.5 |
| 28v28, frailty 0.55 | 1 | 5.0 | 4.9 | 4.1 | 4.4 | 4.7 | 4.5 |
| BF 7v21 (SD 0.3 / 0.9) | 0 | 4.5 | 4.8 | 2.4 | 2.7 | 4.3 | 3.5 |
| BF reversed (SD 0.9 / 0.3) | 0 | 9.8 | 8.6 | 6.0 | 6.9 | 8.7 | 7.4 |
| BF 7v21 | 1 | 3.8 | 3.0 | 1.4 | 1.1 | 2.9 | 1.9 |
| BF reversed | 1 | 4.9 | 3.6 | 3.2 | 3.7 | 3.0 | 4.0 |

Medians of nu (14v14, frailty 0.55, rho = 0):

- nu_BM 12.5 and nu_BM(R) 21.0, against jackknife nu_hat 20.4;
- the true df of V_CR2 across replicates is 29.8.

Diagnostic-only columns (in the CSVs; not candidates, because neither is
valid when the arms are not exchangeable):

- Label-free permutation variance: 4.0-5.4% in every exchangeable cell, but
  1.6% (BF) and 24.4% (BF reversed).
- Fixed-fraction HC0, psi_i = (Z_i - n1/n) a_i: 2.6-2.9% at 7 vs 21 and
  8.2% in BF reversed.

**Reading.**

- CR2 + nu_BM brings the two anomalous cells to nominal (4.6% and 4.8%),
  **but for the wrong reason.**
  - The CR2 variance is no less correlated with G^2 than HC0 (-0.16).
  - The working-model df (median 12.5) is far below the df that V_CR2
    actually has (about 30).
  - The test is simply more conservative everywhere, so it overshoots
    wherever there was no problem:
    - 2.0-2.5% at 7 vs 21 (both frailty levels; jackknife_df 2.7-4.7);
    - 3.5-4.1% at 14 vs 14 without frailty and at rho = 1;
    - 1.4-2.4% in the BF cell.
  - Its one real gain is the BF reversed cell: 6.0%, against jackknife 9.8%.
    This matches the working-model-df result in the docs (6.3%).
- The variants without the full working-model df (CR2(R), CR2 + nu_hat,
  jackknife + nu_BM) sit between the two: they leave 5.3-5.7% in the
  anomalous cells and are still conservative at 7 vs 21.

## 5. Conclusions

1. The anomaly is real (about 6.5% at 14 vs 14 and 6.1% at 28 vs 28 with
   frailty, rho = 0). It is caused by the score and its variance estimate
   being dependent through the plug-in at-risk fractions. Variance bias, df
   and non-normality are each ruled out.
2. The CR2 / Bell-McCaffrey AHT reference does not fix the mechanism. It
   trades the 1.5-point excess in balanced frailty cells for 1-3 points of
   conservatism in unbalanced and no-frailty cells. **Not worth putting in
   the package as a default**, and not as a general option either.
3. What the package should change is documentation, not code.
   - In `docs/small-sample-correction.md` "Open issues" item 1 and in
     `docs/jackknife-theory.md` Section 5: replace "cause unexplained /
     candidate fix: Bell-McCaffrey" with the explanation above. The
     dependence comes from the label-dependent e_t, which matters even in
     balanced designs where G is symmetric, and the BM/AHT df was tried and
     rejected.
   - The `wc_logrank()` roxygen and the `.inference_nu_check()` advice
     (permutation when the smallest arm < 15 or nu_hat < 20) already cover
     14 vs 14. For 28 vs 28 (nu_hat about 30, size 6.1%) the advice could
     add: "with balanced arms, frailty and rho = 0, prefer permutation or a
     truncated analysis even when nu_hat >= 20."
4. A possible future direction, untested here: shrink e_t toward n1/n only in
   the variance (for example in proportion to the effective number at risk),
   so V keeps arm-specific heterogeneity early but loses the late-time label
   dependence. It would need the BF cells to show that it keeps the
   jackknife's robustness.

## 6. Files and cost

- `results-4000-{raw.rds,summary.csv}`: the 14v14, frailty 0.55 cell.
- `results-1000-{raw.rds,summary.csv}`: cells 1 and 3-6.
- `results-1000-supp-{raw.rds,summary.csv}`: cells 4, 7 and 8, with the
  fixed-fraction column. Cell 4 reproduces the main run exactly.
- `checkpoints/`, and `run-*.log`.

The main runs predate the `V_fe` / `p_fedf` columns and the BF cells; every
other column is identical.

Measured single-core time per replicate (both rho):

| Cell | Seconds |
|---|---|
| 14v14, either frailty | 0.044 |
| 7v21, no frailty | 0.044 |
| 7v21, frailty 0.55 | 0.075 |
| 28v28 | 0.08-0.10 |
| BF, BF reversed | 0.035 |

That is about 0.46 s per replicate over all 8 cells. A full run at the
default 4,000 replicates per cell is about 31 core-minutes, **about 7 minutes
on 5 cores**:

    Rscript data-raw/df-correction-14v14/prototype.R 4000 5

## 7. Partial shrinkage of e_t in the variance (local run, 2026-12-22)

The untested idea of Section 5, item 4. Columns `p_sh1`, `p_sh3`, `p_sh10`
of `prototype.R`: the HC0 contributions use
e~_t = l_t n1/n + (1 - l_t) e_t, with l_t = kappa / (kappa + number of
subjects at risk at t), kappa = 1, 3, 10, and the t(nu_hat) reference; G is
unchanged. kappa = 0 reproduces HC0 exactly (checked on every replicate);
kappa = Inf is the fixed-fraction `p_fedf`. 4,000 replicates per cell
(MC SE 0.35), all 8 cells, both rho (`results-4000-shrink-summary.csv`,
`run-4000-shrink.log`).

Rejection % at 5%, rho = 0:

| Cell | jackknife_df | hc0_df | kappa 1 | kappa 3 | kappa 10 | fixed n1/n |
|---|---|---|---|---|---|---|
| 14v14, no frailty | 4.9 | 4.5 | 4.5 | 4.5 | 4.5 | 4.4 |
| 14v14, frailty 0.55 | 6.5 | 6.6 | 6.5 | 6.1 | 5.5 | 3.3 |
| 28v28, no frailty | 5.0 | 4.7 | 4.7 | 4.7 | 4.7 | 4.7 |
| 28v28, frailty 0.55 | 5.7 | 6.0 | 6.0 | 5.9 | 5.5 | 4.0 |
| 7v21, no frailty | 3.3 | 2.5 | 2.5 | 2.5 | 2.5 | 2.4 |
| 7v21, frailty 0.55 | 5.8 | 4.6 | 4.5 | 4.4 | 4.1 | 3.0 |
| BF (SD 0.3 / 0.9) | 3.8 | 4.2 | 4.0 | 3.9 | 3.5 | 2.3 |
| BF reversed (0.9 / 0.3) | 10.1 | 8.2 | 8.2 | 8.2 | 8.0 | 7.8 |

At rho = 1 every shrinkage variant is within 0.2 point of hc0_df (2.3-5.0%).

**Conclusion: not adopted.**

- Shrinkage removes the balanced-frailty excess only in proportion to how
  far it goes: kappa = 10 takes 14v14 from 6.6% to 5.5% and 28v28 from 6.0%
  to 5.5%; full shrinkage overshoots to 3.3-4.0%.
- It does nothing for the non-exchangeable case (BF reversed 8.0-8.2%),
  which the JHPCE calibration runs show is the larger practical problem.
- It makes the unbalanced and BF cells more conservative (7v21 with
  frailty 4.6% to 4.1%; BF 4.2% to 3.5%).
- It is an HC0 modification; the default jackknife would need its own
  version, which would remove the jackknife's advantage in the 7v21 cells.
- `rho = 1` with the jackknife (3.2-5.3% in these cells, 2.4-5.8% in the
  JHPCE calibration runs) remains the better advice when frailty is likely.
