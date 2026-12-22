# Sisuma and Sankaran (2022, METRON): what the paper specifies, and reproduction of Table 1

Paper: Sisuma MS, Sankaran PG (2022). Non-parametric test of recurrent
cumulative incidence functions for competing risks models. *METRON*, 80,
331-342. doi:10.1007/s40300-022-00228-x. Read 2026-12-22 (PDF in `pubs/`,
not distributed).

## What the paper specifies, against `ss_rcif_equal_causes_test()`

| Item | Paper | Package |
|---|---|---|
| Survival in the RCIF | Equation 2.8: S = exp(-Lambda), Lambda the WC-weighted cumulative hazard | Same (`ss_rcif()`, `S <- exp(-Lambda)`) |
| Cause-specific counting process | Equation 2.13: `a_i I(m_il >= 2) / m_il` with a cause-specific count `m_il` | `cause_weighting = "literal_eq15"` (the same printed form as Equation 15 of the 2023 *Statistica* paper); default `"shared"` uses the subject's `m_i*`. The literal form appears in both papers, so the non-additivity caveat applies to the METRON test too |
| Contrast | Equation 2.18: v_l(t) = integral of w d(F_l - F/k), at tau = largest monitoring time | Same (`.integrated_rcif_contrast()`, `tau = Inf`) |
| Statistic | Equation 2.19: Z = v' Sigma^- v, generalized inverse; chi-square(k - 1) (Theorem 2.1) | Helmert contrasts of v, Wald form; same rank |
| Covariance | Bootstrap: "draw observations with replacement from T_i1, ..., T_im_i, i = 1, ..., n", b replicates, (1/b) sum (v - v^a)^2 | `variance = "bootstrap"` resamples subjects. The paper's wording does not say whether subjects or gaps are resampled; resampling subjects keeps the within-subject dependence that the frailty model creates. The paper centres at the observed v (not the bootstrap mean); the package uses `cov()` (bootstrap mean) |
| Reference | chi-square(k - 1) | `p.value.chisq` (bootstrap); default jackknife uses an F reference |
| Weights | w = 1, sqrt(n), F_j, F; a(C_i) = 2 (simulation) or 1 (data) | `weight = NULL` (w = 1) or a function of the curve (w = F). Cause-specific F_j is not supported. `subject_weight = "one"` (a constant a_i cancels) |

Observations:

- **w = sqrt(n) is a constant**, so its statistic equals that of w = 1
  (Table 2: 21.17422 and 21.17423). The differences between the w = 1 and
  w = sqrt(n) rows of Table 1 (for example 0.0587 vs 0.051 at the null,
  n = 200) are therefore Monte Carlo and bootstrap noise: with 500
  replicates the Monte Carlo SE of a 5% rate is about 1 point.
- Equation 3.1 prints `lambda_l^alpha` in the denominator; under the stated
  hazards (cumulative z lambda_l t^alpha, z ~ Exp(1)) the marginal is
  F_l(t) = lambda_l t^alpha / (sum(lambda) t^alpha + 1), without the
  exponent. Probably a typo; it does not affect the nonparametric test.
- The warranty data of Section 4 (172 vehicles, Somboonsavatdee and Sen
  2015) are described as masked and are not public, so Table 2 cannot be
  reproduced.

## Table 1 reproduction (`simulate.R`, `simulate.sbatch`)

Design exactly as Section 3 (see the script header); 500 replicates and
500 bootstrap draws per cell, as in the paper. Each replicate gives four
p-values: the paper's method (subject bootstrap covariance, chi-square) and
the package default (jackknife, F), each with w = 1 and w = F.

Local run: cell 1 (null, n = 100). JHPCE: all 12 cells
(`sbatch data-raw/metron-table1/simulate.sbatch`).

Results so far (local, cell 1 only; `results-local-cell1-500-500-summary.csv`,
`run-cell1.log`; 38 minutes on 5 cores). These files are named apart from
the JHPCE results so the combine step does not overwrite them.

Null cell (lambda = 1, 1, 1; n = 100; 500 replicates; MC SE about 1
point), rejection % at 5%:

| Method | w = 1 | w = F |
|---|---|---|
| Paper, Table 1 (bootstrap, chi-square) | 6.7 | 5.0 |
| Package, bootstrap covariance + chi-square (paper's method) | 6.8 | 7.0 |
| Package default, jackknife + F | 4.2 | 5.4 |

- With w = 1 the package reproduces the paper's size (6.8% vs 6.7%).
- With w = F the package gives 7.0% against 5.0% printed, about 2 Monte
  Carlo SE apart; the full JHPCE run (n = 200 too) will show whether this
  is chance.
- The paper's bootstrap/chi-square method is slightly oversized, as the
  package's earlier RCIF simulations found (`data-raw/ss-rcif-causes/`);
  the jackknife default is calibrated here (4.2%, 5.4%).
- Mean 19.2 completed gaps per subject.

Remaining cells (power, and n = 200): pending (JHPCE).
