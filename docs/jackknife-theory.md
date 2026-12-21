# Theory for the `jackknife_df` reference

**Short answer (2026-12-16).** No proof existed before this note. The
manuscript says the reference is "justified by the simulations below rather
than by a published theorem". Part of it can be proved; part of it cannot.

- **Provable with standard tools.**
  - (i) The jackknife covariance is consistent and agrees to first order with
    the influence-function variance.
  - (ii) Its bias is upward, never downward (Efron–Stein).
  - (iii) $\hat\nu$ is exactly the Satterthwaite / Wishart moment-matching
    degrees of freedom, with a closed-form limit $\hat\nu/n \to 2/(\kappa-1)$.
  - (iv) The F reference is therefore asymptotically exact: $\hat\nu \to
    \infty$, so it reduces to the chi-square test.
- **Not provable in closed form.** Small-sample exactness. The F reference is
  exact only if $V$ is a scaled Wishart matrix independent of $G$, which
  heavy-tailed, skewed subject scores violate. An Edgeworth argument shows
  which second-order term the correction captures (kurtosis) and which it
  misses (skewness, through the dependence between $G$ and $V$). This part
  needs simulation, as for every Satterthwaite-type test, including the
  published approximate Hotelling tests for cluster-robust variances.

The precise statements and proof sketches follow. Section 6 gives suggested
manuscript wording. Appendix A gives full proofs for gap times on a finite
(epoch) grid. It also proves that every subject score is bounded by
$1 + 1/\rho$ for $\rho > 0$, with no truncation needed. At $\rho = 0$ the
bound is $1 + \Lambda(\tau)$, which is unbounded when $\tau = \infty$; this
is the reason for the slow convergence seen in the null grid.

## 1. Setting

The data are independent and identically distributed subject histories
$X_1,\dots,X_n$. Each $X_i$ holds the group label $Z_i$, the observation
window and the gaps, so the gap count $m_i$ may depend on a frailty. Luo and
Huang's statistic is a functional of the empirical measure $\mathbb P_n$ of
the $X_i$:

$$
G = \Phi(\mathbb P_n) = \int_0^\tau W_n(t)\,\{dN^w_1(t) - \hat e(t)\,dN^w(t)\},
$$

where:

- $N^w$ is the weighted counting process and $Y^w$ the weighted risk set
  (weight $1/m_i^*$ per completed gap);
- $\hat e(t)$ is the weighted fraction at risk in group 1;
- $W_n$ is the rank weight, equal to 1 at $\rho=0$ and to the pooled WC survival at $\rho=1$.

The statistic is **symmetric** in $X_1,\dots,X_n$. For $K$ groups $G$ is a
$q = K-1$ vector.

**Regularity (R).**

- The weighted risk set at $\tau$ is bounded away from zero in probability:
  $\mathbb E\, Y^w(\tau) > 0$.
- $E\lVert\psi\rVert^4 < \infty$ for the influence function below. Bounded
  numbers of gaps per subject in $[0,\tau]$ are sufficient.

## 2. Asymptotic linearity

**Proposition 1** (Luo & Huang 2011, with the standard functional delta
method). Under (R) and the null of equal WC marginal gap-time survival,

$$
\sqrt n\, G = n^{-1/2}\sum_{i=1}^n \psi_i + o_p(1),
\qquad
\psi_i = \sum_{j \le m_i^*} \frac{1}{m_i^*}\int_0^\tau w(t)\{Z_i - e(t)\}\,dM_{ij}(t),
$$

where $w$ and $e$ are the population limits of $W_n$ and $\hat e$, and
$M_{ij}$ is the gap-$j$ counting-process martingale under the common marginal
hazard.

*Sketch.* The map $\mathbb P \mapsto (Y^w, N^w, N^w_1)$ is linear. The map
from these to $G$ is a composition of ratios and integrals:

- $\hat e = Y^w_1/Y^w$;
- $W_n$ is a product integral of $dN^w/Y^w$;
- $G$ is the integral of $W_n$ against $dN^w_1 - \hat e\, dN^w$.

Under (R) every denominator is bounded away from zero on $[0,\tau]$. So $\Phi$
is Hadamard differentiable, and in fact Fréchet differentiable in the sup norm
on the relevant processes (Andersen, Borgan, Gill & Keiding 1993, Section II.8
and IV.3). The influence function is the displayed $\psi_i$. The terms from
estimating $e$ and $W$ vanish to first order, because under the null they
multiply $\int \{dN^w_1 - e\,dN^w\}$, which has mean zero. This is the same
cancellation as in the ordinary log-rank test.

This is why the HC0 sandwich $V = n^{-2}\sum_i \hat\psi_i \hat\psi_i^\top$ is
consistent: $nV \to \Sigma = \operatorname{Var}\psi$. It is Luo and Huang's
variance.

## 3. The jackknife covariance

Write $G_{(-i)} = \Phi(\mathbb P_{n,-i})$ for the statistic recomputed without
subject $i$. Recomputing means refitting the pooled risk set, hazard, rank
weight and group fractions, as the code does. Define

$$
V_J = \frac{n-1}{n}\sum_{i=1}^n (G_{(-i)} - \bar G_{(-)})(G_{(-i)} - \bar G_{(-)})^\top .
$$

**Proposition 2** (consistency and first-order equivalence). Under (R),
$nV_J \to_p \Sigma$. Moreover,

$$
V_J = \frac{1}{n(n-1)}\sum_i(\hat\psi_i - \bar\psi)(\hat\psi_i - \bar\psi)^\top\{1 + O_p(n^{-1/2})\}.
$$

*Sketch.* For a functional that is Fréchet differentiable at $\mathbb P$, the
pseudo-values satisfy

$$
(n-1)\,(G - G_{(-i)}) = \psi_i - \bar\psi + R_i,
\qquad \max_i \lVert R_i\rVert = o_p(1).
$$

Substitution gives the display. Consistency of the jackknife variance for such
functionals is in Shao & Tu (1995, Chapter 2). For a sample mean the equivalence is exact.

Numerical check: `data-raw/jackknife-theory/check.R`, run 2026-12-16 on
the PSG-shaped generator with arms of $n/4$ and $3n/4$. Only 20 data sets per
row, so the medians are rough. "Centered" is
$V_c = \sum(\hat\psi_i-\bar\psi)^2/\{n(n-1)\}$.

| $n$ | $\rho$ | median $V_J/V_c$ | median $V_{HC0}/V_c$ |
|---|---|---|---|
| 28  | 0 | 1.121 | 0.982 |
| 28  | 1 | 1.079 | 0.979 |
| 112 | 0 | 1.045 | 0.994 |
| 112 | 1 | 1.022 | 0.997 |
| 448 | 0 | 1.013 | 0.999 |
| 448 | 1 | 1.005 | 0.998 |

Both ratios tend to 1, as Proposition 2 says. The excess of $V_J$ shrinks at
roughly the rate $1/\sqrt n$ or faster. The direction of the excess is the
content of the next result.

**Proposition 3** (upward bias; Efron & Stein 1981). Let $S$ be any symmetric
statistic of $n-1$ iid arguments with finite variance. Then

$$
\operatorname{Var} S(X_1,\dots,X_{n-1}) \le
\mathbb E \sum_{i=1}^n (S_{(-i)} - \bar S_{(-)})^2 ,
$$

with equality if and only if $S$ is additive (linear in the $X_i$). Applied
to each linear combination $a^\top G$,

$$
\mathbb E\, V_J \succeq \tfrac{n-1}{n}\operatorname{Var}(G_{n-1})
$$

in the positive-semidefinite order. The right side equals $\operatorname{Var}(G_n)$
for linear statistics, and agrees with it up to $O(n^{-2})$ in general.

*Proof.* This is the Efron–Stein inequality applied to $a^\top G$. The excess
on the right is the sum of the variances of the second- and higher-order
Hoeffding (ANOVA) components of $G$. Those components exist here because of
the estimated hazard, the estimated rank weight and the estimated group
fractions.

Interpretation:

- The HC0 sandwich plugs in estimated nuisance parameters and is biased
  downward in small samples. This is the same leverage effect as HC0 in linear
  regression.
- The jackknife cannot be biased downward.
- In linear regression the delete-one jackknife covariance is essentially
  HC3 (MacKinnon & White 1985). That estimator is known to correct the leverage
  bias of HC0 and to err slightly on the conservative side. The 1.12 ratio at
  $n=28$ is the analogue here.

**What Propositions 2–3 do not explain.** In the simulations the mean of $V$
was already close to $\operatorname{Var}(G)$, so bias was not the main cause
of the chi-square over-rejection. The main cause is the *variability* of $V$,
which Section 4 addresses.

## 4. The degrees of freedom $\hat\nu$

Write any of these covariance estimators as $V = \sum_{i=1}^n c_i c_i^\top$:

- $c_i = \hat\psi_i/n$ for HC0;
- $c_i = \sqrt{(n-1)/n}\,(G_{(-i)}-\bar G_{(-)})$ for the jackknife.

**Lemma 4** (Wishart moment identity). If $W \sim \text{Wishart}_q(\nu,
\Sigma/\nu)$, then $\mathbb E W = \Sigma$ and

$$
\mathbb E\lVert W - \Sigma\rVert_F^2 = \frac{\operatorname{tr}(\Sigma^2) + \operatorname{tr}(\Sigma)^2}{\nu}.
$$

*Proof.* Write $W = \nu^{-1}\sum_{k=1}^\nu x_k x_k^\top$ with $x_k \sim
N(0,\Sigma)$ iid. Then $\mathbb E\lVert W-\Sigma\rVert_F^2 = \nu^{-1}\,\mathbb
E\lVert xx^\top - \Sigma\rVert_F^2$. Also $\mathbb E\lVert xx^\top\rVert_F^2 =
\mathbb E (x^\top x)^2 = \operatorname{tr}(\Sigma)^2 + 2\operatorname{tr}(\Sigma^2)$
by Isserlis' theorem. Subtracting $\lVert\Sigma\rVert_F^2 =
\operatorname{tr}(\Sigma^2)$ gives the result.

**Proposition 5** ($\hat\nu$ is the moment-matching df). For $V = \sum_i c_i
c_i^\top$ with independent mean-zero $c_i$,

$$
\mathbb E\lVert V - \mathbb E V\rVert_F^2 = \sum_i \mathbb E\lVert c_ic_i^\top - \mathbb E c_ic_i^\top\rVert_F^2 .
$$

Equating this with Lemma 4, and replacing each expectation by its plug-in
($\Sigma \to V$, $\mathbb E c_ic_i^\top \to V/n$), gives exactly the package's

$$
\hat\nu = \frac{\operatorname{tr}(V^2) + \operatorname{tr}(V)^2}
{\sum_i \lVert c_ic_i^\top - V/n\rVert_F^2}.
$$

For $q=1$ this is Satterthwaite's (1946) $\nu = 2(\mathbb E V)^2/\operatorname{Var}V$.

**Corollary 6** (closed-form limit). For $q=1$ and HC0, $\hat\nu = 2n\,\hat
m_2^2/(\hat m_4 - \hat m_2^2) = 2n/(\hat\kappa - 1)$, where $\hat m_r = n^{-1}\sum\hat\psi_i^r$
and $\hat\kappa = \hat m_4/\hat m_2^2$ is the (uncentred) kurtosis of the
subject scores. Hence

$$
\hat\nu/n \to_p 2/(\kappa - 1).
$$

By Proposition 2 the jackknife version has the same limit. Two cases:

- Normal scores ($\kappa = 3$) give $\hat\nu \approx n$, the $t_n$ test.
- Heavy-tailed scores give $\hat\nu \ll n$. With $\kappa = 7$, $\hat\nu
  \approx n/3$.

This is the sense in which the paper's sentence "$V$ behaves like a variance
estimate with far fewer degrees of freedom than subjects" is a theorem
rather than a metaphor.

Check against the HPC run (`data-raw/wc-logrank-k-diagnostics/results.csv`,
5,000 replicates per design, medians):

| design | $\rho$ | $q$ | observed $\hat\nu/n$ | $2/(\hat\kappa-1)$ |
|---|---|---|---|---|
| BF 7 vs 21 | 0 | 1 | 0.769 | 0.818 |
| BF 7 vs 21, reversed | 0 | 1 | 0.315 | 0.354 |
| BF 7 vs 21 | 1 | 1 | 1.867 | 1.970 |
| BF 7 vs 21, reversed | 1 | 1 | 0.370 | 0.414 |
| original unbalanced, $K=3$ | 0 | 2 | 0.353 | 0.362 |
| unbalanced 4×N, $K=3$ | 0 | 2 | 0.264 | 0.246 |
| unbalanced 4×N, $K=3$ | 1 | 2 | 0.869 | 0.746 |

- For $q=1$ the formula holds up to the gap between a median of ratios and a
  ratio of medians.
- For $q=2$ it is only a guide, because Lemma 4 then also involves the cross
  moments.
- $\hat\nu/n$ can exceed 1, as in BF 7 vs 21 at $\rho=1$. That happens when
  the scores are *lighter*-tailed than normal ($\kappa<3$), and the reference
  is then slightly more liberal than $t_n$.

**Null-grid check (HPC run 8, `data-raw/wc-logrank-null-grid/results-summary.csv`).**
Two arms, 1:3, n = 12–272 subjects, about 20, 200 and 2,000 gaps per subject,
2,000 replicates per cell. Observed median $\hat\nu/n$ against $2/(\hat\kappa-1)$:

- **$\rho = 1$: Corollary 6 holds as stated.**
  - The kurtosis settles at about 5.5 for every gap count.
  - $\hat\nu/n \to 0.44$, matching the prediction to two decimals at 272
    subjects (0.436 vs 0.436). The fitted growth is $\hat\nu \propto n^{0.87}$
    over n = 28–272.
  - The number of gaps per subject has no effect: $\hat\nu$ = 61, 60, 61 at
    136 subjects.
- **$\rho = 0$: the formula still matches cell by cell** (e.g. 0.147 vs 0.151
    at 272 subjects with 20 gaps), **but $\hat\kappa$ is not converging.** It
    rises from 3.6 to 14.3 (20 gaps) and from 3.7 to 10.1 (2,000 gaps) as n
    goes from 12 to 272. $\hat\nu$ grows only like $n^{0.53}$.
  - This is what one expects when $E\psi^4$ is infinite or very large.
  - With `tau = Inf` the integral runs to the largest observed gap. There
    the weighted risk set is nearly empty and condition (R) fails.
  - At $\rho = 1$ the weight $\hat S(t-)$ shrinks those late increments and
    restores the moment condition.
  - Larger n reaches further into the tail, so the sample kurtosis keeps
    growing.

Consequences:

- At $\rho = 0$ without truncation, Proposition 7 still applies as long as
  $\hat\nu \to \infty$, which the grid shows. But the rate is slower than
  $n$, so the F correction stays needed at larger n than at $\rho = 1$.
- Corollary 6's "constant $\kappa$" form should be stated under (R), i.e.
  with $\tau$ inside the support.
- A truncation $\tau$ (for example the 90th percentile of pooled gaps) would
  give a finite $\kappa$ and $\hat\nu \propto n$ at $\rho = 0$ too. This is
  an argument for reporting a truncated sensitivity analysis, not for
  changing the default.

**Truncated null-grid check (HPC run 9,
`data-raw/wc-logrank-null-grid/results-summary-tau90.csv`).** The same grid
with $\tau$ at the 90th percentile of pooled gaps confirms this. At
$\rho = 0$ the kurtosis levels off (7.3, 6.1 and 5.6 at 272 subjects for
20, 200 and 2,000 gaps, against 14.3, 10.9 and 10.1 untruncated),
$\hat\nu/n$ settles at 0.32–0.43, and $2/(\hat\kappa-1)$ matches the median
$\hat\nu/n$ to within 0.015 for n ≥ 60. Fitted growth is
$\hat\nu \propto n^{0.75\text{–}0.83}$ over n = 28–272 (untruncated
$n^{0.53}$). The jackknife sizes at $\rho = 0$ fall to 4.0–5.9% for
n ≥ 28.

**Proposition 7** (asymptotic validity). Under (R) and $H_0$,
$T^2 = G^\top V_J^{-}G \to_d \chi^2_q$ (Propositions 1–2). By Corollary 6,
$\hat\nu \to \infty$ in probability, and

$$
q\,F_{q,\hat\nu-q+1}^{-1}(1-\alpha)\,\frac{\hat\nu}{\hat\nu-q+1} \to \chi^2_{q,1-\alpha}.
$$

So the `jackknife_df` test has asymptotic size $\alpha$. Under a fixed
alternative, $T^2 \to \infty$ while the critical value stays bounded, so the
test is consistent. The same holds for `hc0_df`.

## 5. What cannot be proved, and why simulation is still needed

The Hotelling-F reference is exact when three conditions all hold:

- (a) $G$ is normal;
- (b) $\nu V$ is Wishart;
- (c) $V$ is independent of $G$.

All three fail here. (c) fails most clearly: in the k-diagnostics designs at
$\rho=0$, $\operatorname{cor}(G^2, V) \approx -0.32$. Large $|G|$ tends to
come with small $V$, which is the mechanism of over-rejection that a df
correction cannot remove.

An Edgeworth expansion makes this precise for $q=1$. For a studentized mean of
iid scores, the $O(n^{-1})$ term of the two-sided null rejection probability
is a polynomial in the critical value with three parts (Hall 1992, Section 2.6):

- a part in the excess kurtosis;
- a part in the squared skewness $\gamma^2$;
- a constant part.

Matching a $t_\nu$ distribution with $\nu = 2n/(\kappa-1)$ reproduces the
constant part and the variance-of-variance (kurtosis) part. It does not touch
the $\gamma^2$ part. That part comes from $\operatorname{Cov}(G, V) \ne 0$,
i.e. from (c).

The two-group score $\psi_i \propto (Z_i - e)\int w\,dM_i$ is skewed whenever
the arms differ in size or in frailty spread. So:

- **Theorem-level statement:** the correction removes the kurtosis
  contribution to the $n^{-1}$ size error and leaves the skewness
  contribution. Its size error is still $O(n^{-1})$ but with a smaller
  constant in heavy-tailed, near-symmetric designs.
- **Empirical statement (simulation):** that remaining constant is small
  enough in the designs studied (4.8–5.7% with exchangeable arms). It is not
  small enough in the Behrens–Fisher reversed design (9.3% at 7 vs 21), where
  skewness is large. There the permutation reference also fails, and a larger
  sample is the only remedy found (5.7% at 28 vs 84).

**Precedent.** The approximate Hotelling $T^2$ (AHT) test for cluster-robust
(CR2) variances has the same structure: a Wishart moment match giving a
Hotelling-F reference, asymptotically exact, small-sample accuracy
established by simulation (Tipton & Pustejovsky 2015; Pustejovsky & Tipton
2018). The difference is that AHT computes the Wishart moments under a
working model. We plug in empirical fourth moments (Proposition 5), which
needs no working model but makes $\hat\nu$ itself noisy. That noise feeds the
negative $\operatorname{cor}(G^2,V)$ above.

A working-model $\hat\nu$, for example from a fitted renewal model, is a
possible refinement (roadmap item).

**Balanced designs too (2026-12-21, `data-raw/df-correction-14v14/`).** The
dependence in (c) is not only a skewness effect. At 14 vs 14 with frailty SD
0.55 and $\rho = 0$ (4,000 replicates) the jackknife rejected 6.5% although
its variance was nearly unbiased (mean ratio 1.05), its realized df (about 23)
matched the median $\hat\nu$ (20.4), and $G$ divided by its true SD rejected
4.9%. $\operatorname{cor}(G^2, V_{jk}) = -0.33$; pairing each $G$ with the $V$
and $\hat\nu$ of another replicate gave 4.4%. The source is the plug-in
at-risk fraction $e_t$: with frailty a few high-frailty subjects fill the late
risk sets, and when they sit mostly in one arm the score is large while
$e_t$ near 0 or 1 shrinks their variance contribution. A CR2 /
Bell–McCaffrey variance with Satterthwaite df was tried and rejected: it
removes the excess (4.6%) only by being conservative everywhere (2.0–2.5% at
7 vs 21, 1.7–4.1% at $\rho = 1$), its df (median 12.5) being far below the
df its variance actually has, and it remains correlated with $G^2$.

Related small-sample corrections for sandwich variances with few clusters:

- the bias-reduced linearization of Bell & McCaffrey (2002);
- Mancl & DeRouen (2001), the GEE analogue of the jackknife/HC3 inflation;
- Fay & Graubard (2001), who also use a Satterthwaite-type df.

## 6. Suggested manuscript wording

Replace "This reference is our construction, justified by the simulations
below rather than by a published theorem for $G_\rho^*$" with:

> Because $G_\rho^*$ is asymptotically linear in independent subject
> histories, $V_J$ is consistent for its variance and, by the Efron–Stein
> inequality, cannot be biased downward [@efron1981; @shao1995]. The
> quantity $\hat\nu$ is the Wishart moment-matching (Satterthwaite) degrees of
> freedom; for two groups it equals $2n/(\hat\kappa-1)$, with $\hat\kappa$
> the kurtosis of the subject scores, so it grows with $n$ and the
> reference is asymptotically exact. The F reference is not exact in small
> samples, because heavy-tailed, skewed scores make $V_J$ correlated with
> $G$. As for the approximate Hotelling test of @pustejovsky2018, its
> small-sample accuracy is a matter of simulation.

Bib entries to add (DOIs verified on Crossref, 2026-12-16):

- efron1981: Efron B, Stein C (1981). The jackknife estimate of variance.
  *Ann. Statist.* 9(3):586–596. doi:10.1214/aos/1176345462
- shao1995: Shao J, Tu D (1995). *The Jackknife and Bootstrap.* Springer.
  doi:10.1007/978-1-4612-0795-5
- pustejovsky2018: Pustejovsky JE, Tipton E (2018). Small-sample methods for
  cluster-robust variance estimation and hypothesis testing in fixed effects
  models. *J. Bus. Econ. Stat.* 36(4):672–683. doi:10.1080/07350015.2016.1247004
- tipton2015: Tipton E, Pustejovsky JE (2015). Small-sample adjustments for
  tests of moderators and model fit using robust variance estimation in
  meta-regression. *J. Educ. Behav. Stat.* 40(6):604–634. doi:10.3102/1076998615606099
- mackinnon1985: MacKinnon JG, White H (1985). Some heteroskedasticity-consistent
  covariance matrix estimators with improved finite sample properties.
  *J. Econometrics* 29(3):305–325. doi:10.1016/0304-4076(85)90158-7
- hall1992: Hall P (1992). *The Bootstrap and Edgeworth Expansion.* Springer.
  doi:10.1007/978-1-4612-4384-7
- mancl2001: Mancl LA, DeRouen TA (2001). *Biometrics* 57(1):126–134.
  doi:10.1111/j.0006-341X.2001.00126.x
- fay2001: Fay MP, Graubard BI (2001). *Biometrics* 57(4):1198–1206.
  doi:10.1111/j.0006-341X.2001.01198.x

**Open points for the authors.** Appendix A (added 2026-12-16) settles
points 1 and 2 for gap times recorded on a finite grid, which is the PSG case
(30-second epochs). It also proves a moment bound that explains the null-grid
results.

1. ~~Proposition 1 rests on Luo & Huang's (2011) asymptotics.~~ Proved
   directly in Appendix A.2, without Luo & Huang's conditions, for a finite
   grid. For continuous times it still rests on Hadamard differentiability
   (Andersen et al. 1993); a remark in A.2 gives the route.
2. ~~Fréchet-differentiability step in Proposition 2.~~ Proved in A.3 with
   explicit rates. $V_J$ matches the exact-gradient variance to relative
   $O_p(n^{-1})$ and the package's plug-in variance to $O_p(n^{-1/2})$, with
   constants growing like $\mu_Y(\tau)^{-2}$.
3. Still open. The Edgeworth claim in Section 5 needs Cramér's condition,
   which lattice (epoch-grid) data do not satisfy in general (A.5). Keep it
   qualitative.

## Appendix A. Proofs for gap times on a finite grid

### A.1 Setting and a boundedness lemma

Gap times are recorded on a finite grid $0 < t_1 < \dots < t_T$, e.g.
multiples of the epoch length up to the longest recording. Fix
$\tau \le t_T$ and let $T_\tau$ be the number of grid points in $(0,\tau]$.
For subject $i$ write:

- $w_i = 1/m_i^*$ for the per-gap weight;
- $Y_i(t) = w_i\#\{\text{used gaps} \ge t\}$ for the weighted at-risk count;
- $dN_i(t) = w_i\#\{\text{completed used gaps} = t\}$ for the weighted events;
- $Z_i \in \{0,1\}$ for the group label.

Collect them in the vector

$$
f(X_i) = \big(Y_i(t), Z_iY_i(t), dN_i(t), Z_i\,dN_i(t)\big)_{t \le \tau}
\in \mathbb R^{4T_\tau}.
$$

**Lemma A.1** (bounded summands). Each coordinate of $f(X_i)$ lies in
$[0,1]$.

*Proof.* Subject $i$ has exactly $m_i^*$ used gaps, each of weight
$1/m_i^*$, so $0 \le Y_i(t) \le 1$ and $\sum_t dN_i(t) \le 1$.

This is what the $1/m^*$ weighting buys. A subject contributes at most one
unit, however many gaps it has, so every moment of $f$ exists whatever the
distribution of $m_i$, including frailty-driven, informative gap counts.

Write $\mu = \mathbb E f(X)$ and $\bar f = n^{-1}\sum_i f(X_i)$. The pooled
quantities are coordinates of $\bar f$:

- $Y^w = \sum_i Y_i/n$ and $Y^w_1$ for the pooled and group-1 risk sets;
- $N^w$ and $N^w_1$ for the pooled and group-1 events.

The statistic is $G = \Phi(\bar f)$ with

$$
\Phi(y, y_1, n, n_1) = \sum_{t \le \tau} W(t)\Big\{n_1(t) - \frac{y_1(t)}{y(t)}\,n(t)\Big\},
\qquad
W(t) = \prod_{s<t}\Big(1 - \frac{n(s)}{y(s)}\Big)^{\rho},
$$

using the package's convention $0/0 = 0$.

**Condition (R′).** $\mu_Y(\tau) = \mathbb E\, Y_i(\tau) > 0$. That is, a
positive fraction of subject weight is still at risk at $\tau$. On the open
set $\{y(t) > 0 \text{ for all } t \le \tau\}$, $\Phi$ is a rational
function of finitely many arguments, hence $C^\infty$.

**Lemma A.2** (score bound). Define

$$
\psi_i = \sum_{t\le\tau} W(t)\{Z_i - e(t)\}\{dN_i(t) - Y_i(t)\,d\Lambda(t)\},
\qquad e = y_1/y,\quad d\Lambda = n/y.
$$

This holds both at population values ($y = \mu_Y$, etc.) and at plug-in
values (the package's $\hat\psi_i$). Then

$$
|\psi_i| \le 1 + \sum_{t\le\tau} W(t)\,d\Lambda(t).
$$

- For $\rho = 0$ the bound is $1 + \Lambda(\tau)$.
- For $\rho > 0$ the bound is at most $1 + 1/\rho$, **for every $\tau$,
  including $\tau = \infty$**.
- For $\rho = 1$ it is at most 2.

*Proof.* $|Z_i - e| \le 1$, $0 \le W \le 1$, $\sum_t dN_i \le 1$ and
$Y_i \le 1$ give the first display. For $\rho > 0$, write $S(t) =
\prod_{s\le t}(1 - d\Lambda(s))$, so that $S(t^-) - S(t) = S(t^-)\,d\Lambda(t)$.
For $0 < \rho \le 1$,

$$
S(t^-)^\rho\,d\Lambda(t) = S(t^-)^{\rho-1}\{S(t^-) - S(t)\}
\le \int_{S(t)}^{S(t^-)} u^{\rho-1}\,du ,
$$

because $u^{\rho-1}$ is non-increasing in $u$. Summing over $t$ telescopes to
$\int_0^1 u^{\rho-1}du = 1/\rho$. For $\rho > 1$, $S^\rho \le S$ and the
bound is 1.

**Consequences.**

- At $\rho \ge 1$, all moments of $\psi$ exist without any truncation.
- At $\rho = 0$ they exist if and only if $\Lambda(\tau) < \infty$, i.e.
  under (R′).
- With `tau = Inf` the plug-in $\hat\Lambda$ at the largest observed gap
  grows with $n$. The last few event times have weighted risk sets of order
  $1/n$ of the total, so each adds an increment of order one. So
  $\max_i|\hat\psi_i|$ grows, and the sample kurtosis drifts upward.
- This is exactly the null-grid finding: at $\rho = 0$ the kurtosis rose from
  3.6 to 14.3, while at $\rho = 1$ it settled at 5.5.

### A.2 Proposition 1 (asymptotic linearity), proof

Under $H_0$ the two groups share the marginal hazard, so $\mu_{N_1}(t) =
e(t)\,\mu_N(t)$ with $e = \mu_{Y_1}/\mu_Y$. Hence $\Phi(\mu) = 0$. By
Lemma A.1, $\sqrt n(\bar f - \mu) \to_d N(0, \operatorname{Var} f)$ (the
multivariate CLT; all moments exist). By (R′), $\Phi$ is $C^1$ at $\mu$. The
delta method gives

$$
\sqrt n\,G = \nabla\Phi(\mu)^\top \sqrt n(\bar f - \mu) + o_p(1).
$$

**Computing the gradient.** Perturb $G = \sum_t W\{dN_1 - e\,dN\}$ in a
direction $\delta$. The term from $\delta W$ multiplies $dN_1 - e\,dN$,
which is zero at $\mu$, so it drops out. The remaining terms are

$$
\delta G = \sum_t W\{d\delta N_1 - e\,d\delta N\} - \sum_t W\,\delta e\,dN,
\qquad \delta e = \frac{\delta Y_1 - e\,\delta Y}{Y}.
$$

Since $dN = Y\,d\Lambda$, the second sum is $\sum_t W(\delta Y_1 - e\,\delta Y)\,d\Lambda$.
Set $\delta = f(X_i) - \mu$. The part from $f(X_i)$ is
$\sum_t W\{dN_{1i} - e\,dN_i\} - \sum_t W(Z_iY_i - eY_i)\,d\Lambda$. The part
from $\mu$ is $\sum_t W\{d\mu_{N_1} - e\,d\mu_N\} - \sum_t W(\mu_{Y_1} - e\mu_Y)\,d\Lambda$,
which is $0 - 0$: the first sum vanishes under $H_0$, and the second by the
definition of $e$. Hence

$$
\nabla\Phi(\mu)^\top (f(X_i) - \mu) = \sum_t W(Z_i - e)\{dN_i - Y_i\,d\Lambda\} = \psi_i.
$$

This is Proposition 1, and it is the same $\psi_i$ that the package computes
with plug-in $W$, $e$ and $\Lambda$ (`.wrs_psi`). The estimated weight $W$
and the estimated fraction $e$ do not contribute to first order, as in the
ordinary log-rank test. $\square$

*Remark (continuous times).* With continuous gap times, $f$ becomes a
process indexed by $t \in [0,\tau]$. Its coordinates are indicators of
monotone sets, bounded by Lemma A.1, so the class is Donsker. The maps
$(Y,N)\mapsto\Lambda$, $\Lambda \mapsto$ product integral and $(W,N)\mapsto
\int W\,dN$ are Hadamard differentiable when $Y$ is bounded away from zero
(Andersen et al. 1993, Section II.8; van der Vaart & Wellner 1996, Section
3.9). The functional delta method then gives the same $\psi_i$. The finite
grid avoids all of this and matches how PSG data are recorded.

### A.3 Proposition 2 (jackknife), proof with a rate

The leave-one-out mean is $\bar f_{(-i)} = \bar f - (f(X_i) - \bar f)/(n-1)$,
and $\lVert f(X_i) - \bar f\rVert_\infty \le 1$ by Lemma A.1. On the event
$E_n = \{\min_{t\le\tau}\bar Y(t) \ge \mu_Y(\tau)/2\}$, whose probability
tends to one, every $\bar f_{(-i)}$ with $n \ge 4/\mu_Y(\tau) + 1$ lies in a
compact set where $y \ge \mu_Y(\tau)/4$. There the Hessian of $\Phi$ is
bounded by a constant $H$ of order $\mu_Y(\tau)^{-2}$. Taylor's theorem then
gives, uniformly in $i$,

$$
(n-1)\big(G - G_{(-i)}\big) = \hat\psi_i - \bar{\hat\psi} + r_i,
\qquad |r_i| \le \frac{c\,H}{n-1},
$$

where $\tilde\psi_i = \nabla\Phi(\bar f)^\top f(X_i)$ is the exact
empirical gradient score, $\bar{\tilde\psi}$ its mean, and $c$ depends only
on $T_\tau$. Squaring and summing,

$$
V_J = \frac{n-1}{n}\sum_i\big(G_{(-i)} - \bar G_{(-)}\big)^2
= \frac{1}{n(n-1)}\sum_i(\tilde\psi_i - \bar{\tilde\psi})^2 + O_p(n^{-2}),
$$

so $V_J$ agrees with the exact-gradient variance up to a relative
$O_p(n^{-1})$, with a constant proportional to $H \asymp \mu_Y(\tau)^{-2}$.

The package's plug-in score $\hat\psi_i$ (`.wrs_psi`) is $\tilde\psi_i$
without the derivative with respect to $W$. At $\bar f$ that derivative
multiplies the empirical integrand $dN_1 - \hat e\,dN$, whose sum is $G$.
So it is $O_p(n^{-1/2})$ per subject under $H_0$, and the centered plug-in
variance $V_c$ satisfies $V_J/V_c = 1 + O_p(n^{-1/2})$. Both remainders are
large when the late-time risk set is thin.

The numerical ratio (1.12 at $n = 28$, 1.045 at 112, 1.013 at 448)
shrinks by a factor of 2.7, then 3.5, per fourfold increase in $n$. That lies
between the $n^{-1/2}$ and $n^{-1}$ rates. Consistency $nV_J \to_p \operatorname{Var}\psi$
follows from $nV_c \to_p \operatorname{Var}\psi$ (law of large numbers, using
the continuity of $\nabla\Phi$). This is the smooth-function-of-means case
of jackknife consistency (Shao & Tu 1995, Chapter 2), here with an explicit
rate. $\square$

### A.4 Corollary 6 and Proposition 7, proof

Assume (R′), or $\rho > 0$. By Lemma A.2, $\psi$ is bounded, so
$m_r = \mathbb E\psi^r$ is finite for every $r$. By A.3 and the law of large
numbers, the plug-in moments $\hat m_2$ and $\hat m_4$ of the HC0 or
jackknife contributions converge to $m_2$ and $m_4$. Corollary 6 (for
$q = 1$) is then the identity $\hat\nu = 2n\hat m_2^2/(\hat m_4 - \hat m_2^2)$
from Section 4, so $\hat\nu/n \to_p 2/(\kappa - 1) \in (0, \infty)$.

The limit is finite and positive because $\kappa \ge 1$, with equality only
if $|\psi|$ is constant, which is excluded when $\operatorname{Var}\psi > 0$.
Proposition 7 follows as stated in Section 4.

For $\rho = 0$ with $\tau = \infty$, (R′) fails. Lemma A.2 then gives no
uniform bound, and the null grid shows $\hat\nu$ growing like $n^{0.53}$
rather than $n$. Asymptotic validity then needs $\hat\nu \to \infty$, which
the grid supports but which this appendix does not prove. A data-dependent
truncation at a pooled-gap quantile restores (R′):

- the cutoff uses no group labels, so it is a valid choice under $H_0$ and
  for permutation;
- the cutoff converges to a point inside the support, so the argument above
  applies with $\tau$ replaced by its limit, by a standard
  plug-in-of-$\tau$ argument.

### A.5 What the appendix does not cover

- **Edgeworth expansion (Section 5).** On a finite grid,
  $G/\sqrt{V_c}$ is a smooth function of the means of $(f, ff^\top)$, i.e.
  Hall's (1992, Section 2.4) "smooth function model". The expansion's
  validity, however, requires Cramér's condition. That condition fails for
  lattice summands, and grid-recorded data can be close to lattice. So the
  claim "the df correction captures the kurtosis term but not the skewness
  term" stays a heuristic, supported by $\operatorname{cor}(G^2, V) < 0$ in
  the simulations.
- **K > 2 groups.** Everything in A.1–A.4 carries over coordinate-wise.
  Corollary 6's closed form does not: for $q > 1$, $\hat\nu$ involves the
  cross fourth moments (Lemma 4 / Proposition 5).

Additional reference for the appendix:

- van der Vaart AW, Wellner JA (1996). *Weak Convergence and Empirical
  Processes.* Springer. doi:10.1007/978-1-4757-2545-2
