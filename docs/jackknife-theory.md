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
manuscript wording.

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
row, so the medians are rough. "Centred" is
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

**Open points for the authors.**

1. Proposition 1 rests on Luo & Huang's (2011) asymptotics. Confirm that
   their regularity conditions match (R), especially bounded $m_i$ in
   $[0,\tau]$.
2. The Fréchet-differentiability step in Proposition 2 is standard for
   log-rank functionals with the risk set bounded away from zero. A fully
   written proof would follow Shao & Tu (1995), Section 2.2.
3. The Hall (1992) expansion is for a studentized mean. Applying it to
   $G/\sqrt{V_J}$ needs the delta-method extension (Hall 1992, Section 2.4).
   The claim in Section 5 should stay qualitative ("captures the kurtosis
   term, not the skewness term") unless that extension is written out.
