# Independent audit of the roadmap and manuscript plan

Run from the repository root on branch `manuscript-revamp`, 2026-12-14. This
review treats `docs/roadmap.md` and `docs/manuscript-revamp.md` as hypotheses.
The executable checks are in `data-raw/exploratory/codex-audit.R`,
`k-calibration-check.R`, and `dense-pilots/*-check.R`. No `R/` source was changed.

## 1. Roadmap section 0

| Claim | Verdict | Command and observed output | Interpretation |
|---|---|---|---|
| 0.1 Two-group K statistic equals `wc_logrank()` | **CONFIRMED** for the same valid two-group input | `Rscript data-raw/exploratory/codex-audit.R`: chi-square `0.1893391` and `0.1893391`, difference `1.94e-16`. | This follows from the same score and covariance code, up to floating-point order. |
| 0.2 Uncentered HC0 and `mean(psi)=G` | **CONFIRMED** for the formula; **REFUTED** as the asserted cause of over-rejection | Same command: mean-psi minus G `-1.39e-17`; uncentered second moment `0.05048598`, centered `0.0496894`. Source: `R/luo_huang.R`, `R/wc_logrank_k.R`. | Algebraically, `V_uncentered = V_centered + G G'`. For a fixed score the uncentered covariance is larger, so centering alone would increase, not cure, rejection. Finite-sample Wald reference, score shape, and covariance bias still need study. |
| 0.3 WC equals mean completed-gap subject curves | **CONFIRMED conditionally**; unconditional extrapolation **REFUTED** | Same command: max difference `2.22e-16` when all 12 subjects have four completed gaps; adding one censored-only record gives max difference `0.07384615`. | Exact finite-sample identity holds under this package's used-gap convention when every subject has at least one completed gap. A censored-only subject enters the risk set, then exits without an event; there is no corresponding completed-gap empirical survival curve. It also presumes no other used censored gaps. |
| 0.4 Zhao pooled-risk LR equals Luo–Huang `G_0*` | **CONFIRMED** | Same command: `W/n-G = 0`, standardized `z` difference `0`. | Equation 3 score and pooled-risk residual give identical two-sided p-values. The printed `zhao_eq6` residual is different. |
| 0.5 WRS time and complexity | **CONFIRMED** | `Rscript data-raw/exploratory/dense-pilots/time.R`: 100 subjects × 200 gaps; 53 event times, `0.092 s`; 20,000 event times, `14.712 s`. `R/utils.R` nests subjects × event times and scans each subject's used gaps, with two dense `n × T` matrices. | Time is `O(sum_i m_i T)` and matrix space `O(nT)`, before temporary allocations. The two wall times are machine-specific. |
| 0.6 Cluster bootstrap cost | **CONFIRMED by source**, short timing measured | `sed -n '220,235p' R/utils.R`: each bootstrap draw scans `d[[id]] == draw[ii]` once per sampled subject. | For `n` histories and `N` rows, the scan component is `O(nN)` per bootstrap replicate, plus copying. A short benchmark is reported below; its wall time is dominated by small-data overhead. |
| 0.7 Forced last censor and state series | **CONFIRMED** | `sed -n '1,110p' R/utils.R` shows final status 0 required and `mstar <- if (m == 1) 1L else m-1L`. `sed -n '35,85p' data-raw/psg-validation-simulations.R` shows the generator appends the remaining recording time as a censored gap. | This is coherent for one renewal stream. Applying it to sleep-only bouts when the recording ends in wake would censor or discard a completed sleep bout; state-aware input requires a different rule. |
| 0.8 Peto–Prentice weights differ | **CONFIRMED** | `Rscript data-raw/exploratory/codex-audit.R`: first event weight Zhao `0.9793822`, WC `1`. Source uses `exp(-cumsum(dLambda))` versus `S(t-)`. | They are distinct at event times, and the distinction can matter with ties. |
| 0.9 PSG design discrepancy | **CONFIRMED, with scope correction** | `cat vignettes/psg-validation-supplement.Rmd`; `sed -n '35,95p' data-raw/psg-validation-simulations.R`: supplement says 30/45 and 360–480 min; actual two-arm driver defaults to 7/21 and samples bounded 420–800 min. | The *separate K-group* driver uses 30/45/60 and 360–480 min (`sed -n '1,80p' data-raw/wc-logrank-k-validation-simulation.R`). Do not conflate the two studies. |

The isolated 0.6 timing command below used seed 20261214 and 20 resamples
at each size. It returned (subjects, rows, elapsed seconds): (50, 500,
0.114), (100, 1000, 0.207), and (200, 2000, 0.466). These small timings
do not isolate the expected quadratic scan term from allocation and row
binding.

~~~
Rscript -e 'devtools::load_all(".", quiet=TRUE); set.seed(20261214); for (n in c(50L,100L,200L)) { d <- data.frame(id=rep(seq_len(n), each=10L), gap=rexp(10L*n), status=rep(c(rep(1L,9L),0L),n)); elapsed <- system.time(replicate(20L, recurSurvTests:::.cluster_bootstrap_df(d,"id")))[["elapsed"]]; cat(n,nrow(d),round(elapsed,3),"\n") }'
~~~

### Small calibration experiment for 0.2

`Rscript data-raw/exploratory/k-calibration-check.R` used seed 20261214,
1,000 independent null data sets, arms 7/10/14, 60–80 minute windows, the
PSG driver's frailty/state/gap generator, and 399 Rademacher draws per data
set. Outputs (rejection probability, Monte Carlo SE) were chi-square
`0.090 (0.0090)`, fixed-covariance multiplier `0.137 (0.0109)`, and an
HC2-style group-leverage adjustment with F reference `0.028 (0.0052)`.
The reconstructed mean subject score agreed with the package to `8.33e-17`.
The multiplier calculation is a *quick diagnostic*, not a validated null
bootstrap: it holds the sample covariance fixed and uses null-centered
contributions. The HC2/F calculation is **not genuine CR2** for this
nonlinear WRS score. Neither is fit to ship. They show that a generic
“multiplier or CR2 fixes size” promise is unsupported; calibration must be
derived and tested for this statistic, on the original design as well as small
designs. The 1,000-replicate study does not explain the original 6.775% value.

## 2. Dense-event pilot scripts

`Rscript data-raw/exploratory/dense-pilots/bias.R` (seed 2) reproduced the
reported 4,000-subject single-dataset bias vectors. At gap time 3, WC minus
the stated 50:50 mixture truth was `+0.013` at persistence 0.97 and `+0.012`
at 0.995; pooled completed-gap survival differed by `-0.031` and `-0.079`.
The generator starts in a 50:50 state and transitions after a completed gap;
it discards the incomplete terminal gap. In 100 independent datasets of
500 subjects at persistence 0.97, the corrected completed-gap check gave
WC bias +0.01354 (Monte Carlo SE 0.00063) and pooled bias -0.02980
(0.00060); no subjects lacked a completed gap. At persistence 0.995, WC
bias was +0.01013 (0.00081) and pooled bias -0.08071 (0.00070);
the mean fraction without a completed gap was 0.00002 (MCSE 0.00002).
The theoretical mixture is a
*stationary potential-gap* benchmark, not the exact observed-window target.
The subject state process and administrative stopping induce selection. It is
therefore unsafe to advertise these numbers as bias of `wc_surv()` under its
full censored-data convention. `bias-check.R` repeats independent datasets
and reports Monte Carlo SEs. At stronger persistence, rare zero-completion
histories must be handled explicitly rather than fed to an empirical
completed-gap mean.

`Rscript data-raw/exploratory/dense-pilots/tod.R` (seed 3, 200 datasets)
returned rejection `0.48`, Monte Carlo SE `0.035`. Its two groups have the same
*conditional gap generator given start time*, but disjoint recording-window
ranges. The scale increases with elapsed night time. Thus their observed
marginal gap distributions need not be equal. The unused
`rlnorm(1,0,0)` term is identically one and does not introduce frailty.
`Rscript data-raw/exploratory/dense-pilots/tod-check.R` (seed 20261214,
1,000 datasets per design) returned:

| Design | Rejection | MCSE |
|---|---:|---:|
| Unequal windows, drift | 0.425 | 0.0156 |
| Unequal windows, stationary gaps | 0.049 | 0.0068 |
| Equal windows, drift | 0.051 | 0.0070 |

The high rejection is an estimand/sampling-window dependence under drift,
not evidence that `wc_logrank()` rejects an equal-marginal-curve null at 48%.
The pilot does not isolate a test artifact beyond potential small-sample
calibration. In the manuscript, present it as a design warning, not a type-I
error result.

`Rscript data-raw/exploratory/dense-pilots/time.R` (seed 4) returned
`0.092 s` on 53 epoch times and `14.712 s` on 20,000 continuous times.
The generator fixes 200 records per subject and changes only rounding;
its final record is marked censored but generated from the same exponential
law, rather than as a recording-window remainder. It is a computational
benchmark, not a realistic censoring simulation.

## 3. Statistical reasoning

- **Wang–Chang assumptions: partly confirmed, partly imprecise.** The
  [original paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3826567/) states
  conditional *iid* gaps given a baseline variable and censoring independent
  of both that variable and the full gap sequence. “Within-subject
  exchangeability” is weaker wording than the paper's assumption. The event
  count being informative only through frailty is not an independent stated
  assumption; count depends on gaps and follow-up by construction. A
  censored-only subject falls outside the paper's initial-event enrollment
  design and deserves separate analysis.
- **WC versus PSH: refute the diagnostic interpretation.** A difference
  between two fitted curves establishes that two *estimators* differ in that
  dataset. It does not uniquely diagnose frailty or informative cluster size:
  censoring conventions, nonstationarity, and finite-sample variation can also
  create differences, while different biases can cancel. A valid test needs an
  explicitly stated population null, an identification argument under
  censoring, and a joint subject bootstrap under that null. The phrase
  “justifies WC over pooled KM” overstates what a rejection would show.
- **Permutation: conditional claim only.** Plain subject-label permutation
  is finite-sample valid under exchangeability of complete subject histories
  under the null. Equality of WC curves alone does not ensure exchangeability
  when censoring, frailty distribution, or variance differs. Studentization
  can provide asymptotic robustness for some non-iid mean-type hypotheses
  ([Janssen 1997](https://www.sciencedirect.com/science/article/abs/pii/S0167715297000436)),
  but it does not automatically validate a WRS score with estimated risk sets
  or its small-sample 7-versus-21 behavior. Recompute the full statistic and
  covariance for each permutation and prove or simulate the relevant null.
- **Fixed `n`, increasing `m`: refute a promised inference theorem.** More
  gaps can reduce within-subject Monte Carlo noise under a conditional renewal
  model, but independent sampling units remain `n`. A standard normal or
  chi-square limit does not follow as `m→∞` with `n` fixed. The limit may be a
  finite-`n` random function of frailties, recording windows, and group labels.
  Variance need not be “pure between-subject” without specifying that model
  and observation regime. No generic proof that CR2 or permutation restores
  7+21 calibration follows from the identity.

## 4. Citations

All explicit `[NV]` items in the body of the roadmap were checked:

| Item | Verdict | Source and correction |
|---|---|---|
| Lindqvist, Elvebakk & Heggland 2003 | **CONFIRMED** as a paper, **UNCLEAR** as support for the proposed Laplace trend test | [*Technometrics* 45(1), “The Trend-Renewal Process for Statistical Analysis of Repairable Systems”](https://www.tandfonline.com/doi/abs/10.1198/004017002188618671). The roadmap needs a precise test citation. |
| Pepe & Fleming 1989 pages | **CONFIRMED** | [*Biometrics* 45(2):497–507](https://pubmed.ncbi.nlm.nih.gov/2765634/). |
| Tutz & Schmid 2016 | **CONFIRMED** | [*Modeling Discrete Time-to-Event Data*, Springer](https://link.springer.com/book/10.1007/978-3-319-28158-2). This is a book, not a paper about the proposed 1/m WRS hazard. |
| Clauset, Shalizi & Newman 2009 | **CONFIRMED** | [*SIAM Review* 51(4):661–703](https://epubs.siam.org/doi/10.1137/070710111). It does not validate uncensored `poweRlaw` for censored bouts. |
| `quantreg::crq` weights | **CONFIRMED as an argument; applicability UNCLEAR** | [CRAN package manual](https://cran.r-project.org/web/packages/quantreg/quantreg.pdf) documents `weights`. Whether its censoring algorithm accepts inverse-`m*` weights with the desired clustered variance needs a separate numerical study. |

Five `[V]` spot checks: [Wang & Chang 1999, *JASA* 94:146–153](https://pmc.ncbi.nlm.nih.gov/articles/PMC3826567/), [Luo & Huang 2011, *Statistics in Medicine* 30:301–311](https://onlinelibrary.wiley.com/doi/10.1002/sim.4074), [Mancl & DeRouen 2001, *Biometrics* 57:126–134](https://www.stat.yale.edu/~lc436/papers/Mancl_DeRouen2001.pdf), [Fay & Graubard 2001, *Biometrics* 57:1198–1206](https://www.stat.yale.edu/~lc436/papers/Fay_Graubard2001.pdf), and [Brendel, Janssen, Mayer & Pauly 2014, *Scandinavian Journal of Statistics* 41:742–761](https://pure.hutton.ac.uk/en/publications/weighted-logrank-permutation-tests-for-randomly-right-censored-li-6/) have the stated authors, years, journals, volumes and starting pages. Brendel et al. analyze right-censored log-rank permutations, not this WRS statistic.

The roadmap's additional “citations to verify” list contains entries that are
not explicit `[NV]` citations in its body. Checks: [Gray 1988, *Annals of
Statistics* 16:1141–1154](https://www.jstor.org/stable/2241622),
[Pepe 1991, *JRSS B* 53:341–352](https://academic.oup.com/jrsssb/article/53/2/341/7028148),
[Cameron, Gelbach & Miller 2008, *Review of Economics and Statistics*
90:414–427](https://ideas.repec.org/a/tpr/restat/v90y2008i3p414-427.html),
[Janssen 1997, *Statistics & Probability Letters* 36:9–21](https://www.sciencedirect.com/science/article/abs/pii/S0167715297000436),
[Bell & McCaffrey 2002, *Survey Methodology*](https://www150.statcan.gc.ca/n1/en/pub/12-001-x/2002002/article/9058-eng.pdf),
[Petersen & Müller 2016, *Annals of Statistics* 44:183–218](https://anson.ucdavis.edu/~mueller/publications.html),
and [`frailtypack` gap timescale](https://cran.wustl.edu/web/packages/frailtypack/refman/frailtypack.html)
are verified. The 2022 METRON paper's first author is **M. S. Sisuma** in the
repository's DOI-linked bibliography, whereas the 2023 *Statistica* estimator
paper spells out **Sisuma Mandakathingal Sivadasan**; the author-name
relationship should be checked against publisher metadata before normalizing
it across the papers. Lin et al. 2020 MaxCombo pages were not independently
verified here and should not be cited from memory.

## 5. Revamp diagnosis, section 1.8

`rg -n 'executable checks|baseline in|1000|Pending|newTestSurvRec|B=|linenumbers' vignettes/jss-manuscript.qmd`
and direct reading confirm the supplement mismatch, backward AI cross-reference,
grammar error, Table 2 caption/text mismatch, stale coverage “pending” line,
missing statement that 1.25 and 0.80 are reciprocal, misplaced detailed
`newTestSurvRec` table, verbose bootstrap discussion, and missing PSG and
clustered-inference keywords. The title length is an editorial preference,
not a factual error. Additional issues: the article promises a PSG example
but has only synthetic summaries; it prints run status and “Results
placeholder” branches; the K-group simulation is a different design from the
two-arm PSG simulation; it displays `sessionInfo()` in the article; and it
claims the current Zhao Equation 6 run is pending although `todo.txt` records
120/120 task RDS files for that separate array. The latter results still need
their own report and must not be mixed with pooled-risk outputs.

## 6. Priorities

**Partly agree.** Calibration and a faster WRS engine deserve early work.
The exact ordering “1a, 1b, 1e first” presumes that off-the-shelf multiplier,
CR2 and studentized permutation methods apply; this audit does not establish
that. First derive the score's null covariance and specify the observation
regime, then run a null design grid and compare candidate references. Repair
the input convention for complete state-specific bouts before a PSG
illustration. A sort-based engine is important for continuous dense gaps, but
correct estimands and calibration should gate public inferential claims. The
WC-versus-PSH diagnostic needs a defensible null before it receives Phase 2
priority. The manuscript can present existing methods and observed
calibration limits without promising an unimplemented remedy.
