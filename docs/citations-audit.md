# Citation audit (2026-12-15)

Every DOI in `R/`, `vignettes/references.bib` and `docs/*.md` was looked up
in Crossref. Unverified ([NV]) entries in the docs were searched by title.

## Fixed

- **Peña, Strawderman & Hollander (2001), JASA 96:1299–1315.** The DOI used
  in six places, `10.1198/016214501753381887`, belongs to an unrelated paper
  (Yau & Little 2001, on complier-average causal effects). Corrected to
  `10.1198/016214501753381922` in `R/pena_strawderman_hollander.R`,
  `R/recurrent_surv_ci.R`, `R/recurSurvTests-package.R`, `R/diagnostics.R`
  (twice) and `vignettes/references.bib`. The same error is on `main` and on
  `manuscript-revamp`.

## Confirmed by Crossref (DOI, first author, year and title match)

Luo & Huang 2011 (sim.4074; online 2010); Wang & Chang 1999; Zhao et al.
2020 (SBR, online 2019); Sisuma et al. 2022 METRON; Huang & Chen 2003 LDA
(10.1023/A:1025892922453); Luo, Huang & Wang 2013 *Biometrics*
69:375 (biom.12010); Peng & Huang 2008 JASA; Koenker 2008 JSS 27(6);
Commenges & Andersen 1995 LDA 1:145; Satterthwaite 1946; Pauly, Brunner &
Konietschke 2015 JRSS-B (online 2014); Brendel et al. 2014 SJS; Janssen 1997
SPL; Williamson, Datta & Satten 2003; Lin & Wei 1989; Lin, Wei & Ying 1993;
Spiekerman & Lin 1996; Grambsch & Therneau 1994; Prentice, Williams &
Peterson 1981; Harrington & Fleming 1982; Hougaard 1986; Andersen & Gill
1982; Pepe & Fleming 1989; Royston & Parmar 2013 and 2016; Lin et al. 2020
(MaxCombo, SBR); Lin & Ying 2001 *Biometrics* 57:369 (gap-time tests);
Wang & Chen 2000 *Biometrics* 56:789; Lakhal-Chaieb, Cook & Lin
2010; Lindqvist, Elvebakk & Heggland 2003 *Technometrics*; Tutz & Schmid 2016
(Springer); Clauset, Shalizi & Newman 2009; Zhang et al. 2020 JASA (online
2019); Pini & Vantini 2017 JNPS; Mrkvička et al. 2020 *Kybernetika*;
Myllymäki & Mrkvička 2024 JSS (GET); Rondeau et al. 2012 JSS; Moriña &
Navarro 2014 JSS. The Statistica (Sivadasan–Sankaran 2023) DOI resolves
through doi.org although Crossref does not index it.

Formerly [NV] in the docs, now found: Fu, Su & Chang, *Biostatistics*
17:188 (10.1093/biostatistics/kxv034; online 2015); Zhang 2013 CRC book
(10.1201/b15005); Degras 2011 *Statistica Sinica* (10.5705/ss.2009.207);
López-Pintado & Romo 2009 JASA 104:718; Sun & Genton 2011 JCGS 20:316;
Andersen, Klein & Rosthøj 2003 *Biometrika* 90:15; Morris 2015 *Annual
Review of Statistics* 2:321; Marron et al. 2015 *Statistical Science*
30:468; Petersen & Müller 2016 *Annals of Statistics* 44:183; Liebl &
Reimherr, now published in JRSS-B 85:842 (2023; 10.1093/jrsssb/qkad026),
replacing the arXiv reference.

## Status of the open items (updated 2026-12-15)

| # | Item | Status | Who |
|---|---|---|---|
| 1 | Luo, Huang & Wang 2013 = weighted Peng–Huang? | **Resolved (2026-12-16, paper read).** Yes: their Eqs. 3–4 are the Peng–Huang equation with `1/m*` case weights on used gaps (terminal censored gap dropped), computed with `crq` and weight vector `1/m*` (Section 5), subject bootstrap or perturbation; model `Q_tau(T|Z) = exp(Z'beta)` = our `log_gap = TRUE`. `wc_quantreg()` and the manuscript now say it implements their estimator. | Done |
| 2 | Huang & Chen 2003 uses `1/m*` weights? | **Resolved (2026-12-16, paper read).** Title in `references.bib` is correct. Their Eq. 1 averages over `S_i = max(M_i - 1, 1)` used gaps within subject, then over subjects (= `1/m*` weights, terminal censored gap dropped); their model-free variance is the subject sandwich; their baseline hazard reduces to Wang–Chang. `wc_coxph()` docs and the manuscript cite it as the estimator. | Done |
| 3 | Form of the Commenges–Andersen statistic | **Resolved (2026-12-16, paper read).** Their Eq. 2: `T = sum_i (sum_j M_ij)^2 - N + int sum_i p_i^2 dN`. Our `D` is the leading term divided by `N`. Their variance assumes parallel censoring, so our simulation calibration is needed for serial gap censoring. Wording updated in `gap_frailty_test()` and the manuscript. | Done |
| 4 | METRON author name | **Resolved.** Same first author, Sisuma Mandakathingal Sivadasan: METRON 2022 is indexed as "Sisuma, M. S.", Statistica 2023 as "Sivadasan, S. M.". `references.bib` already cites each as published. The R docs now cite the 2022 paper as Sisuma & Sankaran with its correct title (it was listed under a wrong title). | Done |
| 5 | New references in `references.bib` | **Done.** Added Peng & Huang 2008, Luo, Huang & Wang 2013, Koenker 2008, Commenges & Andersen 1995, Pauly et al. 2015, Brendel et al. 2014, Janssen 1997, Satterthwaite 1946, Bell & McCaffrey 2002, Lin, Wei & Ying 1993, Harrington & Fleming 1982, Williamson et al. 2003 and Huang & Chen 2003. | Done |
| 6 | Present the jackknife default and the frailty test as new methods | Open, and part of the manuscript TODO "calibrated inference". It needs the HPC results (`docs/hpc-next-runs.md`, runs 1, 2 and 4). | You or Codex, after HPC |
| 7 | Bell & McCaffrey 2002 pages (no DOI) | Open; check against the journal archive. | You |
| 8 | Yao, Müller & Wang 2005; Di et al. 2009; Cui et al. 2022 DOIs (docs only) | Open; matter only if they go into the paper. | You |
