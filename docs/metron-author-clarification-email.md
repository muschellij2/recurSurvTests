# Draft email to Sisuma and Sankaran (METRON 2022)

**To:** sisumasivadasan@gmail.com, sankaran.pg@gmail.com (addresses printed
on the paper)

**Subject:** Reproducing the simulation in "Non-parametric test of recurrent
cumulative incidence functions for competing risks models" (METRON 2022)

Dear Dr. Sivadasan and Prof. Sankaran,

I am writing an open-source R package, recurSurvTests, which implements your
recurrent cumulative incidence estimator (Statistica 2023) and the
equal-cause test from your METRON paper (80:331–342, 2022). As a check, I
reran the simulation in Section 3. The type I error rates agree with Table 1,
but our power is much higher than the published values. I think this is
because some details of the design are open to more than one reading. Could
you help with the questions below?

**What we found.** We followed the algorithm in Section 3 as printed:

- Exp(1) frailty;
- cause-specific hazards z·λ_l·α·t^(α−1), with α = 1/2;
- the cause drawn with probability h_l/Σh;
- censoring fixed at C = 2;
- 500 replications and 500 bootstrap samples.

Under the null (λ = 1, 1, 1) with n = 100, the bootstrap chi-square test
rejected 5.8% with w = 1 and 6.2% with w = F̂ (Table 1: 6.7% and 5.0%).
Under every alternative it rejected 99%–100% (Table 1: 60%–86%). This design
gives about 19 completed gaps per subject under the null and 33–165 under the
alternatives.

1. **Hazard form.** Step 2 gives h_l(t | z) = z·λ_l·α·t^(α−1), with cumulative
   hazard z·λ_l·t^α. The denominator of Equation 3.1, Σ λ_l^α t^α + 1, instead
   matches the cumulative hazard z·(λ_l·t)^α. Under that form the causes
   occur in proportion to λ_l^α rather than λ_l. Which form generated the data
   in Table 1? With the (λ_l·t)^α form, our power at n = 100 fell to 85%–100%
   with the shared-count estimator.

2. **Estimator.** Equation 2.13 divides by m_il. Is m_il the number of gaps of
   cause l for subject i, or the subject's total number of gaps (m_i*)? With
   the cause-specific count, the estimated F_l need not sum to 1 − S. Section 3
   reports cases where ΣF̂_l(t) > 1 and a "pooled adjustment algorithm".
   - What does that adjustment do: rescale every F̂_l at each t, or something
     else?
   - Was it applied inside each bootstrap sample too?

   With the cause-specific count and the (λ_l·t)^α hazard together, our power
   at n = 100 and w = 1 was 33%, 68%, 91% and 95% for (1,2,1) to (1,5,1), but
   only 28% for (2,3,4), against 81.7% in Table 1. No combination of these
   readings that we tried reproduces all the power values in Table 1, although
   every one reproduces the type I error rates.

3. **Bootstrap.** Step (ii) draws "observations with replacement from
   T_i1, …, T_im_i".
   - Were whole subjects resampled, keeping each subject's gaps together, or
     individual gap times?
   - Step (v) gives the variance of each v_l. Did Σ̂(τ) in Equation 2.19 use
     the full k × k bootstrap covariance matrix or only its diagonal?
   - Was it centred at the observed v(τ), as written, or at the bootstrap
     mean?

4. **τ and the weights.** Was τ set to C = 2 or to the largest observed gap
   time? For w = F̂_j(·), which F̂_j weights the contrast for cause l: its own
   curve, F̂_l?

5. **Events per subject.** Do you recall the mean number of recurrences per
   subject in the simulated data? It would show directly whether our data
   match yours.

6. **Code and data.** Is the simulation code available, in any language? Could
   the warranty data from Section 4 be shared, so that we can check Table 2?

The package will describe the test as your equal-cause RCIF test. Its
documentation and the accompanying manuscript will report what we could and
could not reproduce. We will correct both to match your answers and
acknowledge any code or data you can share.

Thank you for your time and for developing these methods.

Best regards,

John Muschelli
