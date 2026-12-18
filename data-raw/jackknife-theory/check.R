# First-order equivalence check for docs/jackknife-theory.md (Proposition 2):
# ratio of the jackknife and HC0 variances to the centered influence variance.
# Run from the package root: Rscript data-raw/jackknife-theory/check.R
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("data-raw/exploratory/small-sample/gen.R")
options(recurSurvTests.min_arm = 0)
for (n in c(28, 112, 448)) for (rho in c(0, 1)) {
  r <- t(replicate(20, {
    d <- simulate(n = c(A = n/4, B = 3*n/4))
    j <- wc_logrank(d, "arm", episode = "episode", rho = rho, inference = "jackknife_df")
    a <- wc_logrank(d, "arm", episode = "episode", rho = rho, inference = "asymptotic")
    psi <- a$subject_influence$psi; nn <- length(psi)
    vc <- sum((psi - mean(psi))^2) / (nn * (nn - 1))   # centered, n-1 HC
    c(jk_over_centred = j$se^2 / vc, hc0_over_centred = a$se^2 / vc)
  }))
  cat(sprintf("n=%4d rho=%d  V_J/V_c: median %.3f [%.3f, %.3f]   V_HC0/V_c: %.3f\n", n, rho,
      median(r[,1]), min(r[,1]), max(r[,1]), median(r[,2])))
}
