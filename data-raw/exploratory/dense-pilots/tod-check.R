# Seeded window/drift factorial check. Run from package root.
# Reported in the manuscript (Discussion). inference = "asymptotic" is pinned:
# the numbers were produced before jackknife_df became the default.
# Output: data-raw/exploratory/dense-pilots/tod-check-results.csv
suppressMessages(pkgload::load_all(".", quiet = TRUE))
options(recurSurvTests.min_arm = 0)
res <- list()
one_subject <- function(id, arm, C, drift) {
  tot <- 0; g <- numeric()
  repeat {
    sc <- 2 * (1 + drift * tot / 480)
    y <- max(.5, ceiling(rlnorm(1, log(sc), .9) / .5) * .5)
    if (tot + y >= C) { g <- c(g, C - tot); break }
    g <- c(g, y); tot <- tot + y
  }
  data.frame(id = id, arm = arm, episode = seq_along(g), gap = g,
             status = c(rep(1, length(g) - 1), 0))
}
set.seed(20261214)
B <- 1000L
for (design in c("unequal_drift", "unequal_stationary", "equal_drift")) {
  p <- replicate(B, {
    d <- do.call(rbind, lapply(1:40, function(i) {
      arm <- if (i <= 20) "A" else "B"
      C <- if (design == "equal_drift" || i <= 20) runif(1, 360, 420)
           else runif(1, 440, 500)
      one_subject(i, arm, C, if (design == "unequal_stationary") 0 else 2)
    }))
    wc_logrank(d, "arm", episode = "episode",
               inference = "asymptotic")$p.value
  })
  rate <- mean(p < .05)
  cat(design, B, rate, sqrt(rate * (1 - rate) / B), "\n")
  res[[design]] <- data.frame(design = design, reps = B, rejection = rate,
                              mc_se = sqrt(rate * (1 - rate) / B))
}
utils::write.csv(do.call(rbind, res),
                 "data-raw/exploratory/dense-pilots/tod-check-results.csv",
                 row.names = FALSE)
