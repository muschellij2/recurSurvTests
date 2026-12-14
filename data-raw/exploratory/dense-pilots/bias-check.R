# Independent-dataset Monte Carlo check of the uncensored-gap pilot at t=3.
set.seed(20261214)
subject <- function(persist, C = 480) {
  st <- rbinom(1, 1, .5); total <- 0; g <- numeric()
  repeat {
    y <- rlnorm(1, log(3.6 * c(.55, 1.8)[st + 1]), 1.1)
    if (total + y >= C) break
    g <- c(g, y); total <- total + y
    if (runif(1) > persist) st <- 1 - st
  }
  g
}
truth <- mean(plnorm(3, log(3.6 * c(.55, 1.8)), 1.1, lower.tail = FALSE))
B <- 100L; n <- 500L
for (p in c(.97, .995)) {
  est <- replicate(B, {
    g <- replicate(n, subject(p), simplify = FALSE)
    values <- vapply(g, function(x) mean(x > 3), numeric(1))
    c(wc = mean(values, na.rm = TRUE),
      pooled = mean(unlist(g) > 3),
      excluded = mean(!is.finite(values)))
  })
  for (j in c("wc", "pooled")) {
    bias <- mean(est[j, ]) - truth
    cat(p, j, B, n, bias, sd(est[j, ]) / sqrt(B), "\n")
  }
  cat(p, "excluded_fraction", B, n, mean(est["excluded", ]),
      sd(est["excluded", ]) / sqrt(B), "\n")
}
