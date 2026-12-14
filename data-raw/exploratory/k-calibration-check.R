# Small PSG-shaped null calibration diagnostic; deliberately separate from R/.
suppressMessages(devtools::load_all(".", quiet = TRUE))
set.seed(20261214)
n_arm <- c(A = 7L, B = 10L, C = 14L)
one_subject <- function(id, arm) {
  total <- 0; state <- rbinom(1, 1, .5); frailty <- rlnorm(1, 0, .55)
  end <- floor(runif(1, 60, 80) / .5) * .5; gap <- numeric()
  repeat {
    scale <- if (state) .55 else 1.8
    y <- ceiling(rlnorm(1, log(2.4 * frailty * scale), .4) / .5) * .5
    if (total + y >= end) { gap <- c(gap, end - total); break }
    gap <- c(gap, y); total <- total + y
    if (runif(1) > .85) state <- 1 - state
  }
  data.frame(id = id, arm = arm, episode = seq_along(gap), gap = gap,
             status = c(rep(1L, length(gap) - 1), 0L))
}
one_rep <- function() {
  arms <- rep(names(n_arm), n_arm)
  d <- do.call(rbind, lapply(seq_along(arms), function(i) one_subject(i, arms[i])))
  fit <- wc_logrank_k(d, "arm", episode = "episode")
  recs <- recurSurvTests:::.subject_records(
    recurSurvTests:::.validate_gap_data(d, "id", "gap", "status", "episode"),
    "id", "gap", "status", group = "arm")
  tt <- recurSurvTests:::.event_grid(recs)
  cc <- recurSurvTests:::.wrs_components(recs, tt)
  Z <- cbind(as.integer(arms == "B"), as.integer(arms == "C"))
  risk <- colSums(cc$R_i); dlam <- colSums(cc$dN_i) / risk
  psi <- matrix(0, nrow(Z), 2)
  for (j in seq_along(tt)) {
    e <- colSums(Z * cc$R_i[, j]) / risk[j]
    dm <- cc$dN_i[, j] - cc$R_i[, j] * dlam[j]
    psi <- psi + (Z - matrix(e, nrow(Z), 2, byrow = TRUE)) * dm
  }
  n <- nrow(psi); G <- colMeans(psi)
  Q <- function(g, V) as.numeric(t(g) %*% solve(V, g))
  V <- crossprod(psi) / n^2
  q <- Q(G, V)
  # Fixed-covariance, null-centered Rademacher multiplier reference.
  pc <- scale(psi, center = TRUE, scale = FALSE)
  xi <- matrix(sample(c(-1, 1), n * 399L, replace = TRUE), n, 399L)
  star <- crossprod(pc, xi) / n
  qb <- colSums(star * (solve(V, star)))
  p_mult <- (1 + sum(qb >= q)) / 400
  # HC2-style group-leverage adjustment, plus an F reference; not genuine CR2.
  h <- 1 / unname(n_arm[arms])
  Vh <- crossprod(psi / sqrt(1 - h)) / n^2
  qh <- Q(G, Vh)
  p_f <- pf((n - 2) / (2 * n) * qh, 2, n - 2, lower.tail = FALSE)
  c(chisq = fit$p.value, multiplier = p_mult, hc2_f = p_f,
    mean_psi_error = max(abs(G - fit$score)))
}
B <- as.integer(Sys.getenv("K_CHECK_B", "1000"))
out <- replicate(B, one_rep())
for (i in 1:3) {
  p <- mean(out[i, ] < .05)
  cat(rownames(out)[i], B, p, sqrt(p * (1 - p) / B), "\n")
}
cat("max mean psi error", max(out[4, ]), "\n")
