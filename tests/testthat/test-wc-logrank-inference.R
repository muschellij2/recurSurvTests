sim_inf_data <- function(n, K = 2, seed = 1) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n), function(i) {
    m <- sample.int(7, 1)
    g <- ceiling(stats::rexp(m, 1 / (3 * stats::rlnorm(1, 0, 0.6))) / 0.5) * 0.5
    data.frame(id = i, episode = seq_len(m), gap = g,
               status = c(rep(1L, m - 1L), 0L),
               arm = LETTERS[ceiling(i * K / n)])
  }))
}
inference_options <- c("asymptotic", "jackknife_df", "hc0_df", "permutation")

test_that("jackknife_df is the default; asymptotic is the Luo-Huang test", {
  d <- sim_inf_data(24)
  j <- wc_logrank(d, "arm", episode = "episode")
  jj <- wc_logrank(d, "arm", episode = "episode", inference = "jackknife_df")
  expect_identical(j$p.value, jj$p.value)
  expect_equal(j$inference, "jackknife_df")
  expect_equal(wc_logrank_k(d, "arm", episode = "episode")$inference,
               "jackknife_df")
  a <- wc_logrank(d, "arm", episode = "episode", inference = "asymptotic")
  expect_equal(a$p.value, stats::pchisq(a$z^2, 1, lower.tail = FALSE))
  expect_equal(a$se^2, mean(a$subject_influence$psi^2) / a$n_subjects)
  expect_equal(a$G, j$G)
  expect_true(is.finite(a$nu_hat))
})

test_that("two-group wc_logrank equals wc_logrank_k under every inference option", {
  d <- sim_inf_data(26, seed = 2)
  for (rho in c(0, 1)) {
    for (inf in inference_options) {
      x <- wc_logrank(d, "arm", episode = "episode", rho = rho,
                      inference = inf, B = 99, seed = 3)
      y <- wc_logrank_k(d, "arm", episode = "episode", rho = rho,
                        inference = inf, B = 99, seed = 3)
      expect_equal(x$p.value, y$p.value, tolerance = 1e-10)
      expect_equal(x$chisq, y$chisq, tolerance = 1e-10)
      expect_equal(x$nu_hat, y$nu_hat, tolerance = 1e-10)
      expect_equal(x$inference, inf)
      expect_equal(y$inference, inf)
    }
  }
})

test_that("K-group asymptotic matches the earlier loop implementation", {
  d <- sim_inf_data(30, K = 3, seed = 4)
  fit <- wc_logrank_k(d, "arm", episode = "episode", rho = 1,
                      inference = "asymptotic")
  dd <- recurSurvTests:::.validate_gap_data(d, "id", "gap", "status", "episode")
  recs <- recurSurvTests:::.subject_records(dd, "id", "gap", "status", group = "arm")
  tt <- recurSurvTests:::.event_grid(recs)
  cc <- recurSurvTests:::.wrs_components_reference(recs, tt)
  R <- colSums(cc$R_i); dl <- colSums(cc$dN_i) / R
  w <- c(1, utils::head(cumprod(pmax(0, 1 - dl)), -1))
  grp <- vapply(recs, function(x) x$group, "")
  Z <- cbind(grp == "B", grp == "C") * 1
  psi <- matrix(0, nrow(Z), 2)
  for (j in seq_along(tt)) {
    e <- colSums(Z * cc$R_i[, j]) / R[j]
    psi <- psi + w[j] * sweep(Z, 2, e) * (cc$dN_i[, j] - cc$R_i[, j] * dl[j])
  }
  V <- crossprod(psi) / nrow(Z)^2
  G <- colMeans(psi)
  expect_equal(unname(fit$score), G, tolerance = 1e-12)
  expect_equal(fit$cov, V, tolerance = 1e-12)
  expect_equal(fit$chisq, drop(t(G) %*% solve(V) %*% G), tolerance = 1e-10)
})

test_that("vectorized jackknife equals leave-one-subject-out refits", {
  d <- sim_inf_data(18, K = 3, seed = 5)
  ids <- unique(d$id)
  n <- length(ids)
  for (rho in c(0, 1)) {
    fit <- wc_logrank_k(d, "arm", episode = "episode", rho = rho,
                        inference = "jackknife_df")
    Gj <- t(vapply(ids, function(i) {
      wc_logrank_k(d[d$id != i, ], "arm", episode = "episode", rho = rho)$score
    }, numeric(2)))
    cj <- sqrt((n - 1) / n) * sweep(Gj, 2, colMeans(Gj))
    expect_equal(fit$cov, unname(crossprod(cj)), tolerance = 1e-12)
    nu <- (sum(fit$cov^2) + sum(diag(fit$cov))^2) /
      sum(apply(cj, 1, function(ci) sum((tcrossprod(ci) - fit$cov / n)^2)))
    expect_equal(fit$nu_hat, nu, tolerance = 1e-10)
    q <- 2
    expect_equal(fit$statistic_F, fit$chisq * (nu - q + 1) / (nu * q),
                 tolerance = 1e-10)
    expect_equal(fit$p.value, stats::pf(fit$statistic_F, q, nu - q + 1,
                                        lower.tail = FALSE), tolerance = 1e-10)
  }
})

test_that("effective df is about n for normal contributions", {
  set.seed(6)
  x <- matrix(stats::rnorm(4000), 2000, 2)
  V <- crossprod(x)
  nu <- recurSurvTests:::.effective_df(x, V)
  expect_gt(nu, 1800)
  expect_lt(nu, 2200)
})

test_that("permutation p-value is reproducible and uses the (1 + count) / (B + 1) rule", {
  d <- sim_inf_data(20, seed = 7)
  a <- wc_logrank(d, "arm", episode = "episode", inference = "permutation",
                  B = 49, seed = 10)
  b <- wc_logrank(d, "arm", episode = "episode", inference = "permutation",
                  B = 49, seed = 10)
  expect_identical(a$p.value, b$p.value)
  expect_length(a$permutation_statistic, 49)
  expect_equal(a$p.value,
               (1 + sum(a$permutation_statistic >= a$chisq - 1e-10)) / 50)
  expect_error(wc_logrank(d, "arm", episode = "episode",
                          inference = "permutation", B = 0), "positive integer")
  expect_error(wc_logrank(d, "arm", inference = "bogus"))
})

test_that("hc0_df uses the HC0 covariance with the effective-df F reference", {
  d <- sim_inf_data(22, seed = 8)
  a <- wc_logrank(d, "arm", episode = "episode", inference = "asymptotic")
  h <- wc_logrank(d, "arm", episode = "episode", inference = "hc0_df")
  expect_equal(h$se, a$se, tolerance = 1e-10)
  expect_equal(h$nu_hat, a$nu_hat)
  nu <- max(a$nu_hat, 1.5)
  expect_equal(h$p.value, 2 * stats::pt(-abs(a$z), nu), tolerance = 1e-10)
})
