skip_if_not_installed("quantreg")

qr_sim <- function(n, seed, frail_sd = 0.5) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n), function(i) {
    x <- i %% 2
    g <- stats::rexp(40, rate = exp(-0.5 * x) * stats::rlnorm(1, 0, frail_sd))
    k <- sum(cumsum(g) < 8) + 1
    g <- g[seq_len(k)]
    g[k] <- 8 - sum(g[-k])
    data.frame(id = i, x = x, gap = g, status = c(rep(1, k - 1), 0))
  }))
}

test_that("wc_quantreg equals crq with 1/m* case weights on the used gaps", {
  d <- qr_sim(30, 1)
  fit <- wc_quantreg(~ x, d, taus = c(0.25, 0.5), B = 0)
  dd <- recurSurvTests:::.validate_gap_data(d, "id", "gap", "status")
  recs <- recurSurvTests:::.subject_records(dd, "id", "gap", "status")
  ud <- recurSurvTests:::.wc_used_gap_data(dd, recs, "id", "gap", "status")
  ud$ly <- log(ud$.wc_gap)
  ref <- quantreg::crq(survival::Surv(ly, .wc_status) ~ x, data = ud,
                       weights = .wc_w, method = "PengHuang",
                       grid = fit$grid)
  expect_false(anyNA(fit$coefficients))
  expect_equal(unname(fit$coefficients), unname(coef(ref, c(0.25, 0.5))),
               tolerance = 1e-10)
  expect_equal(fit$n_subjects, 30)
})

test_that("weights matter: equal m* gives the unweighted fit", {
  d <- do.call(rbind, lapply(1:24, function(i) {
    set.seed(i)
    data.frame(id = i, x = i %% 2, gap = c(stats::rexp(3, 1 + i %% 2), 1),
               status = c(1, 1, 1, 0))
  }))
  fit <- wc_quantreg(~ x, d, taus = 0.5, B = 0)
  ud <- d[d$status == 1, ]
  ref <- quantreg::crq(survival::Surv(log(gap), status) ~ x, data = ud,
                       method = "PengHuang", grid = fit$grid)
  expect_false(anyNA(fit$coefficients))
  expect_equal(unname(fit$coefficients[, 1]), unname(coef(ref, 0.5)),
               tolerance = 1e-10)
})

test_that("subject bootstrap is reproducible and tidy output is complete", {
  d <- qr_sim(30, 2)
  a <- wc_quantreg(~ x, d, taus = c(0.25, 0.5), B = 20, seed = 9)
  b <- wc_quantreg(~ x, d, taus = c(0.25, 0.5), B = 20, seed = 9)
  expect_identical(a$std.error, b$std.error)
  td <- tidy.wc_quantreg(a)
  expect_equal(nrow(td), 4)
  expect_true(all(td$conf.low <= td$estimate & td$estimate <= td$conf.high))
  expect_output(print(a), "Peng-Huang")
})

test_that("input checks", {
  d <- qr_sim(10, 3)
  expect_error(wc_quantreg(gap ~ x, d), "one-sided")
  expect_error(wc_quantreg(~ x, d, taus = 1.2), "taus")
  expect_error(wc_quantreg(~ z, d), "Missing covariate")
  d$v <- seq_len(nrow(d))
  expect_warning(wc_quantreg(~ v, d, taus = 0.5, B = 0), "vary across")
})

test_that("coefficients come from the solution matrix, avoiding coef.crq mislabelling", {
  d <- qr_sim(30, 4)
  fit <- wc_quantreg(~ x, d, taus = c(0.01, 0.3, 0.5), B = 0)
  sol <- fit$fit$sol
  tts <- c(0.01, 0.3, 0.5)
  for (i in seq_along(tts)) {
    k <- which(abs(sol[1, ] - tts[i]) < 1e-10)
    expect_equal(unname(fit$coefficients[, i]),
                 unname(sol[2:3, k]))
  }
  # Interpolation between solved taus.
  mid <- recurSurvTests:::.wcq_coef(sol, 0.305)
  expect_equal(unname(mid[, 1]), unname((sol[2:3, 30] + sol[2:3, 31]) / 2))
})

test_that("non-finite Peng-Huang solutions are reported as NA", {
  sol <- rbind(tau = c(0.1, 0.2, 0.3), a = c(1, 2, Inf), b = c(0, 1, NaN),
               Qhat = c(0, 0, 0))
  out <- recurSurvTests:::.wcq_coef(sol, c(0.2, 0.25, 0.3, 0.4))
  expect_equal(out[, 1], c(a = 2, b = 1))
  expect_true(all(is.na(out[, 2:4])))
})
