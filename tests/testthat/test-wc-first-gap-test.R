# Gap data with a subject-level covariate z, follow-up growing with z (so gap
# counts depend on z) and an optional episode trend kappa (non-exchangeable
# gaps when kappa != 0).
sim_first_gap <- function(n, kappa = 0, seed = 1) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n), function(i) {
    z <- rnorm(1)
    a <- rnorm(1, 0, 0.5)
    cc <- 8 * exp(0.7 * z)
    g <- exp(0.5 * z + kappa * (0:29) + a + rnorm(30, sd = 0.5))
    ev <- cumsum(g)
    k <- sum(ev < cc)
    gaps <- g[seq_len(k)]
    data.frame(id = i, gap = c(gaps, cc - sum(gaps)),
               status = c(rep(1L, k), 0L), z = z)
  }))
}

test_that("coefficients match the separate all-gap and first-gap fits", {
  d <- sim_first_gap(40)
  tst <- wc_first_gap_test(~ z, d)
  b_all <- coef(wc_coxph(~ z, d))
  b_first <- coef(wc_coxph(~ z, d, gaps = "first"))
  expect_equal(unname(tst$coefficients[, "all"]), unname(b_all))
  expect_equal(unname(tst$coefficients[, "first"]), unname(b_first))
  expect_equal(unname(tst$coefficients[, "difference"]),
               unname(b_all - b_first))
  expect_identical(tst$n_subjects, 40L)
  expect_s3_class(tst, "wc_first_gap_test")
})

test_that("Cox jackknife matches delete-one refits from scratch", {
  d <- sim_first_gap(25, seed = 2)
  tst <- wc_first_gap_test(~ z, d)
  ids <- unique(d$id)
  dj <- vapply(ids, function(i) {
    di <- d[d$id != i, ]
    coef(wc_coxph(~ z, di)) - coef(wc_coxph(~ z, di, gaps = "first"))
  }, numeric(1))
  n <- length(ids)
  expect_equal(unname(tst$replicates[, 1]), unname(dj), tolerance = 1e-6)
  v <- (n - 1) / n * sum((dj - mean(dj))^2)
  expect_equal(unname(tst$var[1, 1]), v, tolerance = 1e-6)
  D <- unname(tst$coefficients[, "difference"])
  expect_equal(tst$statistic, D^2 / v, tolerance = 1e-6)
  expect_equal(tst$df2, n - 1)
  expect_equal(tst$p.value, 2 * stats::pt(-abs(D) / sqrt(v), n - 1),
               tolerance = 1e-6)
})

test_that("AFT jackknife matches delete-one refits from scratch", {
  d <- sim_first_gap(25, seed = 3)
  tst <- wc_first_gap_test(~ z, d, model = "aft")
  b_all <- coef(wc_aft(~ z, d, se = "none"))
  b_first <- coef(wc_aft(~ z, d, gaps = "first", se = "none"))
  expect_equal(unname(tst$coefficients[, "difference"]),
               unname(b_all - b_first))
  dj <- vapply(unique(d$id), function(i) {
    di <- d[d$id != i, ]
    coef(wc_aft(~ z, di, se = "none")) -
      coef(wc_aft(~ z, di, gaps = "first", se = "none"))
  }, numeric(1))
  expect_equal(unname(tst$replicates[, 1]), unname(dj), tolerance = 1e-5)
})

test_that("multiplier variance is reproducible and uses a chi-square reference", {
  d <- sim_first_gap(30, seed = 4)
  t1 <- wc_first_gap_test(~ z, d, variance = "multiplier", B = 50, seed = 7)
  t2 <- wc_first_gap_test(~ z, d, variance = "multiplier", B = 50, seed = 7)
  expect_identical(t1$p.value, t2$p.value)
  expect_identical(t1$B, 50L)
  expect_true(is.na(t1$df2))
  expect_equal(t1$p.value, stats::pchisq(t1$statistic, 1, lower.tail = FALSE))
  expect_error(wc_first_gap_test(~ z, d, variance = "multiplier", B = 10),
               "at least 20")
  ta <- wc_first_gap_test(~ z, d, model = "aft", variance = "multiplier",
                          B = 30, seed = 1)
  expect_true(is.finite(ta$p.value))
})

test_that("several coefficients give a multi-df test", {
  d <- sim_first_gap(40, seed = 5)
  set.seed(9)
  w <- stats::setNames(rbinom(40, 1, 0.5), 1:40)
  d$w <- unname(w[as.character(d$id)])
  tst <- wc_first_gap_test(~ z + w, d)
  expect_identical(tst$df, 2L)
  expect_equal(tst$df2, 40 - 2)
  expect_identical(dim(tst$var), c(2L, 2L))
  expect_equal(tst$p.value,
               stats::pf(tst$statistic * 38 / (2 * 39), 2, 38,
                         lower.tail = FALSE))
})

test_that("an episode trend with informative gap counts is detected", {
  null <- wc_first_gap_test(~ z, sim_first_gap(150, kappa = 0, seed = 11))
  alt <- wc_first_gap_test(~ z, sim_first_gap(150, kappa = 0.3, seed = 11))
  expect_gt(null$p.value, 0.05)
  expect_lt(alt$p.value, 0.01)
  alt_aft <- wc_first_gap_test(~ z, sim_first_gap(150, kappa = 0.3, seed = 11),
                               model = "aft")
  expect_lt(alt_aft$p.value, 0.05)
})

test_that("print and argument checks", {
  d <- sim_first_gap(20, seed = 6)
  expect_output(print(wc_first_gap_test(~ z, d)), "All-gap versus first-gap")
  expect_output(print(wc_first_gap_test(~ z, d, model = "aft")), "F\\(1, 19\\)")
  expect_error(wc_first_gap_test(~ z, d, model = "aft", ties = "efron"),
               "passed to wc_coxph")
  expect_output(print(wc_first_gap_test(~ z, d, ties = "efron")), "Cox")
})
