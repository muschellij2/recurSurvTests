sim_window <- function(n = 15, window = 15, frail_sd = 0.4, first_scale = 1,
                       drift = 0, seed = 1) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n), function(i) {
    z <- exp(stats::rnorm(1, 0, frail_sd))
    g <- numeric()
    tot <- 0
    repeat {
      sc <- z * (1 + drift * tot / window) * (if (!length(g)) first_scale else 1)
      y <- stats::rexp(1, 1 / sc)
      if (tot + y >= window) {
        g <- c(g, window - tot)
        break
      }
      g <- c(g, y)
      tot <- tot + y
    }
    data.frame(
      id = i, episode = seq_along(g), gap = g,
      status = c(rep(1, length(g) - 1), 0),
      arm = if (i <= n / 2) "A" else "B"
    )
  }))
}

test_that("wc_truncate_window censors at the window and keeps the gap format", {
  dat <- data.frame(
    id = rep(1:3, c(4, 3, 2)),
    episode = c(1:4, 1:3, 1:2),
    gap = c(2, 3, 4, 1, 5, 2, 1, 6, 3),
    status = c(1, 1, 1, 0, 1, 1, 0, 1, 0),
    extra = letters[1:9]
  )
  tr <- wc_truncate_window(dat, window = 6, episode = "episode")
  expect_equal(attr(tr, "window"), 6)
  expect_equal(tr$gap[tr$id == 1], c(2, 3, 1))
  expect_equal(tr$status[tr$id == 1], c(1, 1, 0))
  # Subject 2: event at exactly 5, next gap starts at 5 < 6 and is cut at 6.
  expect_equal(tr$gap[tr$id == 2], c(5, 1))
  expect_equal(tr$status[tr$id == 2], c(1, 0))
  # Subject 3: event at exactly 6 is treated as censored (half-open window).
  expect_equal(tr$gap[tr$id == 3], 6)
  expect_equal(tr$status[tr$id == 3], 0)
  expect_equal(tr$extra, c("a", "b", "c", "e", "f", "h"))
  expect_true(all(tapply(tr$gap, tr$id, sum) <= 6 + 1e-12))
  # Output passes the package validator.
  expect_s3_class(wc_surv(tr, episode = "episode"), "data.frame")

  common <- wc_truncate_window(dat, window = "common")
  expect_equal(attr(common, "window"), min(tapply(dat$gap, dat$id, sum)))
  expect_equal(as.numeric(tapply(common$gap, common$id, sum)), rep(8, 3))

  # A window beyond all follow-up leaves the data unchanged.
  big <- wc_truncate_window(dat, window = 100)
  expect_equal(big$gap, dat$gap)
  expect_equal(big$status, dat$status)

  expect_error(wc_truncate_window(dat, window = -1), "positive")
  expect_error(wc_truncate_window(dat, window = "min"), "common")
})

test_that("wc_psh_contrast_test reproduces wc_surv and psh_surv curves", {
  dat <- sim_window(n = 12, seed = 2)
  res <- wc_psh_contrast_test(dat, B = 99, seed = 1)
  wc <- wc_surv(dat)
  ps <- psh_surv(dat)
  cv <- res$curve
  expect_equal(cv$surv_wc, wc$surv[match(cv$time, wc$time)], tolerance = 1e-12)
  expect_equal(cv$surv_psh, ps$surv[match(cv$time, ps$time)], tolerance = 1e-12)
  expect_equal(
    res$results$estimate[1],
    sum(cv$difference * diff(c(cv$time, res$tau)))
  )
  expect_equal(res$results$estimate[2], max(abs(cv$difference)))
  expect_true(all(res$results$p.value > 0 & res$results$p.value <= 1))
  expect_true(max(cv$time) <= res$tau)

  # Same seed, same answer.
  res2 <- wc_psh_contrast_test(dat, B = 99, seed = 1)
  expect_identical(res$results, res2$results)
})

test_that("multinomial subject counts reproduce a resampled-data refit", {
  dat <- sim_window(n = 8, seed = 3)
  d <- recurSurvTests:::.validate_gap_data(dat, "id", "gap", "status")
  recs <- recurSurvTests:::.subject_records(d, "id", "gap", "status")
  times <- recurSurvTests:::.event_grid(recs, Inf)
  wc <- recurSurvTests:::.wrs_components(recs, times)
  ps <- recurSurvTests:::.diag_psh_components(recs, times)
  cnt <- c(2, 0, 1, 1, 0, 3, 1, 0)
  boot <- do.call(rbind, lapply(seq_along(cnt), function(i) {
    if (!cnt[i]) return(NULL)
    do.call(rbind, lapply(seq_len(cnt[i]), function(r) {
      z <- dat[dat$id == unique(dat$id)[i], ]
      z$id <- paste(i, r)
      z
    }))
  }))
  s_wc <- recurSurvTests:::.diag_pl(
    drop(cnt %*% wc$R_i), drop(cnt %*% wc$dN_i)
  )
  s_ps <- recurSurvTests:::.diag_pl(
    drop(cnt %*% ps$R_i), drop(cnt %*% ps$dN_i)
  )
  ref_wc <- wc_surv(boot)
  ref_ps <- psh_surv(boot)
  hit <- match(ref_wc$time, times)
  expect_equal(s_wc[hit], ref_wc$surv, tolerance = 1e-12)
  hit <- match(ref_ps$time, times)
  expect_equal(s_ps[hit], ref_ps$surv, tolerance = 1e-12)
})

test_that("wc_psh_contrast_test detects strong frailty", {
  dat <- sim_window(n = 30, frail_sd = 1, seed = 4)
  res <- wc_psh_contrast_test(dat, B = 199, seed = 2)
  expect_lt(res$results$p.value[1], 0.05)
  expect_gt(res$results$estimate[1], 0)
})

test_that("gap_order_test detects a structural first gap", {
  dat <- sim_window(n = 20, frail_sd = 0.2, first_scale = 4, seed = 5)
  res <- gap_order_test(dat, B = 199, seed = 1)
  expect_named(res$results, c(
    "statistic", "estimate", "p.value", "p.value_normal", "n_subjects", "null"
  ))
  expect_lt(res$results$p.value[1], 0.05)
  # Longer first gap means lower hazard and a negative score.
  expect_lt(res$results$estimate[1], 0)
  expect_gt(res$median_order_gap, res$median_other_gaps)
})

test_that("gap_order_test permutation variance matches its exact formula", {
  dat <- sim_window(n = 10, seed = 6)
  res <- gap_order_test(dat, B = 4999, seed = 1)
  # Normal and Monte-Carlo permutation p-values should broadly agree.
  expect_lt(abs(res$results$p.value[1] - res$results$p.value_normal[1]), 0.1)
})

test_that("gap_order_test returns NA when no subject has two completed gaps", {
  dat <- data.frame(
    id = rep(1:3, each = 2), gap = c(1, 2, 3, 1, 2, 2),
    status = rep(c(1, 0), 3)
  )
  res <- gap_order_test(dat, B = 19)
  expect_true(all(is.na(res$results$p.value)))
  expect_equal(res$results$n_subjects, c(0, 0))
})

test_that("gap_serial_association is invariant to reversing gap order", {
  dat <- sim_window(n = 12, seed = 7)
  rev_dat <- do.call(rbind, lapply(split(dat, dat$id), function(s) {
    k <- nrow(s) - 1
    if (k > 1) s$gap[seq_len(k)] <- rev(s$gap[seq_len(k)])
    s
  }))
  a <- gap_serial_association(dat, lags = 1:2, B = 19, seed = 1)
  b <- gap_serial_association(rev_dat, lags = 1:2, B = 19, seed = 1)
  expect_equal(a$results$estimate, b$results$estimate)
  expect_equal(
    a$results$statistic, c("lag_1", "lag_2", "lag_decay")
  )
})

test_that("gap_serial_association detects persistent Markov dependence", {
  set.seed(8)
  dat <- do.call(rbind, lapply(1:20, function(i) {
    st <- sample(1:2, 1)
    g <- numeric()
    tot <- 0
    repeat {
      if (stats::runif(1) > 0.8) st <- 3 - st
      y <- stats::rexp(1, if (st == 1) 2 else 0.25)
      if (tot + y >= 60) {
        g <- c(g, 60 - tot)
        break
      }
      g <- c(g, y)
      tot <- tot + y
    }
    data.frame(id = i, gap = g, status = c(rep(1, length(g) - 1), 0))
  }))
  res <- gap_serial_association(dat, lags = 1:3, B = 199, seed = 1)
  expect_lt(res$results$p.value[1], 0.05)
  expect_gt(res$results$excess[1], 0)
})

test_that("gap_drift_test detects elapsed-time drift", {
  dat <- sim_window(n = 20, frail_sd = 0.2, drift = 3, window = 30, seed = 9)
  res <- gap_drift_test(dat, B = 199, seed = 1, per_subject = TRUE)
  expect_lt(res$results$p.value, 0.05)
  expect_gt(res$results$excess, 0)
  expect_equal(nrow(res$per_subject), 20)
  expect_named(res$per_subject, c("id", "n_completed", "correlation", "slope"))
})

test_that("wc_diagnostics returns a tidy summary", {
  dat <- sim_window(n = 10, seed = 10)
  one <- data.frame(
    id = c(11, 12, 12), episode = c(1, 1, 2), gap = c(3, 2, 4),
    status = c(0, 1, 0), arm = "B"
  )
  dat <- rbind(dat, one)
  out <- wc_diagnostics(dat, B = 19, seed = 1, lags = 1:2)
  expect_named(out, c(
    "diagnostic", "statistic", "estimate", "p.value", "interpretation"
  ))
  expect_false("psi_kurtosis" %in% out$diagnostic)
  expect_true(all(c(
    "frailty", "wc_vs_psh", "gap_order", "serial_association", "elapsed_drift",
    "completed_gaps", "m_summary"
  ) %in% out$diagnostic))
  sh <- out$estimate[out$diagnostic == "completed_gaps"]
  expect_equal(sh, c(1, 1, 2) / 12)
  expect_equal(
    out$estimate[out$statistic == "n_subjects"], 12
  )

  with_group <- wc_diagnostics(dat, group = "arm", B = 19, seed = 1, lags = 1)
  k <- with_group$estimate[with_group$diagnostic == "psi_kurtosis"]
  expect_length(k, 1)
  expect_gt(k, 1)
})

frail_sim <- function(n, sd, seed) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n), function(i) {
    z <- exp(stats::rnorm(1, 0, sd))
    g <- stats::rexp(60, rate = z)
    k <- sum(cumsum(g) < 10) + 1
    g <- g[seq_len(k)]
    g[k] <- 10 - sum(g[-k])
    data.frame(id = i, gap = g, status = c(rep(1, k - 1), 0))
  }))
}

test_that("gap_frailty_test area equals wc_psh_contrast_test and is reproducible", {
  d <- frail_sim(15, 0.5, 1)
  a <- gap_frailty_test(d, B = 39, seed = 3)
  b <- gap_frailty_test(d, B = 39, seed = 3)
  expect_identical(a$results, b$results)
  pc <- wc_psh_contrast_test(d, B = 19, seed = 1, tau = a$tau)
  expect_equal(a$results$estimate[2], pc$results$estimate[1], tolerance = 1e-12)
  expect_true(all(a$results$p.value > 0 & a$results$p.value <= 1))
})

test_that("weighted product limit reproduces wc_surv", {
  d <- frail_sim(12, 0.5, 2)
  dd <- recurSurvTests:::.validate_gap_data(d, "id", "gap", "status")
  recs <- recurSurvTests:::.subject_records(dd, "id", "gap", "status")
  ws <- wc_surv(d)
  x <- unlist(lapply(recs, `[[`, "used_gaps"))
  dl <- unlist(lapply(recs, `[[`, "used_status"))
  w <- unlist(lapply(recs, function(r) rep(1 / r$mstar, r$mstar)))
  expect_equal(unname(recurSurvTests:::.wkm_grid(x, dl, w, ws$time)), ws$surv,
               tolerance = 1e-12)
})

test_that("renewal simulator respects each subject's window", {
  set.seed(5)
  win <- c(10, 5.5, 0.5, 3)
  s <- recurSurvTests:::.renewal_draw(c(1, 2, 3, Inf), c(.3, .3, .3, .1),
                                      win, 2)
  expect_equal(as.numeric(tapply(s$x, s$id, sum)), win)
  expect_equal(as.numeric(tapply(s$d, s$id, function(z) z[length(z)])),
               rep(0, 4))
  expect_true(all(s$x > 0))
})

test_that("gap_frailty_test detects strong frailty", {
  d <- frail_sim(30, 1, 4)
  expect_lt(gap_frailty_test(d, B = 99, seed = 1)$results$p.value[1], 0.05)
})
