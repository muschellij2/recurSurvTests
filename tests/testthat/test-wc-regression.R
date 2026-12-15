sim_wc_reg <- function(n = 40, seed = 1, beta = 0.4, tau = 5) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n), function(i) {
    x <- i %% 2
    u <- stats::rgamma(1, 2, 2)
    z <- stats::rnorm(1)
    # Gaps on a 0.1 grid so that exact ties occur.
    tt <- cumsum(ceiling(10 * stats::rexp(30, u * exp(beta * x))) / 10)
    ev <- tt[tt < tau]
    g <- diff(c(0, ev, tau))
    data.frame(
      id = i, gap = g, status = c(rep(1, length(ev)), 0), x = x, z = z,
      ep = seq_along(g)
    )
  }))
}

test_that("wc_coxph uses the Wang-Chang used gaps with 1/m* weights", {
  dat <- data.frame(
    id = rep(1:3, c(3, 1, 2)),
    gap = c(2, 3, 4, 5, 1, 6),
    status = c(1, 1, 0, 0, 1, 0),
    x = rep(c(0, 1, 1), c(3, 1, 2))
  )
  fit <- wc_coxph(~x, dat)
  ud <- fit$used_data
  expect_equal(ud$.wc_gap, c(2, 3, 5, 1))
  expect_equal(ud$.wc_w, c(1 / 2, 1 / 2, 1, 1))
  expect_equal(fit$n_subjects, 3L)
  expect_equal(fit$n_gaps_used, 4L)
  expect_s3_class(fit, "wc_coxph")
})

test_that("score at beta = 0 equals n * G and robust score test equals wc_logrank chi-square", {
  dat <- sim_wc_reg()
  n <- length(unique(dat$id))
  lr <- wc_logrank(dat, group = "x", episode = "ep", rho = 0,
                   inference = "asymptotic")
  fit <- wc_coxph(~x, dat, episode = "ep", ties = "breslow")

  eng0 <- recurSurvTests:::.wc_cox_engine(fit, beta = 0)
  U0 <- sum(eng0$dpsi[[1]])
  # wc_logrank codes group1 = second level by first appearance (here x = 0),
  # so the score has the opposite sign.
  sgn <- if (lr$group1 == "1") 1 else -1
  expect_equal(U0, sgn * n * lr$G, tolerance = 1e-10)

  # Subject score contributions equal wc_logrank psi (up to the same sign).
  psi0 <- rowSums(eng0$dpsi[[1]])
  names(psi0) <- eng0$subject_id
  expect_equal(
    unname(psi0[lr$subject_influence$id]),
    sgn * lr$subject_influence$psi,
    tolerance = 1e-10
  )

  # Robust score test of coxph == wc_logrank chi-square exactly.
  expect_equal(
    unname(fit$robust_score_test[["statistic"]]), lr$chisq,
    tolerance = 1e-10
  )
})

test_that("process engine reproduces coxph score residuals, information and sandwich", {
  dat <- sim_wc_reg(seed = 2)
  fit <- wc_coxph(~ x + z, dat, episode = "ep")
  eng <- recurSurvTests:::.wc_cox_engine(fit)
  psi <- sapply(eng$dpsi, rowSums)
  sr <- stats::residuals(
    fit$fit,
    type = "score", weighted = TRUE, collapse = fit$used_data$.wc_id
  )
  expect_equal(unname(psi), unname(sr[eng$subject_id, ]), tolerance = 1e-8)
  I <- apply(eng$dI, c(2, 3), sum)
  expect_equal(I, solve(fit$naive_var), tolerance = 1e-8, ignore_attr = TRUE)
  sand <- solve(I) %*% crossprod(psi) %*% solve(I)
  expect_equal(sand, fit$var, tolerance = 1e-8, ignore_attr = TRUE)
  # Score at beta_hat is ~0.
  expect_lt(max(abs(colSums(psi))), 1e-6)
})

test_that("wc_coxph differs from the unweighted gap-level model", {
  dat <- sim_wc_reg(seed = 3)
  fit <- wc_coxph(~x, dat, episode = "ep")
  unw <- survival::coxph(
    survival::Surv(gap, status) ~ x,
    data = dat, cluster = id
  )
  expect_false(isTRUE(all.equal(coef(fit), coef(unw))))
})

test_that("methods: print, summary, tidy, coef, vcov", {
  dat <- sim_wc_reg(seed = 4)
  fit <- wc_coxph(~ x + z, dat, episode = "ep")
  expect_output(print(fit), "WC-type marginal gap hazard")
  expect_output(print(summary(fit)), "Robust Wald test")
  td <- tidy.wc_coxph(fit, conf.int = TRUE)
  expect_equal(td$term, c("x", "z"))
  expect_equal(td$std.error, unname(sqrt(diag(vcov(fit)))))
  td_hr <- tidy.wc_coxph(fit, exponentiate = TRUE, conf.int = TRUE)
  expect_equal(td_hr$estimate, unname(exp(coef(fit))))
  expect_true(all(td_hr$conf.low < td_hr$estimate))
})

test_that("input checks and gap-level covariate warning", {
  dat <- sim_wc_reg(seed = 5)
  expect_error(wc_coxph(survival::Surv(gap, status) ~ x, dat), "one-sided")
  expect_error(wc_coxph(~ x + strata(z), dat), "Specials")
  expect_error(wc_coxph(~nope, dat), "Missing covariate")
  dat$w <- dat$ep
  expect_warning(wc_coxph(~ x + w, dat, episode = "ep"), "vary across")
})

test_that("wc_ph_test score process returns sensible output and is seeded", {
  dat <- sim_wc_reg(seed = 6)
  fit <- wc_coxph(~ x + z, dat, episode = "ep")
  a <- wc_ph_test(fit, B = 200, seed = 11)
  b <- wc_ph_test(fit, B = 200, seed = 11)
  expect_s3_class(a, "wc_ph_test")
  expect_equal(a$table, b$table)
  expect_equal(a$table$term, c("x", "z", "GLOBAL"))
  expect_true(all(a$table$p.value > 0 & a$table$p.value <= 1))
  expect_equal(dim(a$observed), c(length(a$times), 2L))
  expect_equal(dim(a$paths), c(length(a$times), 2L, 50L))
  # Observed process ends at the (standardized) total score, which is ~0.
  expect_lt(max(abs(a$observed[nrow(a$observed), ])), 1e-6)
  r <- wc_ph_test(fit, B = 100, seed = 1, multiplier = "rademacher")
  expect_equal(r$multiplier, "rademacher")
  expect_output(print(a), "cumulative score process")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(a))
})

test_that("wc_ph_test schoenfeld transforms and plot", {
  dat <- sim_wc_reg(seed = 7)
  fit <- wc_coxph(~ x + z, dat, episode = "ep")
  for (tr in c("km", "identity", "log", "rank")) {
    s <- wc_ph_test(fit, method = "schoenfeld", transform = tr)
    expect_equal(s$table$df, c(1L, 1L, 2L))
    expect_true(all(is.finite(s$table$statistic)))
  }
  expect_output(print(s), "weighted Schoenfeld")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(s))
})

test_that("score-process test detects a strong crossing effect", {
  set.seed(8)
  dat <- do.call(rbind, lapply(1:80, function(i) {
    x <- i %% 2
    # x = 1: Weibull shape 3 (crossing hazards); x = 0: exponential.
    g <- if (x == 1) stats::rweibull(15, 3, 1) else stats::rexp(15, 1)
    tt <- cumsum(g)
    ev <- tt[tt < 6]
    data.frame(
      id = i, gap = diff(c(0, ev, 6)),
      status = c(rep(1, length(ev)), 0), x = x
    )
  }))
  fit <- wc_coxph(~x, dat)
  expect_lt(wc_ph_test(fit, B = 500, seed = 1)$table$p.value[1], 0.01)
  expect_lt(wc_ph_test(fit, method = "schoenfeld")$table$p.value[1], 0.01)
})
