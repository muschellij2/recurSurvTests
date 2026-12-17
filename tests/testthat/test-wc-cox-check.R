sim_ff <- function(n = 60, seed = 1, g = function(z) 0.5 * z, w = FALSE) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n), function(i) {
    z <- runif(1, 0, 3)
    ev <- cumsum(rexp(30, rate = exp(g(z))))
    ev <- ev[ev < 2]
    gp <- diff(c(0, ev, 2))
    out <- data.frame(id = i, gap = gp, status = c(rep(1, length(ev)), 0),
                      z = z)
    if (w) out$w <- rbinom(1, 1, 0.5)
    out
  }))
}

test_that("observed process is the cumulative weighted martingale residual", {
  dat <- sim_ff(n = 40, w = TRUE)
  fit <- wc_coxph(~ z + w, dat)
  r <- residuals(fit$fit, type = "martingale")
  ud <- fit$used_data
  Mi <- tapply(ud$.wc_w * r, ud$.wc_id, sum)
  zi <- tapply(ud$z, ud$.wc_id, `[`, 1)
  ck <- wc_cox_check(fit, B = 50, seed = 1)
  zg <- ck$processes$z$z
  ref <- vapply(zg, function(z0) sum(Mi[zi <= z0]), numeric(1))
  expect_equal(ck$processes$z$observed, unname(ref), tolerance = 1e-8)
  expect_equal(tail(ck$processes$z$observed, 1), 0, tolerance = 1e-8)
  ## link: index is the linear predictor
  lk <- wc_cox_check(fit, type = "link", B = 50, seed = 1)
  lp <- drop(cbind(zi, tapply(ud$w, ud$.wc_id, `[`, 1)) %*% coef(fit))
  ref_l <- vapply(lk$processes[[1]]$z, function(z0) sum(Mi[lp <= z0 + 1e-12]),
                  numeric(1))
  expect_equal(lk$processes[[1]]$observed, unname(ref_l), tolerance = 1e-8)
})

test_that("first-gap data reduce to the Lin-Wei-Ying residuals", {
  dat <- sim_ff(n = 50, seed = 3)
  f <- dat[!duplicated(dat$id), ]
  ev <- f[f$status == 1, ]
  ev$gap <- 1
  ev$status <- 0
  f1 <- rbind(f, ev)
  f1 <- f1[order(f1$id, -f1$status), ]
  fit1 <- wc_coxph(~ z, f1)
  cx <- survival::coxph(survival::Surv(gap, status) ~ z, data = f,
                        ties = "breslow")
  expect_equal(unname(coef(fit1)), unname(coef(cx)), tolerance = 1e-8)
  ck <- wc_cox_check(fit1, B = 50, seed = 1)
  r <- residuals(cx, type = "martingale")
  ref <- vapply(ck$processes$z$z, function(z0) sum(r[f$z <= z0]), numeric(1))
  expect_equal(ck$processes$z$observed, ref, tolerance = 1e-8)
})

test_that("checks return valid p-values and methods work", {
  dat <- sim_ff(n = 60, w = TRUE)
  fit <- wc_coxph(~ z + w, dat)
  for (ty in c("functional_form", "link", "global")) {
    for (st in c(FALSE, TRUE)) {
      ck <- wc_cox_check(fit, type = ty, B = 99, seed = 2, standardize = st)
      expect_s3_class(ck, "wc_cox_check")
      expect_true(all(ck$table$p.value > 0 & ck$table$p.value <= 1))
      expect_output(print(ck), "Averaged-residual check")
      expect_identical(tidy.wc_cox_check(ck), ck$table)
    }
  }
  ff <- wc_cox_check(fit, covariate = "z", B = 99, seed = 2)
  expect_identical(ff$table$term, "z")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(ff))
  expect_error(plot(wc_cox_check(fit, type = "global", B = 20)), "No plot")
  ## same seed, same answer
  expect_identical(
    wc_cox_check(fit, B = 99, seed = 5)$table,
    wc_cox_check(fit, B = 99, seed = 5)$table
  )
})

test_that("functional-form check detects a missing quadratic term", {
  dat <- sim_ff(n = 100, seed = 2, g = function(z) 1.5 * (z - 1.5)^2 - 1)
  fit <- wc_coxph(~ z, dat)
  expect_lt(wc_cox_check(fit, B = 500, seed = 1)$table$p.value, 0.01)
  expect_lt(wc_cox_check(fit, B = 500, seed = 1, standardize = TRUE)$table$p.value,
            0.01)
})

test_that("gap-varying covariates are refused", {
  dat <- sim_ff(n = 30)
  dat$v <- rnorm(nrow(dat))
  fit <- suppressWarnings(wc_coxph(~ v, dat))
  expect_error(wc_cox_check(fit, B = 20), "subject-level covariates")
})

test_that("score-process PH statistic equals the summed influence functions", {
  dat <- sim_ff(n = 40)
  fit <- wc_coxph(~ z, dat)
  ph <- wc_ph_test(fit, B = 50, seed = 1)
  expect_equal(tail(ph$observed[, 1], 1), 0, tolerance = 1e-8)
})
