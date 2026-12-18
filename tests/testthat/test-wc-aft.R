sim_aft <- function(n, gamma = 0, seed = 1, two = FALSE) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n), function(i) {
    z <- rnorm(1, 2, 1)
    z2 <- rbinom(1, 1, 0.5)
    mu <- 4 - z - gamma * z^2 - 0.3 * z2 * two
    cc <- exp(4 - z - gamma * z^2) * rlnorm(1, 1.2, 1)
    ev <- cumsum(exp(mu + rnorm(40)))
    ev <- ev[ev < cc]
    data.frame(
      id = i, gap = diff(c(0, ev, cc)),
      status = c(rep(1L, length(ev)), 0L), z = z, z2 = z2
    )
  }))
}

## Pairwise L1 form of the weighted Gehan loss (Jin et al. 2003), solved by
## quantreg as an independent check
gehan_rq <- function(fit) {
  ud <- fit$used_data
  X <- fit$x
  e <- log(ud$.wc_gap)
  d <- ud$.wc_status
  w <- ud$.wc_w
  N <- length(e)
  ii <- rep(seq_len(N), N)
  kk <- rep(seq_len(N), each = N)
  keep <- d[ii] == 1 & ii != kk
  ii <- ii[keep]
  kk <- kk[keep]
  cc <- w[ii] * w[kk]
  xx <- X[kk, , drop = FALSE] - X[ii, , drop = FALSE]
  r <- quantreg::rq.wfit(rbind(xx, colSums(cc * xx)), c(e[kk] - e[ii], 1e10),
                         weights = c(cc, 1), tau = 0.5, method = "br")
  unname(r$coefficients)
}

test_that("wc_aft() matches the pairwise L1 Gehan solution", {
  skip_if_not_installed("quantreg")
  d <- sim_aft(40, two = TRUE)
  f1 <- wc_aft(~ z, d, se = "none")
  f2 <- wc_aft(~ z + z2, d, se = "none")
  expect_equal(unname(coef(f1)), gehan_rq(f1), tolerance = 1e-6)
  expect_equal(unname(coef(f2)), gehan_rq(f2), tolerance = 1e-5)
})

test_that("the O(N log N) Gehan loss and gradient match brute force", {
  d <- sim_aft(25, two = TRUE)
  f <- wc_aft(~ z + z2, d, se = "none")
  ud <- f$used_data
  ly <- log(ud$.wc_gap)
  b <- c(-0.8, 0.1)
  e <- ly - drop(f$x %*% b)
  brute_loss <- 0
  brute_grad <- c(0, 0)
  for (a in seq_along(e)) {
    if (ud$.wc_status[a] == 0) next
    gt <- e > e[a]
    brute_loss <- brute_loss + ud$.wc_w[a] * sum(ud$.wc_w[gt] * (e[gt] - e[a]))
    brute_grad <- brute_grad + ud$.wc_w[a] *
      colSums(ud$.wc_w[gt] * sweep(-f$x[gt, , drop = FALSE], 2, f$x[a, ], "+"))
  }
  lg <- .wc_gehan_lg(b, ly, f$x, ud$.wc_status, ud$.wc_w)
  expect_equal(lg$loss, brute_loss)
  expect_equal(unname(lg$grad), unname(brute_grad))
})

test_that("wc_aft() recovers the coefficient and gives bootstrap SEs", {
  d <- sim_aft(150, seed = 3)
  f <- wc_aft(~ z, d, B = 50, seed = 1)
  expect_lt(abs(coef(f) - (-1)), 4 * sqrt(vcov(f)[1, 1]))
  expect_equal(dim(f$boot), c(50L, 1L))
  tab <- tidy.wc_aft(f, conf.int = TRUE)
  expect_true(all(c("estimate", "std.error", "conf.low") %in% names(tab)))
  expect_output(print(f), "Gehan AFT")
  expect_null(wc_aft(~ z, d, se = "none")$var)
})

test_that("wc_aft() refuses gap-varying covariates", {
  d <- sim_aft(20)
  d$zg <- rnorm(nrow(d))
  expect_error(wc_aft(~ zg, d, se = "none"), "subject-level")
})

test_that("observed AFT residual processes match a direct computation", {
  d <- sim_aft(60, seed = 4)
  fit <- wc_aft(~ z, d, se = "none")
  core <- .wc_aft_check_core(fit, c("functional_form", "global"), B = 5,
                             seed = 1)
  ud <- fit$used_data
  r <- ud$.wc_gap * exp(-fit$x[, 1] * coef(fit))
  w <- ud$.wc_w
  dl <- ud$.wc_status
  ut <- sort(unique(r[dl == 1]))
  L <- cumsum(vapply(ut, function(t) {
    sum(w[r == t & dl == 1]) / sum(w[r >= t])
  }, numeric(1)))
  Lam <- function(t) if (any(ut <= t)) L[max(which(ut <= t))] else 0
  sf <- factor(ud$.wc_id, levels = unique(ud$.wc_id))
  zs <- tapply(fit$x[, 1], sf, `[`, 1)
  Mi <- tapply(w * (dl - vapply(r, Lam, numeric(1))), sf, sum)
  ff <- vapply(sort(unique(zs)), function(z0) sum(Mi[zs <= z0]), numeric(1))
  expect_equal(core$obs[[1]], unname(ff))
  ## The residuals sum to zero, so the process ends at 0
  expect_equal(tail(core$obs[[1]], 1), 0, tolerance = 1e-10)
  tg <- ut[unique(round(seq(1, length(ut), length.out = 50)))]
  zr <- which(!duplicated(zs))
  zr <- zr[unique(round(seq(1, length(zr), length.out = 50)))]
  G <- vapply(tg, function(t) {
    Mt <- tapply(w * (dl * (r <= t) - vapply(pmin(r, t), Lam, numeric(1))),
                 sf, sum)
    vapply(zs[zr], function(z0) sum(Mt[zs <= z0]), numeric(1))
  }, numeric(length(zr)))
  expect_equal(core$obs[[2]], as.vector(G))
})

test_that("wc_aft_check() gives valid p-values, methods and reproducibility", {
  d <- sim_aft(50, seed = 5)
  fit <- wc_aft(~ z, d, se = "none")
  a <- wc_aft_check(fit, type = c("functional_form", "link", "global"),
                    B = 40, seed = 2)
  b <- wc_aft_check(fit, type = c("functional_form", "link", "global"),
                    B = 40, seed = 2)
  expect_identical(a$table, b$table)
  expect_true(all(a$table$p.value > 0 & a$table$p.value <= 1))
  ## One covariate: link and functional form agree
  expect_equal(a$table$statistic[1], a$table$statistic[2])
  s <- wc_aft_check(fit, B = 40, seed = 2, standardize = TRUE)
  expect_true(s$standardize)
  expect_output(print(a), "AFT model")
  expect_s3_class(a, "wc_cox_check")
  expect_equal(nrow(tidy.wc_cox_check(a)), 3L)
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(s))
})

test_that("wc_aft_check() detects a quadratic term", {
  d <- sim_aft(150, gamma = 0.4, seed = 7)
  fit <- wc_aft(~ z, d, se = "none")
  chk <- wc_aft_check(fit, B = 200, seed = 1)
  expect_lt(chk$table$p.value, 0.05)
})
