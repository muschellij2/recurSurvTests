sim_gap_data <- function(n = c(A = 8, B = 12), mult = NULL,
                         seed = 1, partial = FALSE) {
  set.seed(seed)
  if (is.null(mult)) mult <- stats::setNames(rep(1, length(n)), names(n))
  arms <- rep(names(n), n)
  out <- lapply(seq_along(arms), function(i) {
    fr <- stats::rlnorm(1, 0, 0.5)
    end <- stats::runif(1, 30, 50)
    tot <- 0
    g <- numeric()
    repeat {
      y <- ceiling(stats::rexp(1, 1 / (3 * fr * mult[[arms[i]]])) * 2) / 2
      if (tot + y >= end) {
        g <- c(g, end - tot)
        break
      }
      g <- c(g, y)
      tot <- tot + y
    }
    if (partial && i %% 5 == 0) g <- g[length(g)]  # single censored gap
    data.frame(id = i, arm = arms[i], episode = seq_along(g), gap = g,
               status = c(rep(1L, length(g) - 1), 0L))
  })
  do.call(rbind, out)
}

test_that("wc_fh_test with gamma = 0 reproduces wc_logrank exactly", {
  d <- sim_gap_data()
  for (r in c(0, 0.5, 1)) {
    for (tau in c(Inf, 8)) {
      a <- wc_logrank(d, "arm", episode = "episode", rho = r, tau = tau,
                      inference = "asymptotic")
      b <- wc_fh_test(d, "arm", episode = "episode", rho = r, gamma = 0,
                      tau = tau, inference = "asymptotic")
      expect_equal(b$G, a$G, tolerance = 1e-12)
      expect_equal(b$se, a$se, tolerance = 1e-12)
      expect_equal(b$z, a$z, tolerance = 1e-12)
      expect_equal(b$p.value, a$p.value, tolerance = 1e-12)
      expect_equal(b$subject_influence$psi, a$subject_influence$psi,
                   tolerance = 1e-12)
    }
  }
})

test_that("FH weights follow S(t-)^rho (1 - S(t-))^gamma", {
  d <- sim_gap_data()
  b <- wc_fh_test(d, "arm", episode = "episode", rho = 1, gamma = 2,
                  inference = "asymptotic")
  s <- b$detail$surv_left
  expect_equal(b$detail$weight, s * (1 - s)^2)
  expect_equal(b$detail$weight[1], 0)
})

test_that("stratified and trend tests reduce to existing tests", {
  d <- sim_gap_data()
  d$one <- "s"
  k <- wc_logrank_k(d, "arm", episode = "episode", inference = "asymptotic")
  s <- wc_stratified_test(d, "arm", "one", episode = "episode",
                          inference = "asymptotic")
  expect_equal(s$chisq, k$chisq, tolerance = 1e-10)
  expect_equal(s$df, 1L)
  a <- wc_logrank(d, "arm", episode = "episode", inference = "asymptotic")
  tr <- wc_trend_test(d, "arm", scores = c(A = 0, B = 1), episode = "episode",
                      inference = "asymptotic")
  expect_equal(tr$z, a$z, tolerance = 1e-10)
  expect_equal(tr$p.value, a$p.value, tolerance = 1e-10)
})

test_that("stratified score sums within-stratum scores", {
  d <- sim_gap_data(n = c(A = 10, B = 10))
  d$site <- ifelse(d$id %% 2 == 0, "s1", "s2")
  s <- wc_stratified_test(d, "arm", "site", episode = "episode",
                          inference = "asymptotic")
  n <- length(unique(d$id))
  parts <- vapply(c("s1", "s2"), function(ss) {
    di <- d[d$site == ss, ]
    wc_logrank(di, "arm", episode = "episode")$G * length(unique(di$id))
  }, numeric(1))
  # wc_logrank orients by first appearance; both strata start with arm A
  expect_equal(unname(s$score), sum(parts) / n, tolerance = 1e-10)
})

test_that("WC restricted mean is the per-subject mean of restricted gaps", {
  d <- sim_gap_data()
  tau <- 6
  r <- wc_rmst_test(d, "arm", tau = tau, episode = "episode",
                    inference = "asymptotic")
  per_subject <- function(dd) {
    mean(vapply(split(dd, dd$id), function(z) {
      used <- seq_len(max(1, nrow(z) - 1))
      mean(pmin(z$gap[used], tau))
    }, numeric(1)))
  }
  expect_equal(r$rmst0, per_subject(d[d$arm == "A", ]), tolerance = 1e-12)
  expect_equal(r$rmst1, per_subject(d[d$arm == "B", ]), tolerance = 1e-12)
  fit0 <- wc_surv(d[d$arm == "A", ], episode = "episode", tau = tau)
  expect_equal(r$rmst0, .recurrent_surv_rmst(fit0, tau), tolerance = 1e-12)
  # pseudo-values are the subject restricted means
  pa <- r$pseudo$rmst_pseudo[r$pseudo$group == "A"]
  expect_equal(mean(pa), r$rmst0, tolerance = 1e-10)
})

test_that("jackknife pseudo-curves equal subject empirical curves", {
  d <- sim_gap_data()
  p <- .wcc_prep(d, "arm", "id", "gap", "status", "episode", Inf)
  i0 <- p$grp == "A"
  ps <- .wcc_pseudo(p$R[i0, ], p$dN[i0, ])
  recs <- split(d, d$id)[p$ids[i0]]
  Si <- t(vapply(recs, function(z) {
    g <- z$gap[seq_len(max(1, nrow(z) - 1))]
    vapply(p$times, function(t) mean(g > t), numeric(1))
  }, numeric(length(p$times))))
  expect_equal(unname(ps$X), unname(Si), tolerance = 1e-12)
  expect_equal(colMeans(ps$X), ps$S, tolerance = 1e-12)
})

test_that("permutation p-values lie on the (1 + k) / (B + 1) lattice", {
  d <- sim_gap_data()
  B <- 49
  lattice_ok <- function(p) {
    p >= 1 / (B + 1) && p <= 1 && abs(p * (B + 1) - round(p * (B + 1))) < 1e-8
  }
  res <- list(
    wc_fh_test(d, "arm", episode = "episode", gamma = 1, B = B, seed = 2),
    wc_maxcombo_test(d, "arm", episode = "episode", B = B, seed = 2),
    wc_rmst_test(d, "arm", tau = 6, episode = "episode", B = B, seed = 2),
    wc_curve_test(d, "arm", episode = "episode", statistic = "ks", B = B, seed = 2),
    wc_curve_test(d, "arm", episode = "episode", statistic = "l2", B = B, seed = 2),
    wc_curve_test(d, "arm", episode = "episode", statistic = "cvm", B = B, seed = 2),
    wc_curve_test(d, "arm", episode = "episode", statistic = "integrated",
                  B = B, seed = 2),
    wc_trend_test(d, "arm", episode = "episode", B = B, seed = 2)
  )
  d$site <- ifelse(d$id %% 2 == 0, "s1", "s2")
  res[[length(res) + 1]] <- wc_stratified_test(d, "arm", "site",
                                               episode = "episode", B = B, seed = 2)
  for (r in res) {
    expect_s3_class(r, "wc_compare_test")
    expect_true(lattice_ok(r$p.value))
  }
  # reproducible with a seed
  expect_equal(
    wc_fh_test(d, "arm", episode = "episode", B = B, seed = 5)$p.value,
    wc_fh_test(d, "arm", episode = "episode", B = B, seed = 5)$p.value
  )
})

test_that("jackknife_df and asymptotic options return valid p-values", {
  d <- sim_gap_data(partial = TRUE)
  f <- wc_fh_test(d, "arm", episode = "episode", inference = "jackknife_df")
  expect_true(is.finite(f$nu) && f$nu >= 1)
  expect_true(f$p.value > 0 && f$p.value <= 1)
  r <- wc_rmst_test(d, "arm", tau = 6, episode = "episode",
                    inference = "jackknife_df")
  expect_true(r$nu >= 1 && r$nu <= r$n_subjects - 2)
  expect_true(r$conf.int[1] < r$estimate && r$estimate < r$conf.int[2])
  for (s in c("ks", "l2", "cvm", "integrated")) {
    x <- wc_curve_test(d, "arm", episode = "episode", statistic = s, tau = 10,
                       inference = "asymptotic", B = 99, seed = 1)
    expect_true(x$p.value >= 0 && x$p.value <= 1)
  }
  x <- wc_curve_test(d, "arm", episode = "episode", statistic = "integrated",
                     inference = "jackknife_df")
  expect_true(is.finite(x$nu))
  expect_error(wc_curve_test(d, "arm", episode = "episode", statistic = "ks",
                             inference = "jackknife_df"), "integrated")
  d$site <- ifelse(d$id %% 2 == 0, "s1", "s2")
  s <- wc_stratified_test(d, "arm", "site", episode = "episode",
                          inference = "jackknife_df")
  expect_true(is.finite(s$F) && s$p.value > 0 && s$p.value <= 1)
})

test_that("MaxCombo with one weight matches the FH test", {
  skip_if_not_installed("mvtnorm")
  d <- sim_gap_data()
  m <- wc_maxcombo_test(d, "arm", episode = "episode", weights = list(c(0, 1)),
                        inference = "asymptotic")
  f <- wc_fh_test(d, "arm", episode = "episode", rho = 0, gamma = 1,
                  inference = "asymptotic")
  expect_equal(m$weights$z, f$z, tolerance = 1e-10)
  expect_equal(m$p.value, f$p.value, tolerance = 1e-6)
  m4 <- wc_maxcombo_test(d, "arm", episode = "episode", inference = "asymptotic")
  expect_equal(nrow(m4$weights), 4)
  expect_true(all(abs(diag(m4$corr) - 1) < 1e-12))
  # the max over weights is never less significant than the Bonferroni bound
  expect_true(m4$p.value <= min(1, 4 * 2 * stats::pnorm(-m4$statistic)) + 1e-8)
  expect_true(m4$p.value >= 2 * stats::pnorm(-m4$statistic) - 1e-8)
})

test_that("curve tests detect identical curves and give a coherent band", {
  d <- sim_gap_data(n = c(A = 6, B = 6))
  d2 <- d
  d2$id <- d2$id + 1000
  d2$arm <- ifelse(d2$arm == "A", "B", "A")
  dd <- rbind(d, d2)  # each arm has the same set of subject histories
  x <- wc_curve_test(dd, "arm", episode = "episode", statistic = "l2",
                     inference = "asymptotic")
  expect_equal(x$statistic, 0, tolerance = 1e-12)
  b <- wc_interval_test(sim_gap_data(n = c(A = 15, B = 15),
                                     mult = c(A = 1, B = 2)),
                        "arm", episode = "episode", tau = 10, B = 199, seed = 1)
  ok <- !is.na(b$band$lower)
  expect_true(all(b$band$lower[ok] <= b$band$diff[ok]))
  expect_true(all(b$band$upper[ok] >= b$band$diff[ok]))
  expect_equal(any(b$band$differs), b$p.value <= 0.05 + 1e-12)
  expect_true(is.data.frame(b$regions))
})

test_that("TOST concludes equivalence only for wide margins", {
  d <- sim_gap_data(n = c(A = 15, B = 15))
  wide <- wc_tost(d, "arm", tau = 6, margins = c(-5, 5), episode = "episode")
  narrow <- wc_tost(d, "arm", tau = 6, margins = c(-0.01, 0.01),
                    episode = "episode")
  expect_true(wide$equivalent)
  expect_false(narrow$equivalent)
  expect_equal(wide$p.value, max(wide$p.lower, wide$p.upper))
  expect_error(wc_tost(d, "arm", tau = 6, margins = c(1, -1),
                       episode = "episode"), "lower < upper")
})

test_that("input checks", {
  d <- sim_gap_data(n = c(A = 4, B = 4, C = 4))
  expect_error(wc_fh_test(d, "arm", episode = "episode"), "exactly two groups")
  expect_error(wc_fh_test(d[d$arm != "C", ], "arm", gamma = -1), "nonnegative")
  expect_error(wc_rmst_test(d[d$arm != "C", ], "arm", episode = "episode"),
               "tau")
  k <- wc_stratified_test(transform(d, s = 1), "arm", "s", episode = "episode",
                          inference = "asymptotic")
  expect_equal(k$df, 2L)
  expect_equal(k$chisq, wc_logrank_k(d, "arm", episode = "episode",
                                     inference = "asymptotic")$chisq,
               tolerance = 1e-10)
})

test_that("fast jackknife replicates equal explicit delete-one refits", {
  set.seed(42)
  d <- do.call(rbind, lapply(1:30, function(i) {
    gp <- round(rexp(5, rgamma(1, 2, 2)), 1) + 0.1
    cc <- runif(1, 1, 5); k <- sum(cumsum(gp) < cc)
    data.frame(id = i, episode = seq_len(k + 1),
               gap = c(gp[seq_len(k)], cc - sum(gp[seq_len(k)])),
               status = c(rep(1, k), 0), grp = c("a", "b", "c")[1 + i %% 3],
               st = c("s1", "s2")[1 + (i %% 2)])
  }))
  prep <- .wcc_prep(d, "grp", "id", "gap", "status", "episode", Inf,
                    strata = "st", two_groups = FALSE, min_per_group = 1L)
  Zm <- cbind(as.numeric(prep$grp == "b"), as.numeric(prep$grp == "c"))
  rg <- rbind(c(0, 0), c(1, 0), c(0, 1), c(1, 1))
  for (st in list(NULL, prep$strata)) {
    fast <- .wcc_core_jackknife(prep$R, prep$dN, Zm, rg, st)
    slow <- t(vapply(seq_len(prep$n), function(i) {
      .wcc_core(prep$R[-i, , drop = FALSE], prep$dN[-i, , drop = FALSE],
                Zm[-i, , drop = FALSE], rg, if (is.null(st)) NULL else st[-i])$G
    }, numeric(ncol(fast))))
    expect_equal(fast, slow, tolerance = 1e-12)
  }
})

test_that("group order follows factor levels or sorted values, not id order", {
  set.seed(5)
  d <- do.call(rbind, lapply(1:20, function(i) {
    gp <- rexp(3, if (i %% 2) 1 else 0.6)
    data.frame(id = i, episode = 1:4, gap = c(gp, 0.3), status = c(1, 1, 1, 0),
               arm = if (i %% 2) "trt" else "ctl")
  }))
  # Subject 1 is "trt", so first appearance would make "trt" the reference.
  lr <- wc_logrank(d, "arm", episode = "episode", inference = "asymptotic")
  expect_identical(c(lr$group0, lr$group1), c("ctl", "trt"))
  d$arm_f <- factor(d$arm, levels = c("trt", "ctl"))
  lf <- wc_logrank(d, "arm_f", episode = "episode", inference = "asymptotic")
  expect_identical(c(lf$group0, lf$group1), c("trt", "ctl"))
  expect_equal(lf$z, -lr$z)
  expect_equal(lf$p.value, lr$p.value)
  ct <- recurrent_surv_contrast_ci(d, "arm", episode = "episode", times = 1,
                                   B = 100, seed = 1)
  expect_identical(ct$groups, c("ctl", "trt"))
  rm <- wc_rmst_test(d, "arm", tau = 2, episode = "episode",
                     inference = "asymptotic")
  rf <- wc_rmst_test(d, "arm_f", tau = 2, episode = "episode",
                     inference = "asymptotic")
  expect_equal(rf$estimate, -rm$estimate)
  k <- wc_logrank_k(d, "arm", episode = "episode", inference = "asymptotic")
  expect_named(k$score, "trt")
})
