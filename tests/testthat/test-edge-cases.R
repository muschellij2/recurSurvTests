# Input checks, empty results, print/tidy methods and less-used branches.

edge_data <- function(n = 24, seed = 11) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n), function(i) {
    k <- 3L
    g <- rexp(k, if (i <= n / 2) 1 else 0.7)
    data.frame(id = i, episode = seq_len(k + 1L), gap = c(g, 0.5),
               status = c(rep(1L, k), 0L),
               arm = if (i <= n / 2) "A" else "B",
               pair = ((i - 1L) %% (n / 2)) + 1L)
  }))
}

test_that("curve estimators return empty frames when no gap is within tau", {
  d <- edge_data()
  tiny <- min(d$gap[d$status == 1]) / 2
  for (f in list(wc_surv, psh_surv)) {
    out <- f(d, episode = "episode", tau = tiny)
    expect_s3_class(out, "data.frame")
    expect_equal(nrow(out), 0L)
    expect_named(out, c("time", "risk", "dN", "dLambda", "surv_left", "surv"))
  }
})

test_that("RMST and quantile CIs validate inputs and flag unreached quantiles", {
  d <- edge_data()
  expect_error(recurrent_surv_rmst_ci(d, episode = "episode"), "tau")
  expect_error(recurrent_surv_rmst_ci(d, episode = "episode", tau = 1, B = 10),
               "B >= 100")
  r <- recurrent_surv_rmst_ci(d, estimator = "psh", episode = "episode",
                              tau = 1, B = 100, seed = 1)
  expect_true(r$lower <= r$estimate && r$estimate <= r$upper)

  expect_error(recurrent_surv_quantile_ci(d, survival_prob = 1), "survival_prob")
  expect_error(recurrent_surv_quantile_ci(d, conf.level = 1.2), "conf.level")
  expect_error(recurrent_surv_quantile_ci(d, B = 50), "B >= 100")
  q <- recurrent_surv_quantile_ci(d, episode = "episode", survival_prob = 0.01,
                                  tau = 0.5, B = 100, seed = 1,
                                  keep_bootstrap = TRUE)
  expect_true(is.infinite(q$estimate))
  expect_true(q$n_infinite > 0)
  expect_match(q$warning, "restricted mean")
  expect_length(q$bootstrap_quantile, q$bootstrap_success)
})

test_that("contrast CI: input checks, ratio, simultaneous and paired bootstrap", {
  d <- edge_data()
  expect_error(recurrent_surv_contrast_ci(d, "nope"), "Missing group")
  expect_error(recurrent_surv_contrast_ci(d, "arm", pair = "nope"), "Missing pair")
  expect_error(recurrent_surv_contrast_ci(d, "arm", B = 10), "B >= 100")
  d3 <- d; d3$arm[d3$id == 1] <- "C"
  expect_error(recurrent_surv_contrast_ci(d3, "arm", episode = "episode", B = 100),
               "exactly two levels")
  expect_error(recurrent_surv_contrast_ci(d, "arm", episode = "episode",
                                          tau = 1e-6, B = 100),
               "No completed")
  tt <- c(0.5, 1)
  ra <- recurrent_surv_contrast_ci(d, "arm", episode = "episode", times = tt,
                                   contrast = "ratio", interval = "simultaneous",
                                   B = 100, seed = 2)
  expect_true(is.finite(ra$critical.value))
  expect_true(all(ra$curve$lower <= ra$curve$estimate &
                    ra$curve$estimate <= ra$curve$upper))
  pr <- recurrent_surv_contrast_ci(d, "arm", pair = "pair", episode = "episode",
                                   times = tt, estimator = "psh", B = 100,
                                   seed = 3)
  expect_equal(pr$curve$time, tt)
  expect_equal(pr$bootstrap_success + pr$bootstrap_failures, 100L)
})

test_that("paired permutation checks its pairing structure", {
  d <- edge_data()
  expect_error(wc_paired_permutation(d, "nope", "arm"), "Missing pair")
  expect_error(wc_paired_permutation(d, "pair", "nope"), "Missing group")
  expect_error(wc_paired_permutation(d, "pair", "arm", B = 0), "positive integer")
  bad <- d; bad$pair[bad$id == 1] <- 99L
  expect_error(wc_paired_permutation(bad, "pair", "arm", episode = "episode", B = 9),
               "exactly two ids")
  same <- d; same$arm[same$id == 13] <- "A"
  expect_error(wc_paired_permutation(same, "pair", "arm", episode = "episode", B = 9),
               "exactly two ids")
  three <- d; three$arm[three$id == 1] <- "C"
  expect_error(wc_paired_permutation(three, "pair", "arm", episode = "episode", B = 9),
               "exactly two groups")
  vary <- d; vary$pair[vary$id == 1 & vary$episode == 2] <- 5L
  expect_error(wc_paired_permutation(vary, "pair", "arm", episode = "episode", B = 9),
               "constant within each id")
})

test_that("Zhao rank test print and tidy methods, and input errors", {
  d <- edge_data()
  z <- zhao_rank_test(d, "arm", episode = "episode")
  expect_output(print(z), "p-value")
  td <- tidy.zhao_rank_test(z)
  expect_equal(nrow(td), 1L)
  expect_equal(td$p.value, z$p.value)
  expect_equal(td$group0, z$group0)
  expect_error(zhao_rank_test(d, "nope", episode = "episode"), "Missing group")
  d3 <- d; d3$arm[d3$id == 1] <- "C"
  expect_error(zhao_rank_test(d3, "arm", episode = "episode"), "exactly two")
  expect_error(zhao_rank_test(d, "arm", episode = "episode", tau = 1e-6),
               "No completed")
})

test_that("Zhao simulation validates inputs and runs every distribution", {
  expect_error(zhao_rank_simulation(n_sim = 0), "n_sim")
  expect_error(zhao_rank_simulation(n_sim = 1, n_per_group = 1), "n_per_group")
  expect_error(zhao_rank_simulation(n_sim = 1, heterogeneity = c(2, 1)),
               "heterogeneity")
  expect_error(zhao_rank_simulation(n_sim = 1, followup = -1), "followup")
  expect_error(zhao_rank_simulation(n_sim = 1, alpha = 2), "alpha")
  expect_error(zhao_rank_simulation(n_sim = 1, treatment_time_multiplier = 0),
               "treatment_time_multiplier")
  expect_error(zhao_rank_simulation(n_sim = 1, time_resolution = -1),
               "time_resolution")
  expect_error(zhao_rank_simulation(n_sim = 1, scenario = "psg_200",
                                    target_events = -1), "target_events")
  for (dist in c("weibull", "lognormal", "loglogistic")) {
    s <- zhao_rank_simulation(n_sim = 2, n_per_group = 6, distribution = dist,
                              time_resolution = 0.5, seed = 1)
    expect_true(is.list(s) || is.data.frame(s))
  }
})
