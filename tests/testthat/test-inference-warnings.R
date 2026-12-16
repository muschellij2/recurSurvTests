warn_data <- function(n_per_arm, seed = 1) {
  set.seed(seed)
  n <- 2 * n_per_arm
  do.call(rbind, lapply(seq_len(n), function(i) {
    m <- sample.int(5, 1) + 1L
    data.frame(id = i, episode = seq_len(m), gap = stats::rexp(m) + 0.1,
               status = c(rep(1L, m - 1L), 0L),
               arm = if (i <= n_per_arm) "A" else "B")
  }))
}

with_opts <- function(opts, code) {
  old <- options(opts)
  on.exit(options(old))
  force(code)
}

test_that("analytic references warn when the smallest arm is small", {
  d <- warn_data(6)
  with_opts(list(recurSurvTests.min_arm = 15), {
    expect_warning(wc_logrank(d, "arm", episode = "episode"),
                   class = "recurSurvTests_inference_warning")
    expect_warning(wc_logrank_k(d, "arm", episode = "episode",
                                inference = "asymptotic"),
                   "smallest group has 6")
    expect_warning(wc_fh_test(d, "arm", episode = "episode",
                              inference = "jackknife_df"),
                   class = "recurSurvTests_inference_warning")
    expect_no_warning(wc_logrank(d, "arm", episode = "episode",
                                 inference = "permutation", B = 19, seed = 1))
  })
})

test_that("permutation warns above the large-sample threshold", {
  d <- warn_data(6)
  with_opts(list(recurSurvTests.min_arm = 0, recurSurvTests.perm_warn_n = 10), {
    expect_warning(wc_logrank(d, "arm", episode = "episode",
                              inference = "permutation", B = 19, seed = 1),
                   "Permutation inference with 12 subjects")
    expect_warning(wc_curve_test(d, "arm", episode = "episode", B = 19,
                                 seed = 1),
                   class = "recurSurvTests_inference_warning")
    expect_no_warning(wc_logrank(d, "arm", episode = "episode"))
  })
})

test_that("internal callers do not emit the warnings", {
  d <- warn_data(4)
  d$pair <- ((d$id - 1) %% 4) + 1
  with_opts(list(recurSurvTests.min_arm = 15), {
    expect_no_warning(wc_paired_permutation(d, pair = "pair", group = "arm",
                                            episode = "episode", B = 9,
                                            seed = 1))
  })
})

test_that("effective-df references warn when nu_hat is small", {
  d <- warn_data(6)
  with_opts(list(recurSurvTests.min_nu = 1e6), {
    expect_warning(wc_logrank(d, "arm", episode = "episode"),
                   "Effective degrees of freedom nu_hat")
    expect_warning(wc_logrank(d, "arm", episode = "episode",
                              inference = "hc0_df"),
                   class = "recurSurvTests_inference_warning")
    expect_warning(wc_logrank_k(d, "arm", episode = "episode"),
                   class = "recurSurvTests_inference_warning")
    expect_warning(wc_fh_test(d, "arm", episode = "episode",
                              inference = "jackknife_df"),
                   class = "recurSurvTests_inference_warning")
    expect_warning(wc_rmst_test(d, "arm", tau = 2, episode = "episode",
                                inference = "jackknife_df"),
                   class = "recurSurvTests_inference_warning")
    expect_no_warning(wc_logrank(d, "arm", episode = "episode",
                                 inference = "asymptotic"))
    expect_no_warning(wc_logrank(d, "arm", episode = "episode",
                                 inference = "permutation", B = 19, seed = 1))
  })
  with_opts(list(recurSurvTests.min_nu = 0), {
    expect_no_warning(wc_logrank(d, "arm", episode = "episode"))
  })
})
