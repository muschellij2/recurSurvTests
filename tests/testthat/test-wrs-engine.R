sim_gap_data <- function(n, K = 2, epoch = 0.5, max_m = 8, seed = 1,
                         frail_sd = 0.6) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n), function(i) {
    m <- sample.int(max_m, 1)
    g <- stats::rexp(m, 1 / (3 * stats::rlnorm(1, 0, frail_sd)))
    if (!is.null(epoch)) g <- ceiling(g / epoch) * epoch
    data.frame(id = i, episode = seq_len(m), gap = g,
               status = c(rep(1L, m - 1L), 0L),
               arm = LETTERS[ceiling(i * K / n)])
  }))
}

engine_inputs <- function(d, tau = Inf) {
  dd <- recurSurvTests:::.validate_gap_data(d, "id", "gap", "status", "episode")
  recs <- recurSurvTests:::.subject_records(dd, "id", "gap", "status")
  list(recs = recs, times = recurSurvTests:::.event_grid(recs, tau))
}

test_that("sort-based WRS engine equals the reference loop", {
  settings <- list(
    list(seed = 1, epoch = 0.5, tau = Inf),       # 30-second epoch ties
    list(seed = 2, epoch = 0.5, tau = 4),         # truncation
    list(seed = 3, epoch = NULL, tau = Inf),      # continuous times
    list(seed = 4, epoch = NULL, tau = 2.5),
    list(seed = 5, epoch = 1, tau = Inf, max_m = 2) # many m = 1 subjects
  )
  for (s in settings) {
    d <- sim_gap_data(40, epoch = s$epoch, seed = s$seed,
                      max_m = if (is.null(s$max_m)) 8 else s$max_m)
    inp <- engine_inputs(d, s$tau)
    expect_true(any(vapply(inp$recs, `[[`, integer(1), "m") == 1L))
    fast <- recurSurvTests:::.wrs_components(inp$recs, inp$times)
    ref <- recurSurvTests:::.wrs_components_reference(inp$recs, inp$times)
    expect_equal(dim(fast$R_i), c(length(inp$recs), length(inp$times)))
    expect_equal(fast$R_i, ref$R_i, tolerance = 1e-12)
    expect_equal(fast$dN_i, ref$dN_i, tolerance = 1e-12)
  }
})

test_that("WRS engine handles single subjects, grids off the data and unsorted grids", {
  d <- sim_gap_data(1, seed = 7, max_m = 6)
  inp <- engine_inputs(d)
  expect_equal(
    recurSurvTests:::.wrs_components(inp$recs, inp$times),
    recurSurvTests:::.wrs_components_reference(inp$recs, inp$times),
    tolerance = 1e-12
  )
  d <- sim_gap_data(10, seed = 8)
  inp <- engine_inputs(d)
  grid <- c(0, 0.25, inp$times, max(inp$times) + 1)
  expect_equal(
    recurSurvTests:::.wrs_components(inp$recs, grid),
    recurSurvTests:::.wrs_components_reference(inp$recs, grid),
    tolerance = 1e-12
  )
  unsorted <- rev(inp$times)
  expect_equal(
    recurSurvTests:::.wrs_components(inp$recs, unsorted),
    recurSurvTests:::.wrs_components_reference(inp$recs, unsorted),
    tolerance = 1e-12
  )
  empty <- recurSurvTests:::.wrs_components(inp$recs, numeric())
  expect_equal(dim(empty$R_i), c(10L, 0L))
})

test_that("split-once cluster bootstrap reproduces the earlier draws", {
  old_boot <- function(d, id) {
    ids <- unique(d[[id]])
    draw <- sample(ids, length(ids), replace = TRUE)
    pieces <- lapply(seq_along(draw), function(ii) {
      z <- d[d[[id]] == draw[ii], , drop = FALSE]
      z[[id]] <- ii
      z
    })
    do.call(rbind, pieces)
  }
  d <- sim_gap_data(15, seed = 9)
  d <- d[sample(nrow(d)), ]
  set.seed(11)
  a <- old_boot(d, "id")
  set.seed(11)
  b <- recurSurvTests:::.cluster_bootstrap_df(d, "id")
  rownames(a) <- NULL
  expect_identical(a, b)
})
