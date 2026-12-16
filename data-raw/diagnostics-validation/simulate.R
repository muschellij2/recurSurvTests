# Size and power of the Wang-Chang assumption diagnostics (roadmap Phase 2).
#
# Scenarios (identical windows, n subjects, gaps in minutes):
#   renewal_nofrailty  stationary renewal, no frailty: every diagnostic is null,
#                      including WC vs PSH.
#   renewal_frailty    stationary renewal with lognormal frailty: the
#                      exchangeability diagnostics (order, trend, serial, drift)
#                      are null; WC vs PSH should reject (frailty makes cluster
#                      size informative).
#   markov             persistent two-state (short/long) Markov gap process,
#                      stay probability 0.95: the serial test should have power.
#   drift              gap scale grows with elapsed time: the drift (and trend)
#                      tests should have power.
#   first_gap          first gap drawn from a distribution 3x longer: the order
#                      test should have power.
#
# Usage (from the package root):
#   Rscript data-raw/diagnostics-validation/simulate.R [nrep] [n] [B] [cores]
# Defaults (smoke test): nrep = 200, n = 20, B = 199, cores = 6.
# Output: data-raw/diagnostics-validation/results-smoke.csv (rejection rates
# at alpha = 0.05 with Monte-Carlo standard errors).

pkgload::load_all(quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
nrep <- if (length(args) >= 1) as.integer(args[1]) else 200L
n_subj <- if (length(args) >= 2) as.integer(args[2]) else 20L
B <- if (length(args) >= 3) as.integer(args[3]) else 199L
cores <- if (length(args) >= 4) as.integer(args[4]) else 6L
alpha <- 0.05
source(file.path("data-raw", "sim-progress.R"))
sim_header("diagnostics-validation",
           list(nrep = nrep, n = n_subj, B = B, cores = cores))

# One subject: lognormal gaps (sdlog 0.9) with median scale `sc`, observed in
# a window C ~ U(40, 60). Returns long gap-format rows.
sim_subject <- function(id, scenario, frail_sd) {
  C <- stats::runif(1, 40, 60)
  z <- exp(stats::rnorm(1, 0, frail_sd))
  state <- sample(1:2, 1)
  g <- numeric()
  tot <- 0
  repeat {
    sc <- 2 * z
    if (scenario == "drift") sc <- sc * (1 + 2 * tot / 50)
    if (scenario == "first_gap" && !length(g)) sc <- sc * 3
    if (scenario == "markov") {
      if (length(g) && stats::runif(1) > 0.95) state <- 3 - state
      sc <- z * c(1, 4)[state]
    }
    y <- stats::rlnorm(1, log(sc), 0.9)
    if (tot + y >= C) {
      g <- c(g, C - tot)
      break
    }
    g <- c(g, y)
    tot <- tot + y
  }
  data.frame(id = id, gap = g, status = c(rep(1, length(g) - 1), 0))
}

scenarios <- data.frame(
  scenario = c("renewal_nofrailty", "renewal_frailty", "markov", "drift",
               "first_gap"),
  frail_sd = c(0, 0.5, 0.3, 0.3, 0.3),
  stringsAsFactors = FALSE
)

one_rep <- function(scenario, frail_sd, r) {
  set.seed(20261214 + r)
  d <- do.call(rbind, lapply(seq_len(n_subj), sim_subject,
                             scenario = scenario, frail_sd = frail_sd))
  ps <- wc_psh_contrast_test(d, B = B)$results
  go <- gap_order_test(d, B = B)$results
  sa <- gap_serial_association(d, lags = 1:3, B = B)$results
  dr <- gap_drift_test(d, B = B)$results
  c(
    wc_psh_integrated = ps$p.value[1],
    wc_psh_supremum = ps$p.value[2],
    wc_psh_jackknife_t = ps$p.value_jackknife_t[1],
    order_first_vs_rest = go$p.value[1],
    episode_trend = go$p.value[2],
    serial_lag1 = sa$p.value[1],
    serial_lag2 = sa$p.value[2],
    serial_lag3 = sa$p.value[3],
    serial_decay = sa$p.value[4],
    elapsed_drift = dr$p.value[1],
    mean_gaps = nrow(d) / n_subj
  )
}

t0 <- Sys.time()
res <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(k) {
  sc <- scenarios[k, ]
  p <- sim_lapply(seq_len(nrep), function(r) {
    one_rep(sc$scenario, sc$frail_sd, r)
  }, cores = cores, label = sprintf("%s frail_sd=%s", sc$scenario, sc$frail_sd),
  checkpoint = file.path("data-raw", "diagnostics-validation", "checkpoints",
                         sprintf("%s-%s-n%d-reps%d-B%d.rds", sc$scenario,
                                 sc$frail_sd, n_subj, nrep, B)))
  p <- do.call(rbind, sim_ok(p))
  tests <- setdiff(colnames(p), "mean_gaps")
  rej <- colMeans(p[, tests] < alpha, na.rm = TRUE)
  data.frame(
    scenario = sc$scenario,
    frail_sd = sc$frail_sd,
    test = tests,
    reject = rej,
    mc_se = sqrt(rej * (1 - rej) / nrep),
    n_na = colSums(is.na(p[, tests])),
    mean_gaps = mean(p[, "mean_gaps"]),
    nrep = nrep, n = n_subj, B = B,
    row.names = NULL
  )
}))
print(Sys.time() - t0)
print(res, digits = 3)

# The default smoke run keeps its original file name; other settings are
# written to results-n<n>-reps<nrep>.csv so HPC runs do not overwrite it.
out <- file.path("data-raw", "diagnostics-validation",
                 if (nrep == 200L && n_subj == 20L) "results-smoke.csv" else
                   sprintf("results-n%d-reps%d.csv", n_subj, nrep))
utils::write.csv(res, out, row.names = FALSE)
