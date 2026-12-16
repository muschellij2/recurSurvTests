# Size and power of the Wang-Chang comparison tests in R/wc_compare.R.
# Never run during checks.  Smoke test (local, about 200 reps per cell):
#   RUN_WC_COMPARE_VALIDATION=true WC_COMPARE_N_SIM=200 WC_COMPARE_B=199 \
#     WC_COMPARE_CORES=12 Rscript data-raw/wc-compare-validation/simulate.R
#
# Generator: PSG-shaped burst/recovery gaps with lognormal frailty (SD 0.55),
# 360-480 minute windows, 30-second epochs (gen.R, copied from
# data-raw/exploratory/small-sample/gen.R with a tail-only option).
#
# Cells
#   null_7v21, null_30v90       identical arms
#   null_7v21_windows           identical process, arm A windows 360-420 min,
#                               arm B 440-500 min (non-exchangeable censoring;
#                               no drift, so the WC estimand is unchanged)
#   prop_7v21, prop_30v90       arm B gap scale x 1.25 (all gaps)
#   tail_7v21, tail_30v90       arm B gaps above the baseline WC 75th
#                               percentile stretched by 1.6 (tail only)
#   bf_7v21, bf_7v21_reversed   Behrens-Fisher nulls as in
#                               data-raw/wc-logrank-k-diagnostics tasks 5-6:
#                               frailty SD 0.3 vs 0.9, within-subject SD set
#                               so the marginal log-gap variance matches, no
#                               burst state; _reversed puts the large spread
#                               in the 7-subject arm
#   bf_28v84_reversed           the reversed design with 4x the subjects
#
# HPC: data-raw/wc-compare-validation/simulation.sbatch runs one cell per
# array task (WC_COMPARE_CELLS) and writes results/<cell>.rds.
if (Sys.getenv("RUN_WC_COMPARE_VALIDATION") != "true") {
  message("Set RUN_WC_COMPARE_VALIDATION=true to run.")
} else {
  devtools::load_all(".", quiet = TRUE)
  source("data-raw/wc-compare-validation/gen.R")
  source("data-raw/sim-progress.R")
  n_sim <- as.integer(Sys.getenv("WC_COMPARE_N_SIM", "200"))
  B <- as.integer(Sys.getenv("WC_COMPARE_B", "199"))
  cores <- as.integer(Sys.getenv("WC_COMPARE_CORES", "1"))
  seed <- as.integer(Sys.getenv("WC_COMPARE_SEED", "20261214"))
  out_dir <- "data-raw/wc-compare-validation/results"
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  # Baseline WC quantiles from one large null sample.
  set.seed(seed)
  big <- simulate(n = c(A = 600))
  wc_big <- wc_surv(big, episode = "episode")
  q75 <- wc_big$time[which(wc_big$surv <= 0.25)[1]]
  tau <- wc_big$time[which(wc_big$surv <= 0.10)[1]]
  message("baseline WC 75th percentile = ", q75, "; tau (90th) = ", tau)

  cells <- list(
    null_7v21 = list(n = c(A = 7, B = 21)),
    null_30v90 = list(n = c(A = 30, B = 90)),
    null_7v21_windows = list(n = c(A = 7, B = 21),
                             win = list(A = c(360, 420), B = c(440, 500))),
    prop_7v21 = list(n = c(A = 7, B = 21), mult = c(A = 1, B = 1.25)),
    prop_30v90 = list(n = c(A = 30, B = 90), mult = c(A = 1, B = 1.25)),
    tail_7v21 = list(n = c(A = 7, B = 21), tail = c(A = 1, B = 1.6)),
    tail_30v90 = list(n = c(A = 30, B = 90), tail = c(A = 1, B = 1.6)),
    bf_7v21 = list(n = c(A = 7, B = 21), frail = c(A = 0.3, B = 0.9),
                   within = c(A = sqrt(0.9^2 + 0.4^2 - 0.3^2), B = 0.4),
                   renewal = TRUE),
    bf_7v21_reversed = list(n = c(A = 7, B = 21), frail = c(A = 0.9, B = 0.3),
                            within = c(A = 0.4, B = sqrt(0.9^2 + 0.4^2 - 0.3^2)),
                            renewal = TRUE),
    bf_28v84_reversed = list(n = c(A = 28, B = 84), frail = c(A = 0.9, B = 0.3),
                             within = c(A = 0.4, B = sqrt(0.9^2 + 0.4^2 - 0.3^2)),
                             renewal = TRUE)
  )
  only <- Sys.getenv("WC_COMPARE_CELLS", "")
  if (nzchar(only)) cells <- cells[strsplit(only, ",")[[1]]]
  tag <- if (nzchar(only)) gsub(",", "+", only) else "smoke"

  safe_p <- function(expr) {
    tryCatch(suppressWarnings(expr$p.value), error = function(e) NA_real_)
  }

  one_rep <- function(cell, r) {
    set.seed(seed + 1000L * match(cell, names(cells)) + r)
    cf <- cells[[cell]]
    d <- simulate(n = cf$n, mult = cf$mult, win = cf$win, tail = cf$tail,
                  frail = cf$frail, within = cf$within,
                  renewal = isTRUE(cf$renewal), tail_q = q75)
    a <- function(...) list(data = d, group = "arm", episode = "episode", ...)
    pv <- c(
      lh_hc0 = safe_p(wc_logrank(d, "arm", episode = "episode",
                                 inference = "asymptotic")),
      lh_jk = safe_p(wc_logrank(d, "arm", episode = "episode",
                                inference = "jackknife_df")),
      lh_perm = safe_p(wc_logrank(d, "arm", episode = "episode",
                                  inference = "permutation", B = B)),
      fh00_jk = safe_p(do.call(wc_fh_test, a(inference = "jackknife_df"))),
      fh00_perm = safe_p(do.call(wc_fh_test, a(B = B))),
      fh01_hc0 = safe_p(do.call(wc_fh_test, a(gamma = 1, inference = "asymptotic"))),
      fh01_perm = safe_p(do.call(wc_fh_test, a(gamma = 1, B = B))),
      maxcombo_mvn = safe_p(do.call(wc_maxcombo_test, a(inference = "asymptotic"))),
      maxcombo_jk = safe_p(do.call(wc_maxcombo_test, a(inference = "jackknife_df"))),
      maxcombo_perm = safe_p(do.call(wc_maxcombo_test, a(B = B))),
      rmst_z = safe_p(do.call(wc_rmst_test, a(tau = tau, inference = "asymptotic"))),
      rmst_jk = safe_p(do.call(wc_rmst_test, a(tau = tau, inference = "jackknife_df"))),
      rmst_perm = safe_p(do.call(wc_rmst_test, a(tau = tau, B = B))),
      ks_mult = safe_p(do.call(wc_curve_test, a(statistic = "ks", tau = tau,
                                                inference = "asymptotic", B = B))),
      ks_perm = safe_p(do.call(wc_curve_test, a(statistic = "ks", tau = tau, B = B))),
      l2_ws = safe_p(do.call(wc_curve_test, a(statistic = "l2", tau = tau,
                                              inference = "asymptotic"))),
      l2_perm = safe_p(do.call(wc_curve_test, a(statistic = "l2", tau = tau, B = B))),
      cvm_perm = safe_p(do.call(wc_curve_test, a(statistic = "cvm", tau = tau, B = B))),
      pf_perm = safe_p(do.call(wc_curve_test, a(statistic = "integrated",
                                                tau = tau, B = B)))
    )
    data.frame(cell = cell, rep = r, method = names(pv), p = unname(pv))
  }

  jobs <- expand.grid(cell = names(cells), r = seq_len(n_sim),
                      stringsAsFactors = FALSE)
  sim_header("wc-compare-validation", list(cells = tag, n_sim = n_sim, B = B,
                                            cores = cores, seed = seed))
  t0 <- Sys.time()
  res <- sim_lapply(seq_len(nrow(jobs)), function(j) {
    one_rep(jobs$cell[j], jobs$r[j])
  }, cores = cores, label = tag,
  checkpoint = file.path(out_dir, "checkpoints", paste0(tag, ".rds")))
  res <- do.call(rbind, sim_ok(res))
  message("elapsed: ", format(Sys.time() - t0))
  saveRDS(list(res = res, q75 = q75, tau = tau, B = B, n_sim = n_sim),
          file.path(out_dir, paste0(tag, ".rds")))

  summ <- do.call(rbind, lapply(split(res, list(res$cell, res$method), drop = TRUE),
                                function(z) {
    ok <- is.finite(z$p)
    rr <- mean(z$p[ok] < 0.05)
    data.frame(cell = z$cell[1], method = z$method[1], reps = sum(ok),
               reject_pct = 100 * rr,
               mcse_pct = 100 * sqrt(rr * (1 - rr) / max(1, sum(ok))))
  }))
  summ <- summ[order(summ$cell, summ$method), ]
  utils::write.csv(summ, file.path(out_dir, paste0(tag, "-summary.csv")), row.names = FALSE)
  wide <- stats::reshape(summ[, c("cell", "method", "reject_pct")],
                         idvar = "method", timevar = "cell", direction = "wide")
  names(wide) <- sub("reject_pct\\.", "", names(wide))
  print(wide, row.names = FALSE, digits = 3)
}
