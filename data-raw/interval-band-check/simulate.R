# Why the wc_interval_test() simultaneous band under-covers under the
# late-difference alternative of data-raw/other-tests-validation (no frailty):
# where along gap time does the band miss the true Delta(t)?
# Same generator and settings as that script's interval block (tau = 3,
# group B hazard x 2.5 after t0 = 0.5, follow-up U(2, 8)).
# Run from the package root:
#   Rscript data-raw/interval-band-check/simulate.R [reps] [B] [cores]
suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)
args <- commandArgs(TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 500L
B <- if (length(args) >= 2) as.integer(args[2]) else 199L
cores <- if (length(args) >= 3) as.integer(args[3]) else 5L
RNGkind("L'Ecuyer-CMRG"); set.seed(20261222L)
int_tau <- 3; int_r <- 2.5; int_t0 <- 0.5

gen <- function(n, theta, alt) {
  grp <- rep(c("A", "B"), each = n)
  r <- ifelse(grp == "B" & alt, int_r, 1)
  u <- if (theta > 0) stats::rgamma(2 * n, 1 / theta, 1 / theta) else rep(1, 2 * n)
  cc <- stats::runif(2 * n, 2, 8)
  do.call(rbind, lapply(seq_len(2 * n), function(i) {
    gaps <- numeric(0); tot <- 0
    repeat {
      h <- stats::rexp(1) / u[i]
      g <- if (h < int_t0) h else int_t0 + (h - int_t0) / r[i]
      if (tot + g > cc[i]) break
      gaps <- c(gaps, g); tot <- tot + g
    }
    m <- length(gaps)
    data.frame(id = i, episode = seq_len(m + 1L), gap = c(gaps, cc[i] - tot),
               status = c(rep(1L, m), 0L), grp = grp[i])
  }))
}
msurv <- function(t, theta, r = 1) {
  L <- pmin(t, int_t0) + r * pmax(t - int_t0, 0)
  if (theta > 0) (1 + theta * L)^(-1 / theta) else exp(-L)
}
one_rep <- function(n, theta, inf) {
  d <- gen(n, theta, TRUE)
  f <- tryCatch(suppressWarnings(wc_interval_test(d, "grp", episode = "episode",
    tau = int_tau, inference = inf, B = B)), error = function(e) NULL)
  if (is.null(f)) return(NULL)
  b <- f$band; cu <- f$curves
  truth <- msurv(b$time, theta, int_r) - msurv(b$time, theta)
  ok <- !is.na(b$lower)
  miss <- ok & (truth < b$lower | truth > b$upper)
  data.frame(n = n, theta = theta, inf = inf, covered = !any(miss),
             n_miss = sum(miss),
             first_miss_t = if (any(miss)) min(b$time[miss]) else NA_real_,
             s1_hat_at_miss = if (any(miss)) cu$surv1[match(min(b$time[miss]), cu$time)] else NA_real_,
             s1_true_at_miss = if (any(miss)) msurv(min(b$time[miss]), theta, int_r) else NA_real_,
             miss_above = if (any(miss)) truth[miss][1] > b$upper[miss][1] else NA,
             covered_t2 = !any(miss & b$time <= 2),
             covered_s1_05 = !any(miss & msurv(b$time, theta, int_r) >= 0.05))
}
grid <- expand.grid(n = c(20L, 50L, 100L), theta = c(0, 0.5),
                    inf = c("asymptotic", "permutation"), stringsAsFactors = FALSE)
res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(k) {
  g <- grid[k, ]
  out <- do.call(rbind, parallel::mclapply(seq_len(reps), function(i)
    one_rep(g$n, g$theta, g$inf), mc.cores = cores, mc.set.seed = TRUE))
  cat(sprintf("[%s] n=%d theta=%.1f %s: coverage %.3f\n", format(Sys.time(), "%H:%M:%S"),
              g$n, g$theta, g$inf, mean(out$covered)))
  out
}))
out_dir <- "data-raw/interval-band-check"
saveRDS(res, file.path(out_dir, sprintf("results-%d-%d-raw.rds", reps, B)))
summ <- do.call(rbind, lapply(split(res, list(res$inf, res$theta, res$n), drop = TRUE), function(s) {
  m <- s[!s$covered, ]
  data.frame(inf = s$inf[1], n = s$n[1], theta = s$theta[1], reps = nrow(s),
             cover_all = mean(s$covered), cover_t_le_2 = mean(s$covered_t2),
             cover_where_S1_ge_0.05 = mean(s$covered_s1_05),
             med_first_miss_t = median(m$first_miss_t),
             med_S1_true_at_miss = median(m$s1_true_at_miss),
             share_miss_S1hat_zero = mean(m$s1_hat_at_miss == 0),
             share_miss_truth_above = mean(m$miss_above))
}))
summ <- summ[order(summ$inf, summ$theta, summ$n), ]
write.csv(summ, file.path(out_dir, sprintf("results-%d-%d-summary.csv", reps, B)), row.names = FALSE)
print(summ, row.names = FALSE, digits = 3)
