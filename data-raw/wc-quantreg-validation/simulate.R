# Bias and bootstrap coverage of wc_quantreg() under frailty with informative
# cluster size, against unweighted Peng-Huang regression on all gaps.
# Truth: log quantiles of each group's Wang-Chang curve in a large reference
# population drawn from the same generator (same windows), since the WC
# estimand depends on the observation window.
# Run from the package root: Rscript data-raw/wc-quantreg-validation/simulate.R
suppressMessages({pkgload::load_all(".", quiet = TRUE); library(quantreg)})
reps <- as.integer(Sys.getenv("REPS", "200"))
B <- as.integer(Sys.getenv("BOOT", "200"))
cores <- as.integer(Sys.getenv("CORES", 6))
taus <- c(0.25, 0.5, 0.75)
source("data-raw/sim-progress.R")
sim_header("wc-quantreg-validation", list(reps = reps, B = B, cores = cores))
gen <- function(n, frail_sd = 0.7, beta = 0.5, window = 8) {
  do.call(rbind, lapply(seq_len(n), function(i) {
    x <- i %% 2
    z <- stats::rlnorm(1, 0, frail_sd)
    g <- stats::rexp(400, rate = z * exp(-beta * x))
    k <- sum(cumsum(g) < window) + 1
    g <- g[seq_len(k)]; g[k] <- window - sum(g[-k])
    data.frame(id = i, x = x, gap = g, status = c(rep(1, k - 1), 0))
  }))
}
# WC curve via the 1/m*-weighted product limit on the used gaps (identical to
# wc_surv(); vectorized so the 40,000-subject reference population is cheap).
wc_logq <- function(d) {
  dd <- recurSurvTests:::.validate_gap_data(d, "id", "gap", "status")
  recs <- recurSurvTests:::.subject_records(dd, "id", "gap", "status")
  x <- unlist(lapply(recs, `[[`, "used_gaps"))
  dl <- unlist(lapply(recs, `[[`, "used_status"))
  w <- unlist(lapply(recs, function(r) rep(1 / r$mstar, r$mstar)))
  tt <- sort(unique(x[dl == 1]))
  s <- recurSurvTests:::.wkm_grid(x, dl, w, tt)
  vapply(taus, function(p) log(tt[which(1 - s >= p)[1]]), 0)
}
set.seed(20261215)
pop <- gen(40000)
truth <- rbind(intercept = wc_logq(pop[pop$x == 0, ]),
               x = wc_logq(pop[pop$x == 1, ]) - wc_logq(pop[pop$x == 0, ]))
print(truth)
one <- function(r, n) {
  set.seed(r + 1e4 * n)
  d <- gen(n)
  f <- tryCatch(suppressWarnings(wc_quantreg(~ x, d, taus = taus, B = B)),
                error = function(e) NULL)
  if (is.null(f)) return(NULL)
  u <- tryCatch(coef(crq(survival::Surv(log(gap), status) ~ x, data = d,
                         method = "PengHuang", grid = f$grid), taus)[2, ],
                error = function(e) rep(NA, length(taus)))
  data.frame(rep = r, n = n, tau = taus, wc = f$coefficients[2, ],
             lo = f$conf.low[2, ], hi = f$conf.high[2, ], se = f$std.error[2, ],
             unweighted = unname(u), truth = truth[2, ])
}
res <- do.call(rbind, lapply(c(40, 100), function(n)
  do.call(rbind, sim_ok(sim_lapply(seq_len(reps), one, n = n, cores = cores,
    label = sprintf("n=%d", n),
    checkpoint = sprintf("data-raw/wc-quantreg-validation/checkpoints/n%d-reps%d-B%d.rds",
                         n, reps, B))))))
saveRDS(res, "data-raw/wc-quantreg-validation/results-raw.rds")
summ <- do.call(rbind, lapply(split(res, list(res$n, res$tau)), function(s) data.frame(
  n = s$n[1], tau = s$tau[1], truth = s$truth[1], reps = nrow(s),
  wc_bias = mean(s$wc - s$truth, na.rm = TRUE), wc_sd = sd(s$wc, na.rm = TRUE), mean_boot_se = mean(s$se),
  coverage = mean(s$lo <= s$truth & s$truth <= s$hi),
  unweighted_bias = mean(s$unweighted - s$truth, na.rm = TRUE),
  unweighted_sd = sd(s$unweighted, na.rm = TRUE))))
rownames(summ) <- NULL
write.csv(summ, "data-raw/wc-quantreg-validation/results-summary.csv", row.names = FALSE)
print(summ, digits = 3)
