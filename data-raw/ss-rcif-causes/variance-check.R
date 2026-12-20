# Why is ss_rcif_equal_causes_test() oversized (6.8-9.1% at the 5% level in
# results-1000-499-summary.csv, equal-cause null)? Compare, on the same data,
# the Monte Carlo SD of the integrated contrast q with (a) the subject
# bootstrap SE the test uses and (b) a delete-one-subject jackknife SE, and
# the rejection rates of the bootstrap Wald test (as shipped) and of a
# jackknife Wald test referred to t(n - 1).
#
# Data: gen_data() from simulate.R (same design). Cells: equal-cause null at
# n in {50, 100, 200} x tau in {Inf, 15}; crossing (b1 = 1.5) at n = 100 and
# tau in {Inf, 15}. With tau = Inf the contrast is F_A - F_B at the last event
# time, where crossing curves nearly meet, so crossing is close to a null
# there; tau = 15 is near the 70th gap percentile, where the curves differ.
#
# Usage: Rscript data-raw/ss-rcif-causes/variance-check.R [reps] [B] [cores]
suppressMessages(pkgload::load_all(".", quiet = TRUE))
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 400L
B <- if (length(args) >= 2) as.integer(args[2]) else 199L
cores <- if (length(args) >= 3) as.integer(args[3]) else 5L
seed <- 20261225L
out_dir <- file.path("data-raw", "ss-rcif-causes")
src <- readLines(file.path(out_dir, "simulate.R"))
eval(parse(text = src[grep("^gen_data <- function", src):
                        (grep("^step_at <- function", src) - 1)]))

cells <- rbind(
  expand.grid(scenario = "equal", b1 = 0, n = c(50L, 100L, 200L),
              tau = c(Inf, 15), stringsAsFactors = FALSE),
  expand.grid(scenario = "crossing", b1 = 1.5, n = 100L, tau = c(Inf, 15),
              stringsAsFactors = FALSE))

# Contrast with a fixed cause order (A minus B), Helmert-scaled as in the test.
qfun <- function(d, tau) {
  f <- ss_rcif(d, episode = "episode", tau = tau)
  v <- .integrated_rcif_contrast(f)
  names(v) <- as.character(f$causes)
  (v[["A"]] - v[["B"]]) / sqrt(2)
}

one_rep <- function(r, k) {
  g <- cells[k, ]
  set.seed(seed + 1e6 * k + r)
  d <- gen_data(list(n = g$n, b0 = 0, b1 = g$b1))
  q <- qfun(d, g$tau)
  tst <- ss_rcif_equal_causes_test(d, episode = "episode", B = B, tau = g$tau,
                                   seed = seed + r)
  cv <- tst$cov_v
  se_boot <- sqrt((cv[1, 1] + cv[2, 2] - 2 * cv[1, 2]) / 2)
  ids <- unique(d$id)
  n <- length(ids)
  qj <- vapply(ids, function(i) qfun(d[d$id != i, ], g$tau), numeric(1))
  se_jk <- sqrt((n - 1) / n * sum((qj - mean(qj))^2))
  data.frame(k = k, rep = r, q = q, se_boot = se_boot, se_jk = se_jk,
             p_boot = tst$p.value.bootstrap.wald, p_chisq = tst$p.value.chisq,
             p_jk_t = 2 * stats::pt(-abs(q / se_jk), df = n - 1))
}

t0 <- Sys.time()
res <- do.call(rbind, lapply(seq_len(nrow(cells)), function(k) {
  z <- do.call(rbind, parallel::mclapply(seq_len(reps), one_rep, k = k,
                                         mc.cores = cores))
  message(sprintf("cell %d/%d done (%.1f min)", k, nrow(cells),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  z
}))
tag <- sprintf("variance-check-%d-%d", reps, B)
saveRDS(res, file.path(out_dir, paste0(tag, "-raw.rds")))

rr <- function(p) 100 * mean(p[is.finite(p)] < 0.05)
summ <- do.call(rbind, lapply(split(res, res$k), function(z) {
  g <- cells[z$k[1], ]
  data.frame(scenario = g$scenario, n = g$n, tau = g$tau, reps = nrow(z),
             sd_q = stats::sd(z$q), mean_se_boot = mean(z$se_boot),
             mean_se_jk = mean(z$se_jk),
             ratio_boot = stats::sd(z$q) / mean(z$se_boot),
             ratio_jk = stats::sd(z$q) / mean(z$se_jk),
             rej_boot = rr(z$p_boot), rej_chisq = rr(z$p_chisq),
             rej_jk_t = rr(z$p_jk_t))
}))
utils::write.csv(summ, file.path(out_dir, paste0(tag, "-summary.csv")),
                 row.names = FALSE)
print(summ, digits = 3, row.names = FALSE)
message(sprintf("Done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
