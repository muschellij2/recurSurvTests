# Size and power of wc_first_gap_test(): all-gap versus first-gap coefficients.
#
# Design: the informative-counts generator of
# data-raw/wc-aft-informative-counts (Choi et al. 2024 Scenario 1 on
# recurrent gaps). Z ~ N(2, 1), eps_ij = A_i + B_ij ~ N(0, 1) with
# corr(A) = rho, and
#   log T_ij = 4 - Z + kappa (j - 1) + eps_ij,
#   C_i = med(T_i1 | Z_i) x exp(eta (Z_i - 2)) x lognormal(mu_c, 1),
# eta = 0.5, so gap counts grow with Z. mu_c gives 20% of subjects with no
# event.
# - kappa = 0: gaps exchangeable, so both fits target the same coefficients.
#   This is the null. The AFT model is true; the Cox model is a misspecified
#   working model, so the Cox cells check that both fits share one projection.
# - kappa in {0.2, 0.4}: later gaps longer; with Z-dependent gap counts the
#   all-gap and first-gap coefficients differ (alternative).
# Tests: model in {coxph, aft} x variance in {jackknife, multiplier}.
#
# Run from the package root:
#   Rscript data-raw/wc-first-gap-test/simulate.R [reps_null] [reps_alt] [B] [cores]
# Pilot timing: WC_FGT_PILOT=1 Rscript data-raw/wc-first-gap-test/simulate.R
suppressPackageStartupMessages({
  pkgload::load_all(".", quiet = TRUE)
  library(parallel)
})
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)

args <- commandArgs(trailingOnly = TRUE)
reps_null <- if (length(args) >= 1) as.integer(args[1]) else 1000L
reps_alt <- if (length(args) >= 2) as.integer(args[2]) else 500L
B <- if (length(args) >= 3) as.integer(args[3]) else 200L
cores <- if (length(args) >= 4) as.integer(args[4]) else 5L
out_dir <- "data-raw/wc-first-gap-test"
RNGkind("L'Ecuyer-CMRG")
set.seed(20261221)
eta <- 0.5

gfun_trend <- function(kappa) function(z, eps, j) exp(4 - z + kappa * (j - 1) + eps)

gen_data <- function(gfun, n, rho, mu_c) {
  z <- rnorm(n, 2, 1)
  cc <- gfun(z, rep(0, n), rep(1L, n)) * exp(eta * (z - 2)) * rlnorm(n, mu_c, 1)
  a <- rnorm(n, 0, sqrt(rho))
  out <- vector("list", n)
  for (i in seq_len(n)) {
    gaps <- numeric(0)
    tot <- 0
    j0 <- 0L
    repeat {
      k <- 20L
      g <- gfun(z[i], a[i] + rnorm(k, 0, sqrt(1 - rho)), j0 + seq_len(k))
      cs <- tot + cumsum(g)
      hit <- which(cs > cc[i])
      if (length(hit)) {
        gaps <- c(gaps, g[seq_len(hit[1] - 1L)])
        break
      }
      gaps <- c(gaps, g)
      tot <- cs[k]
      j0 <- j0 + k
    }
    out[[i]] <- data.frame(
      id = i, gap = c(gaps, cc[i] - sum(gaps)),
      status = c(rep(1L, length(gaps)), 0L), z = z[i]
    )
  }
  do.call(rbind, out)
}

calibrate_mu <- function(gfun, target, nsim = 2e5) {
  z <- rnorm(nsim, 2, 1)
  t1 <- gfun(z, rnorm(nsim), rep(1L, nsim))
  lt <- log(t1) - log(gfun(z, rep(0, nsim), rep(1L, nsim))) - eta * (z - 2)
  f <- function(mu) mean(pnorm(lt, mu, 1)) - target
  uniroot(f, c(-20, 40), tol = 1e-10)$root
}

one_test <- function(d, model, variance) {
  r <- tryCatch(
    suppressWarnings(wc_first_gap_test(~ z, d, model = model,
                                       variance = variance, B = B)),
    error = function(e) NULL)
  if (is.null(r)) return(c(NA_real_, NA_real_, NA_real_))
  c(r$coefficients[1, "difference"], r$p.value, r$p.value.chisq)
}

one_rep <- function(gfun, n, rho, mu_c) {
  d <- gen_data(gfun, n, rho, mu_c)
  cj <- one_test(d, "coxph", "jackknife")
  cm <- one_test(d, "coxph", "multiplier")
  aj <- one_test(d, "aft", "jackknife")
  am <- one_test(d, "aft", "multiplier")
  c(mbar = nrow(d) / n,
    noevent = mean(tapply(d$status, d$id, sum) == 0),
    diff_cox = cj[1], diff_aft = aj[1],
    p_cox_jk = cj[2], p_cox_jk_chisq = cj[3], p_cox_mult = cm[2],
    p_aft_jk = aj[2], p_aft_jk_chisq = aj[3], p_aft_mult = am[2])
}

cells <- expand.grid(kappa = c(0, 0.2, 0.4), n = c(50L, 100L, 200L),
                     rho = c(0, 0.5))
cells$null <- cells$kappa == 0
cells$reps <- ifelse(cells$null, reps_null, reps_alt)
cells$mu_c <- vapply(cells$kappa, function(k) calibrate_mu(gfun_trend(k), 0.2),
                     numeric(1))

if (identical(Sys.getenv("WC_FGT_PILOT"), "1")) {
  for (g in seq_len(nrow(cells))) {
    tt <- system.time(r <- one_rep(gfun_trend(cells$kappa[g]), cells$n[g],
                                   cells$rho[g], cells$mu_c[g]))
    cat(sprintf("kappa=%.1f n=%d rho=%.1f: %.1fs mbar=%.1f p_cox_jk=%.3f p_aft_jk=%.3f\n",
                cells$kappa[g], cells$n[g], cells$rho[g], tt[["elapsed"]],
                r[["mbar"]], r[["p_cox_jk"]], r[["p_aft_jk"]]))
  }
  quit(save = "no")
}

cat(sprintf("reps = %d/%d, B = %d, cores = %d, cells = %d\n",
            reps_null, reps_alt, B, cores, nrow(cells)))
print(cells)

t_start <- Sys.time()
ck_dir <- file.path(out_dir, "checkpoints")
dir.create(ck_dir, showWarnings = FALSE)
raw <- vector("list", nrow(cells))
for (g in seq_len(nrow(cells))) {
  ck <- file.path(ck_dir, sprintf("cell-%03d-%d-%d.rds", g, cells$reps[g], B))
  if (file.exists(ck)) {
    raw[[g]] <- readRDS(ck)
    next
  }
  gfun <- gfun_trend(cells$kappa[g])
  res <- mclapply(seq_len(cells$reps[g]), function(r) {
    tryCatch(one_rep(gfun, cells$n[g], cells$rho[g], cells$mu_c[g]),
             error = function(e) NULL)
  }, mc.cores = cores, mc.set.seed = TRUE)
  nfail <- sum(vapply(res, is.null, logical(1)))
  mat <- do.call(rbind, res[!vapply(res, is.null, logical(1))])
  raw[[g]] <- cbind(cells[rep(g, nrow(mat)), ], as.data.frame(mat),
                    row.names = NULL)
  saveRDS(raw[[g]], ck)
  cat(sprintf("[%s] cell %d/%d kappa=%.1f n=%d rho=%.1f: %d ok, %d failed\n",
              format(Sys.time(), "%H:%M:%S"), g, nrow(cells), cells$kappa[g],
              cells$n[g], cells$rho[g], nrow(mat), nfail))
}
raw <- do.call(rbind, raw)
saveRDS(raw, file.path(out_dir, sprintf("results-%d-%d-%d-raw.rds",
                                        reps_null, reps_alt, B)))

pcols <- grep("^p_", names(raw), value = TRUE)
key <- paste(raw$kappa, raw$n, raw$rho)
summ <- do.call(rbind, lapply(split(raw, key), function(s) {
  rej <- vapply(pcols, function(p) mean(s[[p]] <= 0.05, na.rm = TRUE),
                numeric(1))
  nok <- vapply(pcols, function(p) sum(!is.na(s[[p]])), numeric(1))
  data.frame(
    kappa = s$kappa[1], n = s$n[1], rho = s$rho[1], reps = nrow(s),
    mbar = mean(s$mbar), noevent = mean(s$noevent),
    diff_cox = mean(s$diff_cox, na.rm = TRUE),
    diff_aft = mean(s$diff_aft, na.rm = TRUE),
    t(setNames(rej, sub("^p_", "rej_", pcols))),
    t(setNames(sqrt(rej * (1 - rej) / nok), sub("^p_", "se_", pcols))),
    t(setNames(nrow(s) - nok, sub("^p_", "na_", pcols))),
    check.names = FALSE
  )
}))
summ <- summ[order(summ$kappa, summ$rho, summ$n), ]
rownames(summ) <- NULL
write.csv(summ, file.path(out_dir, sprintf("results-%d-%d-%d-summary.csv",
                                           reps_null, reps_alt, B)),
          row.names = FALSE)
cat(sprintf("Done in %.1f min\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
