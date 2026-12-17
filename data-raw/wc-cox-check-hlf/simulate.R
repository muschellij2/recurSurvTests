# Replication of the simulations in Huang, Luo and Follmann (2011),
# "A model checking method for the proportional hazards model with recurrent
# gap time data", Biostatistics 12:535-547, Tables 1 and 2.
#
# Design (their Section 4):
#   A_i ~ N(0, rho), B_ij ~ N(0, 1 - rho), T0_ij = -log{1 - Phi(A_i + B_ij)}
#   (unit exponential, within-subject correlation through A_i), transformed to
#   the marginal hazard of each model. C_i ~ U(0, tau_c), with tau_c chosen so
#   that about 25% of subjects have no completed gap. n = 50, 100;
#   rho = 0, 0.25, 0.5, 0.75; 1,000 data sets per cell; 5% level.
#
# Table 1 (functional form; fitted model lambda0(t) exp(beta Z)):
#   proposed = wc_cox_check(type = "functional_form"); LWY = the same check on
#   first gaps only (one gap per subject, which is Lin, Wei and Ying 1993).
#   Also reported, not in the paper: link-function and global checks, the
#   standardized versions of the functional-form, link and global checks
#   (Choi, Bae, Yan and Kang 2024), and a logit-link alternative (model t1g,
#   after the link alternatives of Hammuda 2018).
# Table 2 (proportional hazards):
#   proposed = wc_ph_test(method = "score_process"); LWY = the same on first
#   gaps. Also reported: weighted Schoenfeld (g = KM) and naive cox.zph on the
#   unweighted all-gap fit.
#
# Per-cell results are saved to checkpoints/ (gitignored); a rerun resumes.
# Run from the package root:
#   Rscript data-raw/wc-cox-check-hlf/simulate.R [reps] [B] [cores]
suppressPackageStartupMessages({
  pkgload::load_all(".", quiet = TRUE)
  library(survival)
  library(parallel)
})
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 1000L
B <- if (length(args) >= 2) as.integer(args[2]) else 1000L
cores <- if (length(args) >= 3) as.integer(args[3]) else max(1L, detectCores() - 2L)
out_dir <- "data-raw/wc-cox-check-hlf"
RNGkind("L'Ecuyer-CMRG")
set.seed(20261217)

## ---------------------------------------------------------------------------
## Models: Z generator and inverse cumulative hazard T = Lambda^{-1}(T0 | Z)
## ---------------------------------------------------------------------------
unifz <- function(n) runif(n, 0, 10)
weib2 <- function(g) function(t0, z) sqrt(t0 / exp(g(z)))
models <- list(
  t1a = list(table = 1, label = "2t exp(0.3Z)", rz = unifz,
             inv = weib2(function(z) 0.3 * z)),
  t1b = list(table = 1, label = "2t exp(0.3Z - 0.05Z^2)", rz = unifz,
             inv = weib2(function(z) 0.3 * z - 0.05 * z^2)),
  t1c = list(table = 1, label = "2t exp[1.5 I(Z > 3)]", rz = unifz,
             inv = weib2(function(z) 1.5 * (z > 3))),
  t1d = list(table = 1, label = "2t exp[0.3 exp(Z)]",
             rz = function(n) log(runif(n, 0, 10)),
             inv = weib2(function(z) 0.3 * exp(z))),
  t1e = list(table = 1, label = "2t exp[0.3 sqrt(Z)]",
             rz = function(n) runif(n, 0, 10)^2,
             inv = weib2(function(z) 0.3 * sqrt(z))),
  t1f = list(table = 1, label = "2t exp[0.5 log(Z)]",
             rz = function(n) exp(runif(n, 0, 5)),
             inv = weib2(function(z) 0.5 * log(z))),
  t1g = list(table = 1, label = "2t expit(0.6Z - 3) [extra]", rz = unifz,
             inv = weib2(function(z) plogis(0.6 * z - 3, log.p = TRUE))),
  t2a = list(table = 2, label = "2t exp(0.3Z)", rz = unifz,
             inv = weib2(function(z) 0.3 * z)),
  t2b = list(table = 2, label = "exp[Z{0.8 + 0.3 log(t)}]", rz = unifz,
             inv = function(t0, z) {
               a <- 0.3 * z + 1
               (t0 * a / exp(0.8 * z))^(1 / a)
             }),
  t2c = list(table = 2, label = "exp{Z I(t > 0.5)}",
             rz = function(n) rbinom(n, 1, 0.5),
             inv = function(t0, z) {
               ifelse(t0 <= 0.5, t0, 0.5 + (t0 - 0.5) / exp(z))
             })
)

## tau_c so that P(T_1 > C) = E[min(T_1, tau)] / tau = 0.25 (marginal T_1
## does not depend on rho)
calibrate_tau <- function(m, nsim = 2e5) {
  t1 <- m$inv(rexp(nsim), m$rz(nsim))
  f <- function(tau) mean(pmin(t1, tau)) / tau - 0.25
  uniroot(f, c(1e-6, 1e6), tol = 1e-10)$root
}
taus <- vapply(models, calibrate_tau, numeric(1))

gen_data <- function(m, tau, n, rho) {
  z <- m$rz(n)
  cc <- runif(n, 0, tau)
  a <- rnorm(n, 0, sqrt(rho))
  out <- vector("list", n)
  for (i in seq_len(n)) {
    gaps <- numeric(0)
    tot <- 0
    repeat {
      t0 <- -log1p(-pnorm(a[i] + rnorm(50, 0, sqrt(1 - rho))))
      g <- m$inv(t0, rep(z[i], 50))
      cs <- tot + cumsum(g)
      hit <- which(cs > cc[i])
      if (length(hit)) {
        k <- hit[1]
        gaps <- c(gaps, g[seq_len(k - 1L)])
        break
      }
      gaps <- c(gaps, g)
      tot <- cs[50]
    }
    last <- cc[i] - sum(gaps)
    out[[i]] <- data.frame(
      id = i, gap = c(gaps, last),
      status = c(rep(1L, length(gaps)), 0L), z = z[i]
    )
  }
  do.call(rbind, out)
}

## First-gap data: one used gap per subject (a dummy terminal censored gap is
## appended after an event so the data pass validation; it is never used)
first_gap <- function(d) {
  f <- d[!duplicated(d$id), ]
  ev <- f[f$status == 1L, ]
  ev$gap <- 1
  ev$status <- 0L
  f <- rbind(f, ev)
  f[order(f$id, -f$status), ]
}

one_rep <- function(m, tau, n, rho) {
  d <- gen_data(m, tau, n, rho)
  mbar <- nrow(d) / n
  fit <- wc_coxph(~ z, d)
  fit1 <- wc_coxph(~ z, first_gap(d))
  if (m$table == 1) {
    c(
      mbar = mbar,
      p_prop = wc_cox_check(fit, B = B)$table$p.value,
      p_lwy = wc_cox_check(fit1, B = B)$table$p.value,
      p_link = wc_cox_check(fit, type = "link", B = B)$table$p.value,
      p_global = wc_cox_check(fit, type = "global", B = B)$table$p.value,
      p_prop_std = wc_cox_check(fit, B = B, standardize = TRUE)$table$p.value,
      p_link_std = wc_cox_check(fit, type = "link", B = B,
                                standardize = TRUE)$table$p.value,
      p_global_std = wc_cox_check(fit, type = "global", B = B,
                                  standardize = TRUE)$table$p.value,
      p_schoen = NA_real_, p_zph = NA_real_
    )
  } else {
    zph <- tryCatch(
      cox.zph(coxph(Surv(gap, status) ~ z, data = d), transform = "km")$table[1, "p"],
      error = function(e) NA_real_
    )
    c(
      mbar = mbar,
      p_prop = wc_ph_test(fit, B = B)$table$p.value[1],
      p_lwy = wc_ph_test(fit1, B = B)$table$p.value[1],
      p_link = NA_real_, p_global = NA_real_,
      p_prop_std = NA_real_, p_link_std = NA_real_, p_global_std = NA_real_,
      p_schoen = wc_ph_test(fit, method = "schoenfeld")$table$p.value[1],
      p_zph = zph
    )
  }
}

grid <- expand.grid(
  model = names(models), n = c(50L, 100L), rho = c(0, 0.25, 0.5, 0.75),
  stringsAsFactors = FALSE
)
cat(sprintf("reps = %d, B = %d, cores = %d, cells = %d\n",
            reps, B, cores, nrow(grid)))
print(round(taus, 4))

t_start <- Sys.time()
ck_dir <- file.path(out_dir, "checkpoints")
dir.create(ck_dir, showWarnings = FALSE)
raw <- vector("list", nrow(grid))
for (g in seq_len(nrow(grid))) {
  ck <- file.path(ck_dir, sprintf("cell-%03d-%d-%d.rds", g, reps, B))
  if (file.exists(ck)) {
    raw[[g]] <- readRDS(ck)
    next
  }
  m <- models[[grid$model[g]]]
  res <- mclapply(seq_len(reps), function(r) {
    tryCatch(one_rep(m, taus[[grid$model[g]]], grid$n[g], grid$rho[g]),
             error = function(e) NULL)
  }, mc.cores = cores, mc.set.seed = TRUE)
  nfail <- sum(vapply(res, is.null, logical(1)))
  mat <- do.call(rbind, res[!vapply(res, is.null, logical(1))])
  raw[[g]] <- cbind(grid[rep(g, nrow(mat)), ], as.data.frame(mat),
                    row.names = NULL)
  saveRDS(raw[[g]], ck) # per-cell checkpoint: rerun resumes and can be peeked
  cat(sprintf("[%s] cell %d/%d %s n=%d rho=%.2f: %d ok, %d failed\n",
              format(Sys.time(), "%H:%M:%S"), g, nrow(grid), grid$model[g],
              grid$n[g], grid$rho[g], nrow(mat), nfail))
}
raw <- do.call(rbind, raw)
saveRDS(raw, file.path(out_dir, sprintf("results-%d-%d-raw.rds", reps, B)))

pcols <- grep("^p_", names(raw), value = TRUE)
summ <- do.call(rbind, lapply(split(raw, list(raw$model, raw$n, raw$rho),
                                    drop = TRUE), function(s) {
  rej <- vapply(pcols, function(p) mean(s[[p]] <= 0.05, na.rm = TRUE),
                numeric(1))
  nok <- vapply(pcols, function(p) sum(!is.na(s[[p]])), numeric(1))
  data.frame(
    model = s$model[1], table = models[[s$model[1]]]$table,
    label = models[[s$model[1]]]$label, n = s$n[1], rho = s$rho[1],
    reps = nrow(s), mbar = mean(s$mbar),
    t(setNames(rej, sub("^p_", "rej_", pcols))),
    t(setNames(sqrt(rej * (1 - rej) / nok), sub("^p_", "se_", pcols))),
    check.names = FALSE
  )
}))
summ <- summ[order(summ$model, summ$n, summ$rho), ]
rownames(summ) <- NULL
write.csv(summ, file.path(out_dir, sprintf("results-%d-%d-summary.csv", reps, B)),
          row.names = FALSE)
cat(sprintf("Done in %.1f min\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
