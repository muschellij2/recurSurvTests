# Proportional-hazards checks with two covariates, only one of which violates
# PH: the design of Lee, Ning and Shen (2019, Lifetime Data Analysis 25:79-96,
# Section 4.2), moved to recurrent gap times with the within-subject
# correlation of Huang, Luo and Follmann (2011).
#
# Design:
#   Z1 ~ U(0, 1), Z2 ~ Bernoulli(0.5), subject-level.
#   A_i ~ N(0, rho), B_ij ~ N(0, 1 - rho), E_ij = -log{1 - Phi(A_i + B_ij)}
#   (unit exponential), T_ij = Lambda^{-1}(E_ij | Z).
#   null  lambda(t | Z) = 2t exp(Z1 - Z2)
#   (a)   lambda(t | Z) = exp[{1 + 2 log(t)} Z1 - Z2]  (Z1 violates PH)
#   (b)   lambda(t | Z) = exp{Z1 - I(t > 0.7) Z2}       (Z2 violates PH)
#   C_i ~ U(0, tau_c), with tau_c chosen so that 30% of subjects have no
#   event (Lee et al. used 30% and 45% censoring). n = 100, 200;
#   rho = 0, 0.5; 1,000 data sets per cell.
# Tests (5% level), per covariate and global:
#   score     wc_ph_test(method = "score_process") (global = max over
#             covariates of the standardized suprema)
#   schoen    wc_ph_test(method = "schoenfeld")
#   zph       cox.zph on the unweighted all-gap Cox fit (no clustering)
#   first     wc_ph_test(score_process) on first gaps only
#
# Run from the package root:
#   Rscript data-raw/wc-ph-two-covariate/simulate.R [reps] [B] [cores]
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
out_dir <- "data-raw/wc-ph-two-covariate"
RNGkind("L'Ecuyer-CMRG")
set.seed(20261219)

models <- list(
  null = function(e, z1, z2) sqrt(e / exp(z1 - z2)),
  a = function(e, z1, z2) {
    k <- 2 * z1 + 1
    (e * k / exp(z1 - z2))^(1 / k)
  },
  b = function(e, z1, z2) {
    ep <- e / exp(z1)
    ifelse(ep <= 0.7, ep, 0.7 + (ep - 0.7) * exp(z2))
  }
)

calibrate_tau <- function(inv, target = 0.3, nsim = 2e5) {
  t1 <- inv(rexp(nsim), runif(nsim), rbinom(nsim, 1, 0.5))
  f <- function(tau) mean(pmin(t1, tau)) / tau - target
  uniroot(f, c(1e-6, 1e6), tol = 1e-10)$root
}
taus <- vapply(models, calibrate_tau, numeric(1))

gen_data <- function(inv, tau, n, rho) {
  z1 <- runif(n)
  z2 <- rbinom(n, 1, 0.5)
  cc <- runif(n, 0, tau)
  a <- rnorm(n, 0, sqrt(rho))
  out <- vector("list", n)
  for (i in seq_len(n)) {
    gaps <- numeric(0)
    tot <- 0
    repeat {
      e <- -log1p(-pnorm(a[i] + rnorm(30, 0, sqrt(1 - rho))))
      g <- inv(e, z1[i], z2[i])
      cs <- tot + cumsum(g)
      hit <- which(cs > cc[i])
      if (length(hit)) {
        gaps <- c(gaps, g[seq_len(hit[1] - 1L)])
        break
      }
      gaps <- c(gaps, g)
      tot <- cs[30]
    }
    out[[i]] <- data.frame(
      id = i, gap = c(gaps, cc[i] - sum(gaps)),
      status = c(rep(1L, length(gaps)), 0L), z1 = z1[i], z2 = z2[i]
    )
  }
  do.call(rbind, out)
}

first_gap <- function(d) {
  f <- d[!duplicated(d$id), ]
  ev <- f[f$status == 1L, ]
  ev$gap <- 1
  ev$status <- 0L
  f <- rbind(f, ev)
  f[order(f$id, -f$status), ]
}

one_rep <- function(inv, tau, n, rho) {
  d <- gen_data(inv, tau, n, rho)
  fit <- wc_coxph(~ z1 + z2, d)
  sc <- wc_ph_test(fit, B = B)$table$p.value
  sh <- wc_ph_test(fit, method = "schoenfeld")$table$p.value
  zp <- tryCatch(
    cox.zph(coxph(Surv(gap, status) ~ z1 + z2, data = d),
            transform = "km")$table[, "p"],
    error = function(e) rep(NA_real_, 3)
  )
  f1 <- wc_ph_test(wc_coxph(~ z1 + z2, first_gap(d)), B = B)$table$p.value
  c(
    mbar = nrow(d) / n,
    p_score_z1 = sc[1], p_score_z2 = sc[2], p_score_gl = sc[3],
    p_schoen_z1 = sh[1], p_schoen_z2 = sh[2], p_schoen_gl = sh[3],
    p_zph_z1 = zp[[1]], p_zph_z2 = zp[[2]], p_zph_gl = zp[[3]],
    p_first_z1 = f1[1], p_first_z2 = f1[2], p_first_gl = f1[3]
  )
}

grid <- expand.grid(model = names(models), n = c(100L, 200L), rho = c(0, 0.5),
                    stringsAsFactors = FALSE)
cat(sprintf("reps = %d, B = %d, cores = %d, cells = %d\n",
            reps, B, cores, nrow(grid)))
print(round(taus, 4))

t_start <- Sys.time()
raw <- vector("list", nrow(grid))
for (g in seq_len(nrow(grid))) {
  res <- mclapply(seq_len(reps), function(r) {
    tryCatch(one_rep(models[[grid$model[g]]], taus[[grid$model[g]]],
                     grid$n[g], grid$rho[g]),
             error = function(e) NULL)
  }, mc.cores = cores, mc.set.seed = TRUE)
  ok <- !vapply(res, is.null, logical(1))
  mat <- do.call(rbind, res[ok])
  raw[[g]] <- cbind(grid[rep(g, nrow(mat)), ], as.data.frame(mat),
                    row.names = NULL)
  cat(sprintf("[%s] cell %d/%d %s n=%d rho=%.1f: %d ok, %d failed\n",
              format(Sys.time(), "%H:%M:%S"), g, nrow(grid), grid$model[g],
              grid$n[g], grid$rho[g], sum(ok), sum(!ok)))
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
    model = s$model[1], n = s$n[1], rho = s$rho[1], reps = nrow(s),
    mbar = mean(s$mbar),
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
