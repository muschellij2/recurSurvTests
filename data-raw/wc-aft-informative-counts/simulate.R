# Does comparing the all-gap and first-gap AFT checks detect
# non-exchangeable gaps (Huang, Luo and Follmann 2011, Section 6)?
#
# Why: data-raw/wc-aft-check's "trend" scenario could not test this. There,
# follow-up scaled with each subject's median first gap, so the number of gaps
# did not depend on Z, the 1/m* weighted all-gap model still held, and neither
# check reacted. Here follow-up does not fully scale, so gap counts depend on Z
# (informative cluster size), and an episode trend then makes the weighted
# all-gap distribution non-AFT in Z while the first-gap AFT model stays true.
#
# Design: as data-raw/wc-aft-check (Choi et al. 2024 Scenario 1 on recurrent
# gaps), Z ~ N(2, 1), eps_ij = A_i + B_ij ~ N(0, 1), but
#   log T_ij = 4 - Z + kappa (j - 1) + eps_ij,
#   C_i = med(T_i1 | Z_i) x exp(eta (Z_i - 2)) x lognormal(mu_c, 1),
# with eta = 0.5, so the expected number of gaps grows with Z (about e-fold
# per 2 SD of Z). kappa = 0 is the null (gaps exchangeable; both checks
# valid); kappa in {0.2, 0.4} lengthens later gaps. mu_c gives 20% of subjects
# with no event.
# Checks: wc_aft_check() functional form and global (unstandardized and
# standardized) on all used gaps and on first gaps only; wc_cox_check()
# functional form and wc_ph_test() on the all-gap Cox fit.
#
# Run from the package root:
#   Rscript data-raw/wc-aft-informative-counts/simulate.R [reps_null] [reps_alt] [B] [cores]
suppressPackageStartupMessages({
  pkgload::load_all(".", quiet = TRUE)
  library(parallel)
})
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)

args <- commandArgs(trailingOnly = TRUE)
reps_null <- if (length(args) >= 1) as.integer(args[1]) else 1000L
reps_alt <- if (length(args) >= 2) as.integer(args[2]) else 500L
B <- if (length(args) >= 3) as.integer(args[3]) else 500L
cores <- if (length(args) >= 4) as.integer(args[4]) else max(1L, detectCores() - 2L)
out_dir <- "data-raw/wc-aft-informative-counts"
RNGkind("L'Ecuyer-CMRG")
set.seed(20261220)
eta <- 0.5

## ---------------------------------------------------------------------------
## Gap generators: g(z, eps, j) with eps ~ N(0, 1) marginally, j = episode
## ---------------------------------------------------------------------------
scen <- list(
  aft = function(gamma) function(z, eps, j) exp(4 - z - gamma * z^2 + eps),
  ph = function() function(z, eps, j) {
    ## U = Phi(eps) is uniform; S0(T) = (1 - U)^exp(-(z - 2))
    s0 <- exp(pnorm(eps, lower.tail = FALSE, log.p = TRUE) * exp(-(z - 2)))
    exp(2 + qnorm(s0, lower.tail = FALSE))
  },
  trend = function(kappa) function(z, eps, j) exp(4 - z + kappa * (j - 1) + eps),
  cure = function() function(z, eps, j) exp(4 - z + eps)
)
cure_prob <- function(z) plogis(-3.5 + 0.75 * z)

gen_data <- function(gfun, n, rho, mu_c, cure = FALSE) {
  z <- rnorm(n, 2, 1)
  ## Follow-up scales with the subject's median first gap (censoring is
  ## independent of the gaps given Z), so gap counts do not depend on Z
  cc <- gfun(z, rep(0, n), rep(1L, n)) * exp(eta * (z - 2)) * rlnorm(n, mu_c, 1)
  a <- rnorm(n, 0, sqrt(rho))
  cured <- if (cure) runif(n) < cure_prob(z) else rep(FALSE, n)
  out <- vector("list", n)
  for (i in seq_len(n)) {
    gaps <- numeric(0)
    if (!cured[i]) {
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
    }
    out[[i]] <- data.frame(
      id = i, gap = c(gaps, cc[i] - sum(gaps)),
      status = c(rep(1L, length(gaps)), 0L), z = z[i]
    )
  }
  do.call(rbind, out)
}

## mu_c with P(no event) = target; the first gap does not depend on rho
calibrate_mu <- function(gfun, target, cure = FALSE, nsim = 2e5) {
  z <- rnorm(nsim, 2, 1)
  t1 <- gfun(z, rnorm(nsim), rep(1L, nsim))
  if (cure) t1[runif(nsim) < cure_prob(z)] <- Inf
  lt <- log(t1) - log(gfun(z, rep(0, nsim), rep(1L, nsim))) - eta * (z - 2)
  f <- function(mu) mean(pnorm(lt, mu, 1, lower.tail = TRUE)) - target
  uniroot(f, c(-20, 40), tol = 1e-10)$root
}

## First-gap data: one used gap per subject (a dummy censored gap is appended
## after an event so the data pass validation; it is never used)
first_gap <- function(d) {
  f <- d[!duplicated(d$id), ]
  ev <- f[f$status == 1L, ]
  ev$gap <- 1
  ev$status <- 0L
  f <- rbind(f, ev)
  f[order(f$id, -f$status), ]
}

aft_p <- function(d) {
  fit <- wc_aft(~ z, d, se = "none")
  core <- .wc_aft_check_core(fit, c("functional_form", "global"), B = B)
  u <- .wc_aft_check_summarise(core, FALSE)$table$p.value
  s <- .wc_aft_check_summarise(core, TRUE)$table$p.value
  rm(core)
  invisible(gc(verbose = FALSE))
  c(beta = unname(fit$coefficients), ff = u[1], gl = u[2],
    ff_std = s[1], gl_std = s[2])
}

one_rep <- function(gfun, n, rho, mu_c, cure) {
  d <- gen_data(gfun, n, rho, mu_c, cure)
  a <- aft_p(d)
  f <- aft_p(first_gap(d))
  cfit <- wc_coxph(~ z, d)
  c(
    mbar = nrow(d) / n,
    noevent = mean(tapply(d$status, d$id, sum) == 0),
    beta_aft = a[["beta"]], beta_first = f[["beta"]],
    p_aft_ff = a[["ff"]], p_aft_gl = a[["gl"]],
    p_aft_ff_std = a[["ff_std"]], p_aft_gl_std = a[["gl_std"]],
    p_first_ff = f[["ff"]], p_first_gl = f[["gl"]],
    p_first_ff_std = f[["ff_std"]], p_first_gl_std = f[["gl_std"]],
    p_cox_ff = wc_cox_check(cfit, B = 1000)$table$p.value,
    p_cox_ph = wc_ph_test(cfit, B = 1000)$table$p.value[1]
  )
}

## ---------------------------------------------------------------------------
## Cells
## ---------------------------------------------------------------------------
cells <- expand.grid(scenario = "trend", param = c(0, 0.2, 0.4),
                     n = c(100L, 200L), rho = c(0, 0.5), noevent = 0.2,
                     stringsAsFactors = FALSE)
cells$null <- cells$param == 0
cells$reps <- ifelse(cells$null, reps_null, reps_alt)
gfun_of <- function(s, prm) {
  switch(s, aft = scen$aft(prm), ph = scen$ph(), trend = scen$trend(prm),
         cure = scen$cure())
}
cells$mu_c <- vapply(seq_len(nrow(cells)), function(g) {
  calibrate_mu(gfun_of(cells$scenario[g], cells$param[g]), cells$noevent[g],
               cure = cells$scenario[g] == "cure")
}, numeric(1))

if (identical(Sys.getenv("WC_AFT_PILOT"), "1")) {
  for (g in seq_len(nrow(cells))) {
    tt <- system.time(r <- one_rep(gfun_of(cells$scenario[g], cells$param[g]),
                                   cells$n[g], cells$rho[g], cells$mu_c[g],
                                   cells$scenario[g] == "cure"))
    cat(sprintf("%-6s %4s n=%d rho=%.1f ne=%.1f: %.1fs mbar=%.1f noev=%.2f\n",
                cells$scenario[g], cells$param[g], cells$n[g], cells$rho[g],
                cells$noevent[g], tt[["elapsed"]], r[["mbar"]],
                r[["noevent"]]))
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
  gfun <- gfun_of(cells$scenario[g], cells$param[g])
  res <- mclapply(seq_len(cells$reps[g]), function(r) {
    tryCatch(one_rep(gfun, cells$n[g], cells$rho[g], cells$mu_c[g],
                     cells$scenario[g] == "cure"),
             error = function(e) NULL)
  }, mc.cores = cores, mc.set.seed = TRUE)
  nfail <- sum(vapply(res, is.null, logical(1)))
  mat <- do.call(rbind, res[!vapply(res, is.null, logical(1))])
  raw[[g]] <- cbind(cells[rep(g, nrow(mat)), ], as.data.frame(mat),
                    row.names = NULL)
  saveRDS(raw[[g]], ck)
  cat(sprintf("[%s] cell %d/%d %s param=%s n=%d rho=%.1f noevent=%.1f: %d ok, %d failed\n",
              format(Sys.time(), "%H:%M:%S"), g, nrow(cells),
              cells$scenario[g], cells$param[g], cells$n[g], cells$rho[g],
              cells$noevent[g], nrow(mat), nfail))
}
raw <- do.call(rbind, raw)
saveRDS(raw, file.path(out_dir, sprintf("results-%d-%d-%d-raw.rds",
                                        reps_null, reps_alt, B)))

pcols <- grep("^p_", names(raw), value = TRUE)
key <- paste(raw$scenario, raw$param, raw$n, raw$rho, raw$noevent)
summ <- do.call(rbind, lapply(split(raw, key), function(s) {
  rej <- vapply(pcols, function(p) mean(s[[p]] <= 0.05, na.rm = TRUE),
                numeric(1))
  nok <- vapply(pcols, function(p) sum(!is.na(s[[p]])), numeric(1))
  data.frame(
    scenario = s$scenario[1], param = s$param[1], n = s$n[1], rho = s$rho[1],
    noevent_target = s$noevent[1], reps = nrow(s), mbar = mean(s$mbar),
    noevent = mean(s$noevent), beta_aft = mean(s$beta_aft),
    beta_first = mean(s$beta_first),
    t(setNames(rej, sub("^p_", "rej_", pcols))),
    t(setNames(sqrt(rej * (1 - rej) / nok), sub("^p_", "se_", pcols))),
    check.names = FALSE
  )
}))
summ <- summ[order(summ$scenario, summ$param, summ$noevent_target, summ$n,
                   summ$rho), ]
rownames(summ) <- NULL
write.csv(summ, file.path(out_dir, sprintf("results-%d-%d-%d-summary.csv",
                                           reps_null, reps_alt, B)),
          row.names = FALSE)
cat(sprintf("Done in %.1f min\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
