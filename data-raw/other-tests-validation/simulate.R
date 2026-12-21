# Size and power of four exported Wang-Chang comparison tests that had no
# simulation validation: wc_stratified_test(), wc_trend_test(), wc_tost() and
# wc_interval_test().
#
# Generator (all blocks): subject i has a gamma frailty u_i (mean 1, variance
# theta; theta = 0 means u_i = 1) and, given u_i, i.i.d. gaps with piecewise
# constant hazard u_i * lam_i on [0, t0) and u_i * lam_i * r_i after t0
# (t0 = 0 or r = 1 gives exponential gaps). Follow-up is calendar time
# C_i ~ Uniform(2, 8); the gap running at C_i is censored. Gap counts vary
# across subjects through C_i, lam_i and u_i (frailty makes them informative).
# The Wang-Chang estimand is the subject-averaged marginal gap survival
#   S(t) = E_u exp(-u Lambda(t)) = (1 + theta Lambda(t))^(-1/theta),
#   Lambda(t) = lam {min(t, t0) + r (t - t0)_+},
# so all truths (curves, restricted means) are exact.
#
# Blocks and cells (theta in {0, 0.5} throughout):
#   stratified  3 strata with baseline rates lam_s = 0.5, 1, 2 and group-B
#               fractions 0.2, 0.5, 0.8 (B is concentrated in the short-gap
#               stratum, so group and stratum are confounded). n = subjects
#               per stratum in {20, 50, 100}. Group-B rate multiplied by
#               exp(delta) within every stratum (a common shift of log gap by
#               -delta): delta = 0 (null), 0.4 (effect in the direction of
#               the confounding), -0.4 (effect against the confounding).
#               Columns p_strat_* are wc_stratified_test(); p_unstrat_* are
#               the unstratified wc_logrank() on the same data, which is
#               biased under the null here.
#   trend       4 ordered groups (scores 1:4), n per group in {20, 50, 100},
#               log rate = (0, 0, 0, 0) null, 0.15 * (0:3) monotone,
#               (0.3, 0, 0, 0.3) U-shaped. p_trend_* are wc_trend_test();
#               p_omni_* are the 3-df wc_logrank_k() omnibus test for
#               comparison (it should beat the trend test for the U shape).
#   tost        2 groups, n per group in {20, 50, 100}, tau = 2, lam0 = 1.
#               Margin m = 0.15 * RMST_0(tau; theta); margins = c(-m, m).
#               lam1 is solved so the true WC restricted mean difference
#               RMST_1 - RMST_0 equals exactly -m ("lower_margin"), +m
#               ("upper_margin"), both nulls of the TOST, or 0 ("equal", the
#               alternative). Rejection = declaring equivalence (p < 0.05).
#               Size should be <= 0.05 and close to 0.05 at large n.
#   interval    2 groups, n per group in {20, 50, 100}, tau = 3, lam = 1.
#               Null: identical groups. Alternative: group B hazard x 2.5
#               after t0 = 0.5 only, so true Delta(t) = 0 on [0, 0.5] and
#               < 0 after. For each inference: p_* = global max-t p-value;
#               f_any_* = any grid time flagged; f_false_* = any flagged time
#               where true Delta = 0 (t <= t0; under the null equals f_any),
#               the familywise error of the local claims; f_cover_* =
#               simultaneous band covers the true Delta at every grid time
#               with positive variance; frac_true_* = fraction of grid times
#               with t > t0 that are flagged (alternative only).
#
# Every inference option of each target function is passed explicitly:
#   wc_stratified_test / wc_trend_test: permutation, jackknife_df, asymptotic
#   wc_tost: jackknife_df, asymptotic
#   wc_interval_test: permutation, asymptotic (Gaussian multiplier)
#   wc_logrank (comparator): jackknife_df, asymptotic, hc0_df, permutation
#   wc_logrank_k (comparator): jackknife_df, asymptotic, permutation
#
# Run from the package root:
#   Rscript data-raw/other-tests-validation/simulate.R [reps_null] [reps_alt] [B] [cores]
# Environment variables:
#   OTV_PILOT=1      time one replicate per cell and quit
#   OTV_BLOCKS=a,b   run only these blocks (stratified, trend, tost, interval)
#   OTV_TRUTH=1      Monte Carlo check of the analytic WC truths and quit
#   OTV_OUT=dir      write checkpoints and results to dir (smoke runs)
#
# B (default 199) is the number of permutations / Gaussian multiplier draws.
# Permutation p-values are valid for any B; B = 199 keeps the run feasible
# (the K-group jackknife_df and the permutation references dominate the cost).
# Blocks can be run as separate jobs with OTV_BLOCKS; checkpoints are per cell.
suppressPackageStartupMessages({
  pkgload::load_all(".", quiet = TRUE)
  library(parallel)
})
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)

args <- commandArgs(trailingOnly = TRUE)
reps_null <- if (length(args) >= 1) as.integer(args[1]) else 2000L
reps_alt <- if (length(args) >= 2) as.integer(args[2]) else 1000L
B <- if (length(args) >= 3) as.integer(args[3]) else 199L
cores <- if (length(args) >= 4) as.integer(args[4]) else 5L
out_dir <- Sys.getenv("OTV_OUT", "data-raw/other-tests-validation")
blocks <- strsplit(Sys.getenv("OTV_BLOCKS", "stratified,trend,tost,interval"),
                   ",")[[1]]
RNGkind("L'Ecuyer-CMRG")
seed0 <- 20261221L
set.seed(seed0)
cmin <- 2
cmax <- 8

# ---------------------------------------------------------------- generator

# Gaps given frailty u: inverse of the piecewise cumulative hazard.
draw_gaps <- function(k, u, lam, r, t0) {
  h <- stats::rexp(k) / (u * lam)
  ifelse(h < t0, h, t0 + (h - t0) / r)
}

# lam, r: per-subject vectors; covs: data.frame of subject covariates.
gen_data <- function(lam, theta, covs, r = rep(1, length(lam)), t0 = 0) {
  n <- length(lam)
  u <- if (theta > 0) stats::rgamma(n, 1 / theta, 1 / theta) else rep(1, n)
  cc <- stats::runif(n, cmin, cmax)
  out <- vector("list", n)
  for (i in seq_len(n)) {
    gaps <- numeric(0)
    tot <- 0
    repeat {
      g <- draw_gaps(20L, u[i], lam[i], r[i], t0)
      cs <- tot + cumsum(g)
      hit <- which(cs > cc[i])
      if (length(hit)) {
        gaps <- c(gaps, g[seq_len(hit[1] - 1L)])
        break
      }
      gaps <- c(gaps, g)
      tot <- cs[20L]
    }
    m <- length(gaps)
    out[[i]] <- data.frame(id = i, episode = seq_len(m + 1L),
                           gap = c(gaps, cc[i] - sum(gaps)),
                           status = c(rep(1L, m), 0L), covs[rep(i, m + 1L), ,
                                                             drop = FALSE],
                           row.names = NULL)
  }
  do.call(rbind, out)
}

# True marginal (subject-averaged) gap survival and restricted mean.
msurv <- function(t, lam, theta, r = 1, t0 = 0) {
  L <- lam * (pmin(t, t0) + r * pmax(t - t0, 0))
  if (theta > 0) (1 + theta * L)^(-1 / theta) else exp(-L)
}
rmst_true <- function(tau, lam, theta) {
  stats::integrate(function(t) msurv(t, lam, theta), 0, tau,
                   rel.tol = 1e-12)$value
}

# ---------------------------------------------------------------- designs

strat_lam <- c(0.5, 1, 2)
strat_pB <- c(0.2, 0.5, 0.8)
trend_pat <- list(null = c(0, 0, 0, 0), monotone = 0.15 * (0:3),
                  ushape = c(0.3, 0, 0, 0.3))
tost_tau <- 2
tost_rel_margin <- 0.15
int_tau <- 3
int_t0 <- 0.5
int_r <- 2.5

tost_params <- function(theta) {
  r0 <- rmst_true(tost_tau, 1, theta)
  m <- tost_rel_margin * r0
  lam_for <- function(target) {
    if (target == 0) return(1)
    stats::uniroot(function(l) rmst_true(tost_tau, l, theta) - r0 - target,
                   c(0.05, 20), tol = 1e-12)$root
  }
  list(rmst0 = r0, m = m, lam = c(lower_margin = lam_for(-m), equal = 1,
                                  upper_margin = lam_for(m)))
}
tost_par <- list(`0` = tost_params(0), `0.5` = tost_params(0.5))

# ---------------------------------------------------------------- one rep

pv <- function(expr) {
  r <- tryCatch(suppressWarnings(expr), error = function(e) NULL)
  if (is.null(r)) NA_real_ else r$p.value
}

rep_stratified <- function(setting, n, theta) {
  delta <- c(null = 0, with_conf = 0.4, against_conf = -0.4)[[setting]]
  nB <- round(n * strat_pB)
  s <- rep(seq_along(strat_lam), each = n)
  grp <- unlist(lapply(nB, function(k) rep(c("A", "B"), c(n - k, k))))
  lam <- strat_lam[s] * ifelse(grp == "B", exp(delta), 1)
  d <- gen_data(lam, theta, data.frame(grp = grp, stratum = paste0("s", s)))
  st <- function(inf) pv(wc_stratified_test(d, "grp", "stratum",
                                            episode = "episode",
                                            inference = inf, B = B))
  un <- function(inf) pv(wc_logrank(d, "grp", episode = "episode",
                                    inference = inf, B = B))
  c(mbar = nrow(d) / (3 * n) - 1,
    p_strat_perm = st("permutation"), p_strat_jk = st("jackknife_df"),
    p_strat_asy = st("asymptotic"),
    p_unstrat_jk = un("jackknife_df"), p_unstrat_asy = un("asymptotic"),
    p_unstrat_hc0 = un("hc0_df"), p_unstrat_perm = un("permutation"))
}

rep_trend <- function(setting, n, theta) {
  g <- rep(1:4, each = n)
  d <- gen_data(exp(trend_pat[[setting]][g]), theta,
                data.frame(dose = factor(paste0("d", g))))
  tr <- function(inf) pv(wc_trend_test(d, "dose", episode = "episode",
                                       scores = 1:4, inference = inf, B = B))
  om <- function(inf) pv(wc_logrank_k(d, "dose", episode = "episode",
                                      inference = inf, B = B))
  c(mbar = nrow(d) / (4 * n) - 1,
    p_trend_perm = tr("permutation"), p_trend_jk = tr("jackknife_df"),
    p_trend_asy = tr("asymptotic"),
    p_omni_jk = om("jackknife_df"), p_omni_asy = om("asymptotic"),
    p_omni_perm = om("permutation"))
}

rep_tost <- function(setting, n, theta) {
  par <- tost_par[[as.character(theta)]]
  grp <- rep(c("A", "B"), each = n)
  d <- gen_data(ifelse(grp == "B", par$lam[[setting]], 1), theta,
                data.frame(grp = grp))
  one <- function(inf) {
    r <- tryCatch(suppressWarnings(
      wc_tost(d, "grp", tau = tost_tau, margins = c(-par$m, par$m),
              episode = "episode", inference = inf)),
      error = function(e) NULL)
    if (is.null(r)) return(rep(NA_real_, 4))
    c(r$estimate, r$se, r$p.value, r$nu)
  }
  jk <- one("jackknife_df")
  as <- one("asymptotic")
  c(mbar = nrow(d) / (2 * n) - 1, est = jk[1], se_jk = jk[2], nu_jk = jk[4],
    p_tost_jk = jk[3], p_tost_asy = as[3])
}

rep_interval <- function(setting, n, theta) {
  alt <- setting == "late_diff"
  grp <- rep(c("A", "B"), each = n)
  r <- ifelse(grp == "B" & alt, int_r, 1)
  d <- gen_data(rep(1, 2 * n), theta, data.frame(grp = grp), r = r,
                t0 = int_t0)
  one <- function(inf) {
    f <- tryCatch(suppressWarnings(
      wc_interval_test(d, "grp", episode = "episode", tau = int_tau,
                       inference = inf, B = B)),
      error = function(e) NULL)
    if (is.null(f)) return(rep(NA_real_, 5))
    b <- f$band
    truth <- msurv(b$time, 1, theta, if (alt) int_r else 1, int_t0) -
      msurv(b$time, 1, theta)
    ok <- !is.na(b$lower)
    fl <- b$differs %in% TRUE
    zero <- abs(truth) < 1e-12
    c(f$p.value, any(fl), any(fl & zero),
      all(b$lower[ok] <= truth[ok] & truth[ok] <= b$upper[ok]),
      if (alt) mean(fl[!zero]) else NA_real_)
  }
  pm <- one("permutation")
  as <- one("asymptotic")
  c(mbar = nrow(d) / (2 * n) - 1,
    p_int_perm = pm[1], p_int_asy = as[1],
    f_any_perm = pm[2], f_any_asy = as[2],
    f_false_perm = pm[3], f_false_asy = as[3],
    f_cover_perm = pm[4], f_cover_asy = as[4],
    frac_true_perm = pm[5], frac_true_asy = as[5])
}

rep_fun <- list(stratified = rep_stratified, trend = rep_trend,
                tost = rep_tost, interval = rep_interval)

# ---------------------------------------------------------------- cells

settings <- list(stratified = c("null", "with_conf", "against_conf"),
                 trend = c("null", "monotone", "ushape"),
                 tost = c("lower_margin", "upper_margin", "equal"),
                 interval = c("null", "late_diff"))
null_settings <- c("null", "lower_margin", "upper_margin")
cells <- do.call(rbind, lapply(names(settings), function(b) {
  expand.grid(block = b, setting = settings[[b]], n = c(20L, 50L, 100L),
              theta = c(0, 0.5), stringsAsFactors = FALSE)
}))
cells$null <- cells$setting %in% null_settings
cells$reps <- ifelse(cells$null, reps_null, reps_alt)
cells$cell <- seq_len(nrow(cells))
cells <- cells[cells$block %in% blocks, ]

if (identical(Sys.getenv("OTV_TRUTH"), "1")) {
  # Large-sample WC estimates against the analytic truths (one big data set
  # per theta; asymptotic inference only, it is just the point estimate).
  for (th in c(0, 0.5)) {
    par <- tost_par[[as.character(th)]]
    for (s in names(par$lam)) {
      grp <- rep(c("A", "B"), each = 1500)
      d <- gen_data(ifelse(grp == "B", par$lam[[s]], 1), th,
                    data.frame(grp = grp))
      f <- wc_rmst_test(d, "grp", tau = tost_tau, episode = "episode",
                        inference = "asymptotic")
      cat(sprintf("theta=%.1f %-12s true diff=%+.4f  WC est=%+.4f (se %.4f)  RMST0 true=%.4f est=%.4f\n",
                  th, s, c(lower_margin = -par$m, equal = 0,
                           upper_margin = par$m)[[s]],
                  f$estimate, f$se, par$rmst0, f$rmst0))
    }
  }
  quit(save = "no")
}

if (identical(Sys.getenv("OTV_PILOT"), "1")) {
  for (g in seq_len(nrow(cells))) {
    cl <- cells[g, ]
    tt <- system.time(r <- rep_fun[[cl$block]](cl$setting, cl$n, cl$theta))
    pc <- r[grep("^p_", names(r))]
    cat(sprintf("%-10s %-12s n=%3d theta=%.1f: %6.1fs mbar=%4.1f %s\n",
                cl$block, cl$setting, cl$n, cl$theta, tt[["elapsed"]],
                r[["mbar"]],
                paste(sprintf("%s=%.3f", sub("^p_", "", names(pc)), pc),
                      collapse = " ")))
  }
  quit(save = "no")
}

cat(sprintf("reps = %d/%d, B = %d, cores = %d, cells = %d\n",
            reps_null, reps_alt, B, cores, nrow(cells)))
print(cells, row.names = FALSE)

t_start <- Sys.time()
ck_dir <- file.path(out_dir, "checkpoints")
dir.create(ck_dir, showWarnings = FALSE, recursive = TRUE)
raw <- list()
## SIM_CELL=k (e.g. a SLURM array task, k = cells$cell, 1-66) runs only that
## cell and exits. Without it, missing cells are computed
## here, unless SIM_COMBINE_ONLY=1 (the cluster combine step), which stops
## on a missing cell instead of recomputing it on one node.
sim_cell <- as.integer(Sys.getenv("SIM_CELL", NA))
for (g in seq_len(nrow(cells))) {
  cl <- cells[g, ]
  if (!is.na(sim_cell) && cl$cell != sim_cell) next
  ck <- file.path(ck_dir, sprintf("%s-%s-n%d-th%.1f-%d-%d.rds", cl$block,
                                  cl$setting, cl$n, cl$theta, cl$reps, B))
  if (file.exists(ck)) {
    raw[[g]] <- readRDS(ck)
    next
  }
  if (identical(Sys.getenv("SIM_COMBINE_ONLY"), "1")) {
    stop(sprintf("cell %d has no checkpoint (%s); run it with SIM_CELL=%d or unset SIM_COMBINE_ONLY", cl$cell, ck, cl$cell))
  }
  set.seed(seed0 + cl$cell)  # per-cell streams: resuming reproduces results
  res <- mclapply(seq_len(cl$reps), function(i) {
    tryCatch(rep_fun[[cl$block]](cl$setting, cl$n, cl$theta),
             error = function(e) NULL)
  }, mc.cores = cores, mc.set.seed = TRUE)
  bad <- vapply(res, is.null, logical(1))
  mat <- do.call(rbind, res[!bad])
  raw[[g]] <- cbind(cl[rep(1, nrow(mat)), ], as.data.frame(mat),
                    row.names = NULL)
  saveRDS(raw[[g]], ck)
  cat(sprintf("[%s] cell %d/%d %s %s n=%d theta=%.1f: %d ok, %d failed\n",
              format(Sys.time(), "%H:%M:%S"), g, nrow(cells), cl$block,
              cl$setting, cl$n, cl$theta, nrow(mat), sum(bad)))
}

if (!is.na(sim_cell)) quit(save = "no")
tag <- sprintf("%d-%d-%d", reps_null, reps_alt, B)
for (b in unique(cells$block)) {
  rb <- do.call(rbind, raw[cells$block == b])
  saveRDS(rb, file.path(out_dir, sprintf("results-%s-%s-raw.rds", b, tag)))
  pcols <- grep("^p_", names(rb), value = TRUE)
  fcols <- grep("^f_", names(rb), value = TRUE)
  mcols <- setdiff(grep("^(mbar|est|se_|nu_|frac_)", names(rb), value = TRUE),
                   c(pcols, fcols))
  key <- paste(rb$setting, rb$n, rb$theta)
  summ <- do.call(rbind, lapply(split(rb, key), function(s) {
    rej <- vapply(pcols, function(p) mean(s[[p]] <= 0.05, na.rm = TRUE),
                  numeric(1))
    nok <- vapply(pcols, function(p) sum(!is.na(s[[p]])), numeric(1))
    fr <- vapply(fcols, function(p) mean(s[[p]], na.rm = TRUE), numeric(1))
    fok <- vapply(fcols, function(p) sum(!is.na(s[[p]])), numeric(1))
    mn <- vapply(mcols, function(p) mean(s[[p]], na.rm = TRUE), numeric(1))
    out <- data.frame(
      block = b, setting = s$setting[1], n = s$n[1], theta = s$theta[1],
      null = s$null[1], reps = nrow(s), t(mn),
      t(setNames(rej, sub("^p_", "rej_", pcols))),
      t(setNames(sqrt(rej * (1 - rej) / nok), sub("^p_", "mcse_rej_", pcols))),
      t(setNames(nrow(s) - nok, sub("^p_", "na_", pcols))),
      check.names = FALSE
    )
    if (length(fcols)) {
      out <- cbind(out, t(setNames(fr, sub("^f_", "rate_", fcols))),
                   t(setNames(sqrt(fr * (1 - fr) / fok),
                              sub("^f_", "mcse_", fcols))))
    }
    out
  }))
  if (b == "tost") {
    summ$true_diff <- vapply(seq_len(nrow(summ)), function(i) {
      par <- tost_par[[as.character(summ$theta[i])]]
      c(lower_margin = -par$m, equal = 0, upper_margin = par$m)[[summ$setting[i]]]
    }, numeric(1))
    summ$margin <- vapply(as.character(summ$theta),
                          function(th) tost_par[[th]]$m, numeric(1))
  }
  summ <- summ[order(summ$setting, summ$theta, summ$n), ]
  rownames(summ) <- NULL
  write.csv(summ, file.path(out_dir, sprintf("results-%s-%s-summary.csv", b,
                                             tag)), row.names = FALSE)
}
cat(sprintf("Done in %.1f min\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
