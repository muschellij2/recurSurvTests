# Coverage of the two-group contrast, restricted-mean and quantile intervals:
# recurrent_surv_contrast_ci(), recurrent_surv_rmst_ci() and
# recurrent_surv_quantile_ci().
#
# Why: only recurrent_surv_ci() (one-curve pointwise/simultaneous intervals)
# has a coverage simulation (data-raw/curve-ci-coverage-simulation.R). The
# three functions here are exported with no simulation evidence.
#
# Data (two independent arms, n subjects each):
#   log T_ij = mu_g + A_i + B_ij,  A_i ~ N(0, rho),  B_ij ~ N(0, 1 - rho),
#   C_i ~ Uniform(2, 10) independent of everything; gaps are generated until
#   the cumulative time passes C_i and the last gap is censored at C_i.
# Gaps are exchangeable within subject and censoring is independent, so the
# Wang-Chang (WC) estimand is the marginal gap-time survival
#   S_g(t) = P(T_i1 > t) = 1 - Phi(log t - mu_g)   (lognormal(mu_g, 1)),
# for every rho. With rho > 0 a short-gap (low A_i) subject contributes many
# gaps, so the number of gaps depends on the frailty: these are the
# informative-count cells in which WC and the pooled (PSH) curve differ. With
# rho = 0 gaps are i.i.d. and counts are uninformative.
# Cells: n per arm in {25, 50, 100} x rho in {0, 0.5} x effect in
# {null: mu_1 = mu_0 = 0, alternative: mu_1 = 0.5 (AFT shift)}.
#
# Targets (all at the default conf.level = 0.95):
#   contrast  S_1(t) - S_0(t), S_1/S_0, log(S_1/S_0) at t in {0.5, 1, 2}
#             (about S_0 = 0.75, 0.50, 0.25); interval = pointwise (per-time
#             coverage) and simultaneous (joint coverage over the 3 times);
#   rmst      integral_0^tau S_g(u) du, tau = 3, per arm;
#   quantile  inf{t: S_g(t) <= p}, survival_prob p in {0.25, 0.5, 0.75}, per arm.
# Each for estimator = "wc" and "psh".
#
# Truth (cached in truth.rds; rebuilt if the design changes):
#   - WC: analytic lognormal formulas (truth_wc() below):
#       RMST = exp(mu + 1/2) Phi(log tau - mu - 1) + tau {1 - Phi(log tau - mu)},
#       quantile(p) = exp(mu + qnorm(1 - p)).
#     A Monte Carlo check (mean of 10 wc_surv() fits with 2000 subjects each)
#     is stored in truth.rds$wc_check.
#   - PSH: the large-sample limit of the pooled product-limit curve under this
#     exact design (it depends on rho and on the censoring), from one
#     survival::survfit() fit to all gap rows of 2e5 simulated subjects per
#     (rho, mu) combination (identical to psh_surv(), which is also the pooled
#     Kaplan-Meier over all rows). PSH rows are scored against both their own
#     limit (target = "own") and the WC marginal truth (target = "wc_marginal").
#
# Computational design ("shared bootstrap engine"): calling the three exported
# functions separately would repeat the same subject bootstrap 20+ times per
# data set (about 10x the cost). Instead, each replicate draws B subject
# resamples per arm exactly as the functions do (.cluster_bootstrap_df(), arm
# 0 then arm 1 within each resample, as recurrent_surv_contrast_ci() does),
# refits wc_surv() and psh_surv() once per resample, and forms every interval
# with the same formulas (quantile types, max-t band, failure rules) as the
# exported functions. verify_engine() checks that the engine reproduces the
# exported functions to 1e-10 when fed the same seed; it runs in PILOT and
# VERIFY modes and on the first replicate of the full run (aborting on a
# mismatch). The one-arm rmst/quantile intervals use the arm's resamples from
# the joint stream; this is a valid draw of the same subject bootstrap, so
# coverage is the coverage of those functions.
#
# Known package issue (not fixed here): recurrent_surv_contrast_ci(contrast =
# "log_ratio") errors when more than one time is requested
# (R/recurrent_surv_contrast_ci.R:40 uses `&&` on vectors). The engine uses the
# intended element-wise rule, ifelse(a > 0 & b > 0, log(b / a), NA); it is
# verified against the function one time point at a time.
#
# Output columns (summary csv): one row per cell x function x estimator x
# contrast x interval x target x quantity (time/prob/arm, or "joint"):
#   coverage    P(lower <= truth <= upper);
#   left_miss   P(truth < lower) (interval entirely above the truth);
#   right_miss  P(truth > upper) (interval entirely below the truth);
#   *_se        Monte Carlo SEs; width = mean(upper - lower) over finite widths,
#   prop_inf_width share of infinite upper limits (quantiles), n_na intervals
#   the function would not have returned (< 100 successful resamples);
#   bias = mean(estimate) - truth.
#
# Run from the package root:
#   Rscript data-raw/ci-coverage-extra/simulate.R [reps] [B] [cores]
# Pilot (verification + timing of one replicate per cell):
#   CI_COV_PILOT=1 Rscript data-raw/ci-coverage-extra/simulate.R
# Verification only:   CI_COV_VERIFY=1 Rscript data-raw/ci-coverage-extra/simulate.R
suppressPackageStartupMessages({
  pkgload::load_all(".", quiet = TRUE)
  library(parallel)
})
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 2000L
B <- if (length(args) >= 2) as.integer(args[2]) else 999L
cores <- if (length(args) >= 3) as.integer(args[3]) else 5L
out_dir <- "data-raw/ci-coverage-extra"
RNGkind("L'Ecuyer-CMRG")
set.seed(20261221)

design <- list(rho = c(0, 0.5), mu0 = 0, mu1_alt = 0.5, cmin = 2, cmax = 10,
               times = c(0.5, 1, 2), tau = 3, probs = c(0.25, 0.5, 0.75),
               conf.level = 0.95, truth_n = 2e5L)
contrasts <- c("difference", "ratio", "log_ratio")
intervals <- c("pointwise", "simultaneous")
estimators <- c("wc", "psh")

## ---------------------------------------------------------------------------
## Data generator (vectorized; also used for the PSH reference population)
## ---------------------------------------------------------------------------
gen_arm <- function(n, rho, mu, id_offset = 0L) {
  a <- rnorm(n, 0, sqrt(rho))
  cc <- runif(n, design$cmin, design$cmax)
  g <- matrix(0, n, 0)
  cs <- matrix(0, n, 0)
  repeat {
    k <- 10L
    gn <- exp(mu + a + matrix(rnorm(n * k, 0, sqrt(1 - rho)), n, k))
    last <- if (ncol(cs)) cs[, ncol(cs)] else rep(0, n)
    csn <- last + t(apply(gn, 1, cumsum))
    g <- cbind(g, gn)
    cs <- cbind(cs, csn)
    if (all(cs[, ncol(cs)] > cc)) break
  }
  ## m_i = number of completed gaps = number of cumulative times <= C_i
  m <- rowSums(cs <= cc)
  ev_row <- rep.int(seq_len(n), m)
  ev_col <- sequence(m)
  ev_gap <- g[cbind(ev_row, ev_col)]
  done <- numeric(n)
  done[m > 0] <- cs[cbind(which(m > 0), m[m > 0])]
  d <- data.frame(
    id = c(ev_row, seq_len(n)) + id_offset,
    episode = c(ev_col, m + 1L),
    gap = c(ev_gap, cc - done),
    status = c(rep(1L, length(ev_gap)), rep(0L, n))
  )
  d[order(d$id, d$episode), ]
}

gen_data <- function(n, rho, mu1) {
  d0 <- gen_arm(n, rho, design$mu0)
  d1 <- gen_arm(n, rho, mu1, id_offset = n)
  d0$arm <- 0L
  d1$arm <- 1L
  ## Arm 0 has the smaller ids, so recurrent_surv_contrast_ci() orders the
  ## levels as c("0", "1") and the contrast is arm 1 versus arm 0.
  rbind(d0, d1)
}

## ---------------------------------------------------------------------------
## Truth
## ---------------------------------------------------------------------------
truth_wc <- function(mu) {
  tau <- design$tau
  list(surv = pnorm(log(design$times) - mu, lower.tail = FALSE),
       rmst = exp(mu + 0.5) * pnorm(log(tau) - mu - 1) +
         tau * pnorm(log(tau) - mu, lower.tail = FALSE),
       quant = exp(mu + qnorm(1 - design$probs)))
}

stats_from_curve <- function(time, surv) {
  fit <- data.frame(time = time, surv = surv)
  c(.recurrent_surv_step(fit, design$times),
    .recurrent_surv_rmst(fit, design$tau),
    vapply(design$probs, function(p) .recurrent_surv_quantile(fit, p),
           numeric(1)))
}

truth_psh <- function(rho, mu) {
  d <- gen_arm(design$truth_n, rho, mu)
  sf <- survival::survfit(survival::Surv(gap, status) ~ 1, data = d)
  keep <- sf$n.event > 0
  stats_from_curve(sf$time[keep], sf$surv[keep])
}

build_truth <- function() {
  combos <- expand.grid(rho = design$rho, mu = c(design$mu0, design$mu1_alt))
  rows <- lapply(seq_len(nrow(combos)), function(k) {
    rho <- combos$rho[k]
    mu <- combos$mu[k]
    w <- truth_wc(mu)
    wc <- c(w$surv, w$rmst, w$quant)
    psh <- truth_psh(rho, mu)
    chk <- replicate(10, {
      f <- wc_surv(gen_arm(2000L, rho, mu), episode = "episode")
      stats_from_curve(f$time, f$surv)
    })
    data.frame(rho = rho, mu = mu,
               stat = c(paste0("surv_t", design$times), "rmst",
                        paste0("quant_p", design$probs)),
               wc = wc, psh = psh, wc_mc_mean = rowMeans(chk),
               wc_mc_se = apply(chk, 1, sd) / sqrt(ncol(chk)))
  })
  list(design = design, table = do.call(rbind, rows))
}

truth_file <- file.path(out_dir, "truth.rds")
truth <- if (file.exists(truth_file)) readRDS(truth_file) else NULL
if (is.null(truth) || !identical(truth$design, design)) {
  cat("Building truth (PSH reference populations + WC check)...\n")
  tt <- system.time(truth <- build_truth())
  saveRDS(truth, truth_file)
  cat(sprintf("Truth built in %.0fs\n", tt[["elapsed"]]))
}
truth_vec <- function(est, rho, mu) {
  tb <- truth$table[truth$table$rho == rho & truth$table$mu == mu, ]
  tb[[est]]
}

## ---------------------------------------------------------------------------
## Shared bootstrap engine
## ---------------------------------------------------------------------------
nt <- length(design$times)
np <- length(design$probs)
i_surv <- seq_len(nt)
i_rmst <- nt + 1L
i_quant <- nt + 1L + seq_len(np)

fit_stats <- function(d, est) {
  f <- if (est == "wc") wc_surv(d, episode = "episode") else
    psh_surv(d, episode = "episode")
  stats_from_curve(f$time, f$surv)
}

## Bootstrap statistics for a list of arms; within each resample the arms are
## drawn in list order, as in recurrent_surv_contrast_ci().
boot_stats <- function(arms, B, ests = estimators) {
  out <- lapply(ests, function(e) lapply(arms, function(a)
    matrix(NA_real_, B, nt + 1L + np)))
  names(out) <- ests
  for (b in seq_len(B)) {
    for (k in seq_along(arms)) {
      db <- .cluster_bootstrap_df(arms[[k]], "id")
      for (e in ests) {
        s <- try(fit_stats(db, e), silent = TRUE)
        if (!inherits(s, "try-error")) out[[e]][[k]][b, ] <- s
      }
    }
  }
  out
}

contrast_fun <- function(a, b, contrast) {
  if (contrast == "difference") b - a else if (contrast == "ratio")
    ifelse(a > 0, b / a, NA_real_) else ifelse(a > 0 & b > 0, log(b / a), NA_real_)
}

## Mirrors recurrent_surv_contrast_ci() after the bootstrap loop.
contrast_interval <- function(obs0, obs1, boot0, boot1, contrast, interval,
                              conf.level = design$conf.level) {
  obs <- contrast_fun(obs0, obs1, contrast)
  bt <- contrast_fun(boot0, boot1, contrast)
  bt <- matrix(bt, nrow(boot0))
  bt <- bt[apply(is.finite(bt), 1, all), , drop = FALSE]
  if (nrow(bt) < 100) {
    return(list(est = obs, lower = rep(NA_real_, length(obs)),
                upper = rep(NA_real_, length(obs))))
  }
  a <- (1 - conf.level) / 2
  se <- apply(bt, 2, stats::sd)
  if (interval == "pointwise") {
    lo <- apply(bt, 2, stats::quantile, probs = a, type = 8)
    hi <- apply(bt, 2, stats::quantile, probs = 1 - a, type = 8)
  } else {
    ok <- se > sqrt(.Machine$double.eps)
    z <- sweep(sweep(bt[, ok, drop = FALSE], 2,
                     colMeans(bt[, ok, drop = FALSE]), "-"), 2, se[ok], "/")
    crit <- unname(stats::quantile(apply(abs(z), 1, max), conf.level, type = 8))
    lo <- obs
    hi <- obs
    lo[ok] <- obs[ok] - crit * se[ok]
    hi[ok] <- obs[ok] + crit * se[ok]
  }
  list(est = obs, lower = unname(lo), upper = unname(hi))
}

## Mirrors recurrent_surv_rmst_ci() (type 8) and recurrent_surv_quantile_ci()
## (type 1, NA resamples dropped, Inf kept).
one_arm_interval <- function(obs, bt, type, conf.level = design$conf.level) {
  bt <- bt[!is.na(bt)]
  if (length(bt) < 100) return(c(obs, NA_real_, NA_real_))
  a <- (1 - conf.level) / 2
  c(obs, stats::quantile(bt, c(a, 1 - a), names = FALSE, type = type))
}

## All intervals for one data set. Returns a long data frame.
all_intervals <- function(d, B) {
  arms <- split(d, d$arm)
  bs <- boot_stats(arms, B)
  rows <- list()
  for (e in estimators) {
    obs <- lapply(arms, fit_stats, est = e)
    for (ct in contrasts) for (iv in intervals) {
      r <- contrast_interval(obs[[1]][i_surv], obs[[2]][i_surv],
                             bs[[e]][[1]][, i_surv, drop = FALSE],
                             bs[[e]][[2]][, i_surv, drop = FALSE], ct, iv)
      rows[[length(rows) + 1L]] <- data.frame(
        fun = "contrast", estimator = e, contrast = ct, interval = iv,
        arm = NA_integer_, quantity = paste0("t", design$times),
        est = r$est, lower = r$lower, upper = r$upper)
    }
    for (k in 1:2) {
      r <- one_arm_interval(obs[[k]][i_rmst], bs[[e]][[k]][, i_rmst], type = 8)
      rows[[length(rows) + 1L]] <- data.frame(
        fun = "rmst", estimator = e, contrast = NA_character_,
        interval = "percentile", arm = k - 1L,
        quantity = paste0("tau", design$tau),
        est = r[1], lower = r[2], upper = r[3])
      for (j in seq_len(np)) {
        r <- one_arm_interval(obs[[k]][i_quant[j]], bs[[e]][[k]][, i_quant[j]],
                              type = 1)
        rows[[length(rows) + 1L]] <- data.frame(
          fun = "quantile", estimator = e, contrast = NA_character_,
          interval = "percentile", arm = k - 1L,
          quantity = paste0("p", design$probs[j]),
          est = r[1], lower = r[2], upper = r[3])
      }
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

## ---------------------------------------------------------------------------
## Verification against the exported functions (same seed, small B)
## ---------------------------------------------------------------------------
verify_engine <- function(d, Bv = 100L, seed = 99L) {
  arms <- split(d, d$arm)
  err <- c()
  set.seed(seed)
  bs <- boot_stats(arms, Bv, ests = "wc")
  set.seed(seed)
  bs_psh <- boot_stats(arms, Bv, ests = "psh")
  bs$psh <- bs_psh$psh
  for (e in estimators) {
    obs <- lapply(arms, fit_stats, est = e)
    for (ct in contrasts) for (iv in intervals) {
      r <- contrast_interval(obs[[1]][i_surv], obs[[2]][i_surv],
                             bs[[e]][[1]][, i_surv, drop = FALSE],
                             bs[[e]][[2]][, i_surv, drop = FALSE], ct, iv)
      if (ct == "log_ratio") {
        if (iv == "simultaneous") next  # function errors for > 1 time
        f <- do.call(rbind, lapply(design$times, function(t0)
          recurrent_surv_contrast_ci(d, "arm", estimator = e,
                                     episode = "episode", times = t0,
                                     contrast = ct, interval = iv,
                                     conf.level = design$conf.level,
                                     B = Bv, seed = seed)$curve))
      } else {
        f <- recurrent_surv_contrast_ci(d, "arm", estimator = e,
                                        episode = "episode",
                                        times = design$times, contrast = ct,
                                        interval = iv,
                                        conf.level = design$conf.level,
                                        B = Bv, seed = seed)$curve
      }
      err[paste(e, ct, iv)] <- max(abs(c(f$estimate - r$est, f$lower - r$lower,
                                         f$upper - r$upper)))
    }
  }
  ## one-arm functions: stream of arm-0 resamples only
  set.seed(seed)
  b1 <- boot_stats(arms[1], Bv, ests = "wc")
  set.seed(seed)
  b1$psh <- boot_stats(arms[1], Bv, ests = "psh")$psh
  for (e in estimators) {
    obs <- fit_stats(arms[[1]], e)
    r <- one_arm_interval(obs[i_rmst], b1[[e]][[1]][, i_rmst], type = 8)
    f <- recurrent_surv_rmst_ci(arms[[1]], estimator = e, episode = "episode",
                                tau = design$tau,
                                conf.level = design$conf.level, B = Bv,
                                seed = seed)
    err[paste(e, "rmst")] <- max(abs(c(f$estimate, f$lower, f$upper) - r))
    for (j in seq_len(np)) {
      r <- one_arm_interval(obs[i_quant[j]], b1[[e]][[1]][, i_quant[j]],
                            type = 1)
      f <- recurrent_surv_quantile_ci(arms[[1]], estimator = e,
                                      episode = "episode",
                                      survival_prob = design$probs[j],
                                      conf.level = design$conf.level, B = Bv,
                                      seed = seed)
      dd <- c(f$estimate, f$lower, f$upper) - r
      dd[is.nan(dd)] <- 0  # Inf - Inf
      err[paste(e, "quantile", design$probs[j])] <- max(abs(dd))
    }
  }
  err
}

cells <- expand.grid(n = c(25L, 50L, 100L), rho = design$rho,
                     effect = c("null", "alternative"),
                     stringsAsFactors = FALSE)
cells$mu1 <- ifelse(cells$effect == "null", design$mu0, design$mu1_alt)

run_verify <- function(d) {
  err <- verify_engine(d)
  print(signif(err, 3))
  if (any(!is.finite(err)) || max(err) > 1e-10) {
    stop("Engine does not reproduce the exported functions")
  }
  cat("Engine reproduces exported functions (max abs diff ",
      signif(max(err), 3), ")\n", sep = "")
}

if (identical(Sys.getenv("CI_COV_VERIFY"), "1") ||
    identical(Sys.getenv("CI_COV_PILOT"), "1")) {
  run_verify(gen_data(30L, 0.5, design$mu1_alt))
}
if (identical(Sys.getenv("CI_COV_VERIFY"), "1")) quit(save = "no")

if (identical(Sys.getenv("CI_COV_PILOT"), "1")) {
  print(truth$table, digits = 4)
  for (g in seq_len(nrow(cells))) {
    d <- gen_data(cells$n[g], cells$rho[g], cells$mu1[g])
    tt <- system.time(r <- all_intervals(d, B))
    cat(sprintf("n=%d rho=%.1f %s: %.1fs/rep (B=%d), rows/subject=%.1f, NA intervals=%d\n",
                cells$n[g], cells$rho[g], cells$effect[g], tt[["elapsed"]], B,
                nrow(d) / (2 * cells$n[g]), sum(is.na(r$lower))))
  }
  quit(save = "no")
}

cat(sprintf("reps = %d, B = %d, cores = %d, cells = %d\n",
            reps, B, cores, nrow(cells)))
print(cells)
run_verify(gen_data(30L, 0.5, design$mu1_alt))

## Independent, core-count-free RNG stream per replicate
next_streams <- function(k) {
  s <- vector("list", k)
  cur <- .Random.seed
  for (i in seq_len(k)) {
    cur <- nextRNGStream(cur)
    s[[i]] <- cur
  }
  assign(".Random.seed", cur, envir = .GlobalEnv)
  s
}

t_start <- Sys.time()
ck_dir <- file.path(out_dir, "checkpoints")
dir.create(ck_dir, showWarnings = FALSE)
raw <- vector("list", nrow(cells))
## SIM_CELL=g (e.g. a SLURM array task) runs only cell g and exits. Without
## it, missing cells are computed here, unless SIM_COMBINE_ONLY=1 (the cluster
## combine step), which stops on a missing cell instead of recomputing it.
sim_cell <- as.integer(Sys.getenv("SIM_CELL", NA))
for (g in seq_len(nrow(cells))) {
  streams <- next_streams(reps)  # drawn even if cached, to keep streams fixed
  ck <- file.path(ck_dir, sprintf("cell-%03d-%d-%d.rds", g, reps, B))
  if (!is.na(sim_cell) && g != sim_cell) next
  if (file.exists(ck)) {
    raw[[g]] <- readRDS(ck)
    next
  }
  if (identical(Sys.getenv("SIM_COMBINE_ONLY"), "1")) {
    stop(sprintf("cell %d has no checkpoint (%s); run it with SIM_CELL=%d or unset SIM_COMBINE_ONLY", g, ck, g))
  }
  res <- mclapply(seq_len(reps), function(r) {
    assign(".Random.seed", streams[[r]], envir = .GlobalEnv)
    out <- tryCatch({
      d <- gen_data(cells$n[g], cells$rho[g], cells$mu1[g])
      cbind(rep = r, all_intervals(d, B))
    }, error = function(e) NULL)
    out
  }, mc.cores = cores, mc.preschedule = FALSE)
  nfail <- sum(vapply(res, is.null, logical(1)))
  mat <- do.call(rbind, res[!vapply(res, is.null, logical(1))])
  raw[[g]] <- cbind(cells[rep(g, nrow(mat)), ], mat, row.names = NULL)
  saveRDS(raw[[g]], ck)
  cat(sprintf("[%s] cell %d/%d n=%d rho=%.1f %s: %d reps ok, %d failed\n",
              format(Sys.time(), "%H:%M:%S"), g, nrow(cells), cells$n[g],
              cells$rho[g], cells$effect[g], length(res) - nfail, nfail))
}
if (!is.na(sim_cell)) quit(save = "no")
raw <- do.call(rbind, raw)
saveRDS(raw, file.path(out_dir, sprintf("results-%d-%d-raw.rds", reps, B)))

## ---------------------------------------------------------------------------
## Attach truths and summarize
## ---------------------------------------------------------------------------
truth_for <- function(fun, est, contrast, arm, quantity, rho, mu1) {
  t0 <- truth_vec(est, rho, design$mu0)
  t1 <- truth_vec(est, rho, mu1)
  if (fun == "contrast") {
    j <- match(quantity, paste0("t", design$times))
    contrast_fun(t0[i_surv][j], t1[i_surv][j], contrast)
  } else {
    tv <- if (arm == 0L) t0 else t1
    if (fun == "rmst") tv[i_rmst] else
      tv[i_quant][match(quantity, paste0("p", design$probs))]
  }
}

targets <- rbind(data.frame(estimator = "wc", target = "wc_marginal",
                            truth_est = "wc"),
                 data.frame(estimator = "psh", target = "own",
                            truth_est = "psh"),
                 data.frame(estimator = "psh", target = "wc_marginal",
                            truth_est = "wc"))
raw <- merge(raw, targets, by = "estimator")
key <- unique(raw[, c("fun", "truth_est", "contrast", "arm", "quantity",
                      "rho", "mu1")])
key$truth <- vapply(seq_len(nrow(key)), function(k)
  truth_for(key$fun[k], key$truth_est[k], key$contrast[k], key$arm[k],
            key$quantity[k], key$rho[k], key$mu1[k]), numeric(1))
raw <- merge(raw, key, by = c("fun", "truth_est", "contrast", "arm",
                              "quantity", "rho", "mu1"), all.x = TRUE)
raw$covered <- raw$lower <= raw$truth & raw$truth <= raw$upper
raw$left <- raw$truth < raw$lower
raw$right <- raw$truth > raw$upper
raw$width <- raw$upper - raw$lower

## Joint coverage over the evaluation times (simultaneous bands and, for
## reference, the three pointwise intervals taken together)
cj <- raw[raw$fun == "contrast", ]
joint <- do.call(rbind, lapply(split(cj, interaction(
  cj$n, cj$rho, cj$effect, cj$rep, cj$estimator, cj$target, cj$contrast,
  cj$interval, drop = TRUE)), function(s) {
    data.frame(s[1, c("n", "rho", "effect", "mu1", "rep", "fun", "estimator",
                      "target", "contrast", "interval")],
               arm = NA_integer_, quantity = "joint",
               covered = if (anyNA(s$covered)) NA else all(s$covered),
               left = if (anyNA(s$covered)) NA else any(s$left),
               right = if (anyNA(s$covered)) NA else any(s$right),
               width = NA_real_, est = NA_real_, truth = NA_real_)
  }))

summ_one <- function(s) {
  ok <- !is.na(s$covered)
  R <- sum(ok)
  p <- function(x) mean(x[ok])
  se <- function(q) sqrt(q * (1 - q) / R)
  cov <- p(s$covered)
  lf <- p(s$left)
  rt <- p(s$right)
  w <- s$width[ok]
  fw <- is.finite(w)
  data.frame(
    s[1, c("n", "rho", "effect", "fun", "estimator", "target", "contrast",
           "interval", "arm", "quantity")],
    reps = nrow(s), n_na = sum(!ok), truth = s$truth[1],
    bias = mean(s$est[ok]) - s$truth[1],
    coverage = cov, coverage_se = se(cov),
    left_miss = lf, left_miss_se = se(lf),
    right_miss = rt, right_miss_se = se(rt),
    width = if (any(fw)) mean(w[fw]) else NA_real_,
    width_se = if (sum(fw) > 1) sd(w[fw]) / sqrt(sum(fw)) else NA_real_,
    prop_inf_width = if (all(is.na(w))) NA_real_ else mean(is.infinite(w)))
}
cols <- c("n", "rho", "effect", "fun", "estimator", "target", "contrast",
          "interval", "arm", "quantity")
by_key <- function(x) interaction(lapply(x[cols], function(v)
  ifelse(is.na(v), "NA", as.character(v))), drop = TRUE)
summ <- rbind(do.call(rbind, lapply(split(raw, by_key(raw)), summ_one)),
              do.call(rbind, lapply(split(joint, by_key(joint)), summ_one)))
summ <- summ[order(summ$fun, summ$estimator, summ$target, summ$contrast,
                   summ$interval, summ$effect, summ$rho, summ$n, summ$arm,
                   summ$quantity), ]
rownames(summ) <- NULL
write.csv(summ, file.path(out_dir, sprintf("results-%d-%d-summary.csv",
                                           reps, B)), row.names = FALSE)
cat(sprintf("Done in %.1f min\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
