# Open calibration questions for the two-group Luo-Huang WRS G_rho* test
# (wc_logrank(), rho = 0 and 1), with wc_maxcombo_test() and wc_curve_test()
# (CvM, permutation) for context. See docs/small-sample-correction.md, "Open
# issues" item 2, and docs/roadmap.md section 5.1.
#
# Generator (all parts): renewal lognormal gaps given a subject frailty,
#   log Y_ij = log(10) + log(mult_arm) + F_i + e_ij,
#   F_i ~ N(0, s_f^2), e_ij ~ N(0, s_w^2), s_f^2 + s_w^2 = SIG2 = 1.25,
# so for every frailty SD s_f (<= sqrt(1.25)) a gap from a randomly chosen
# subject is marginally lognormal(log(10 mult), sqrt(1.25)): median 10 x mult.
# That marginal is the Wang-Chang (WC) gap-time survival estimand, so two arms
# with the same mult but different s_f have identical WC curves while their
# frailty spread, and hence the distribution of gap counts, differs.
# Observation window W_i ~ U(150, 250) x win_arm (about 11 gaps per subject at
# win = 1), independent of the gap process, so window length is independent
# censoring for the WC estimand; with frailty, the gap count is informative
# (short-gap subjects contribute more gaps), which WC handles by 1 / m_i*
# weighting. Optional epoch rounding: gaps are rounded UP to a grid of width
# `res` and window ends down to it (30-second epochs: res = 0.05 relative to a
# median of 10 is a 100-minute median; res = 0.5 and 1 are much coarser).
#
# Parts and cells (null reps 2000, alternative reps 1000 by default):
#  1  Non-exchangeable nulls (mult = 1 in both arms), 23 cells.
#     frail_*: frailty SD 0 vs 1 (frailty variance 0 vs 1; within SD
#       sqrt(1.25) vs 0.5), equal windows, allocations 14v14, 7v21, 14v42, both
#       orientations when unbalanced (A is always the first-listed arm).
#     win_*: window ratio 2:1 (either arm longer), no frailty (s_f = 0) and
#       with frailty SD 1 in both arms, same allocations.
#     both_*: 7v21 with the small arm having frailty SD 1 (big arm 0) and the
#       long window in either arm.
#     exch_*: exchangeable reference nulls (frailty 0 or 1 in both arms).
#  2  Discrete epochs: res in {none, 0.05, 0.5, 1}, frailty SD 0.55, n per
#     arm 14 and 30, null and mult_B = 1.25. 16 cells.
#  3  Power versus reference distribution: mult_B in {1 (null), 1.25, 1.5},
#     n per arm {10, 20, 50}, frailty SD {0, 0.55}. 18 cells. The summary
#     gives raw power and size-adjusted power (rejection when p is below the
#     5% quantile of p in the matching null cell).
#  check  Large-sample numerical check that the WC curves of the part-1 arm
#     designs agree with each other and with the lognormal truth
#     (marginal-check.csv).
#     Result (2000 subjects per design, frailty SD 0/0.55/1, window x1/x2):
#     WC estimate minus truth at the 10-90% quantiles was within -0.003 to
#     +0.014 everywhere (MC SE about 0.01 with frailty SD 1), so the arms of
#     every part-1 cell share one WC curve, although rows per subject range
#     from 12 (no frailty) to 29 (SD 1) and 59 (SD 1, double window).
#  summary  Combine every finished checkpoint into results-summary.csv.
#
# P-value columns per replicate
#   p_lr{0,1}_{jk,hc0,asy,perm}: wc_logrank(rho = 0/1) with inference =
#     "jackknife_df", "hc0_df", "asymptotic", "permutation" (B permutations).
#   p_maxcombo: wc_maxcombo_test(), default weights, permutation (B).
#   p_cvm: wc_curve_test(statistic = "cvm"), permutation (B).
#   (Context columns: parts 1-2 only, first 500 replicates of each cell; NA
#   otherwise, and the summary's na_ columns count them.)
# Also: nu_lr{0,1}_{jk,hc0} (effective df), mbar_A/mbar_B (rows per subject),
# n_events, n_times (distinct event times on the grid; ties = 1 - n_times /
# n_events).
#
# Ties: wc_logrank() builds its grid from sort(unique(completed gaps))
# (R/utils.R .event_grid), counts every tied event at the same grid time
# (.wrs_components, match() on the grid) with the left-continuous risk set
# I(Y >= t), and uses the Breslow/Nelson-Aalen increment dN / R with the
# product-limit weight (R/luo_huang.R). There is no Efron-type or discrete-time
# tie correction; censored gaps tied with an event time stay at risk at that
# time. wc_maxcombo_test()/wc_curve_test() share the same grid (.wcc_prep).
#
# Run from the package root:
#   Rscript data-raw/calibration-open-issues/simulate.R <part> [reps_null] [reps_alt] [B] [cores]
#   part in {1, 2, 3, check, summary}
# One cell only (HPC array task k within the part): SIM_CELL=k.
# Context tests: SIM_CONTEXT=0/1, SIM_CONTEXT_REPS (default 500); see below.
# Pilot timing (one replicate per cell): SIM_PILOT=1 Rscript ... <part> ...
# Output directory override (smoke runs): SIM_OUT=<dir>.
suppressPackageStartupMessages({
  pkgload::load_all(".", quiet = TRUE)
  library(parallel)
})
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)

args <- commandArgs(trailingOnly = TRUE)
part <- if (length(args) >= 1) args[1] else "summary"
reps_null <- if (length(args) >= 2) as.integer(args[2]) else 2000L
reps_alt <- if (length(args) >= 3) as.integer(args[3]) else 1000L
B <- if (length(args) >= 4) as.integer(args[4]) else 999L
cores <- if (length(args) >= 5) as.integer(args[5]) else 5L
# Context tests (MaxCombo, CvM) cost 10-40 s per replicate at B = 999 with
# about 100 subjects (versus about 1 s for all eight wc_logrank() calls), so
# by default they run in parts 1 and 2 only, on the first SIM_CONTEXT_REPS
# (500) replicates of each cell. SIM_CONTEXT=0/1 overrides the part default.
context <- if (nzchar(Sys.getenv("SIM_CONTEXT"))) {
  Sys.getenv("SIM_CONTEXT") == "1"
} else {
  part %in% c("1", "2")
}
context_reps <- as.integer(Sys.getenv("SIM_CONTEXT_REPS", "500"))
out_dir <- Sys.getenv("SIM_OUT", "data-raw/calibration-open-issues")
ck_dir <- file.path(out_dir, "checkpoints")
RNGkind("L'Ecuyer-CMRG")
seed0 <- 20261222L
SIG2 <- 1.25
MED <- 10

# ---------------------------------------------------------------- generator
gen_subject <- function(id, arm, frail_sd, mult, win, res) {
  within_sd <- sqrt(SIG2 - frail_sd^2)
  mu <- log(MED * mult) + rnorm(1, 0, frail_sd)
  end <- runif(1, 150, 250) * win
  if (!is.na(res)) end <- floor(end / res) * res
  gaps <- numeric(0)
  tot <- 0
  repeat {
    g <- exp(mu + rnorm(20L, 0, within_sd))
    if (!is.na(res)) g <- round(ceiling(g / res) * res, 10)
    cs <- tot + cumsum(g)
    hit <- which(cs >= end)
    if (length(hit)) {
      gaps <- c(gaps, g[seq_len(hit[1] - 1L)])
      break
    }
    gaps <- c(gaps, g)
    tot <- cs[20L]
  }
  last <- end - sum(gaps)
  if (!is.na(res)) last <- round(last, 10)
  data.frame(id = id, arm = arm, episode = seq_len(length(gaps) + 1L),
             gap = c(gaps, last), status = c(rep(1L, length(gaps)), 0L))
}

gen_data <- function(cl) {
  arms <- c(rep("A", cl$n_A), rep("B", cl$n_B))
  do.call(rbind, lapply(seq_along(arms), function(i) {
    a <- arms[i]
    gen_subject(i, a,
                frail_sd = if (a == "A") cl$frail_A else cl$frail_B,
                mult = if (a == "A") 1 else cl$mult_B,
                win = if (a == "A") cl$win_A else cl$win_B,
                res = cl$res)
  }))
}

# ---------------------------------------------------------------- cells
mk <- function(part, name, n_A, n_B, frail_A, frail_B, win_A = 1, win_B = 1,
               mult_B = 1, res = NA_real_) {
  data.frame(part = part, cell = name, n_A = n_A, n_B = n_B,
             frail_A = frail_A, frail_B = frail_B, win_A = win_A,
             win_B = win_B, mult_B = mult_B, res = res,
             stringsAsFactors = FALSE)
}
allocs <- list(c(14, 14), c(7, 21), c(21, 7), c(14, 42), c(42, 14))
alloc_tag <- function(a) sprintf("%dv%d", a[1], a[2])
p1 <- list()
# (a) unequal frailty spread (SD 0 vs 1), equal windows. A is the first arm,
# so A1B0 at 7v21 / 14v42 puts the large spread in the small arm (the known
# failure) and A0B1 puts it in the large arm. 14v14 needs one orientation.
p1[[1]] <- mk(1, "frail_A1B0_14v14", 14, 14, 1, 0)
for (a in allocs[c(2, 4)]) {
  p1[[length(p1) + 1]] <- mk(1, paste0("frail_A1B0_", alloc_tag(a)),
                             a[1], a[2], 1, 0)
  p1[[length(p1) + 1]] <- mk(1, paste0("frail_A0B1_", alloc_tag(a)),
                             a[1], a[2], 0, 1)
}
# (b) unequal windows (2:1), with and without frailty (SD 1 in both arms).
for (fs in c(0, 1)) {
  for (a in allocs) {
    if (identical(a, c(14, 14))) {
      p1[[length(p1) + 1]] <- mk(1, sprintf("win_A2B1_f%d_14v14", fs),
                                 14, 14, fs, fs, 2, 1)
      next
    }
    if (a[1] > a[2]) next
    p1[[length(p1) + 1]] <- mk(1, sprintf("win_A2B1_f%d_%s", fs, alloc_tag(a)),
                               a[1], a[2], fs, fs, 2, 1)
    p1[[length(p1) + 1]] <- mk(1, sprintf("win_A1B2_f%d_%s", fs, alloc_tag(a)),
                               a[1], a[2], fs, fs, 1, 2)
  }
}
# (a) x (b): small arm with the large frailty spread, long window in either arm.
p1[[length(p1) + 1]] <- mk(1, "both_A1B0_winA2_7v21", 7, 21, 1, 0, 2, 1)
p1[[length(p1) + 1]] <- mk(1, "both_A1B0_winB2_7v21", 7, 21, 1, 0, 1, 2)
# Exchangeable references.
for (fs in c(0, 1)) {
  for (a in allocs[c(1, 2, 4)]) {
    p1[[length(p1) + 1]] <- mk(1, sprintf("exch_f%d_%s", fs, alloc_tag(a)),
                               a[1], a[2], fs, fs)
  }
}
p1 <- do.call(rbind, p1)

p2 <- do.call(rbind, lapply(c(NA, 0.05, 0.5, 1), function(r) {
  do.call(rbind, lapply(c(14, 30), function(n) {
    do.call(rbind, lapply(c(1, 1.25), function(m) {
      mk(2, sprintf("epoch_%s_n%d_m%.2f", if (is.na(r)) "none" else r, n, m),
         n, n, 0.55, 0.55, mult_B = m, res = r)
    }))
  }))
}))

p3 <- do.call(rbind, lapply(c(0, 0.55), function(fs) {
  do.call(rbind, lapply(c(10, 20, 50), function(n) {
    do.call(rbind, lapply(c(1, 1.25, 1.5), function(m) {
      mk(3, sprintf("power_f%.2f_n%d_m%.2f", fs, n, m), n, n, fs, fs,
         mult_B = m)
    }))
  }))
}))

cells <- rbind(p1, p2, p3)
cells$null <- cells$mult_B == 1
cells$cell_id <- seq_len(nrow(cells))

# ---------------------------------------------------------------- tests
safe <- function(expr) tryCatch(suppressWarnings(expr), error = function(e) NULL)

one_rep <- function(cl, r) {
  set.seed(seed0 + 100000L * cl$cell_id + r)
  d <- gen_data(cl)
  out <- c(mbar_A = sum(d$arm == "A") / cl$n_A,
           mbar_B = sum(d$arm == "B") / cl$n_B,
           n_events = sum(d$status), n_times = length(unique(d$gap[d$status == 1])))
  for (rho in c(0, 1)) {
    for (inf in c("jackknife_df", "hc0_df", "asymptotic", "permutation")) {
      f <- safe(wc_logrank(d, group = "arm", episode = "episode", rho = rho,
                           inference = inf, B = B))
      tag <- c(jackknife_df = "jk", hc0_df = "hc0", asymptotic = "asy",
               permutation = "perm")[[inf]]
      out[sprintf("p_lr%d_%s", rho, tag)] <- if (is.null(f)) NA else f$p.value
      if (tag %in% c("jk", "hc0")) {
        out[sprintf("nu_lr%d_%s", rho, tag)] <- if (is.null(f)) NA else f$nu_hat
      }
    }
  }
  if (context && r <= context_reps) {
    f <- safe(wc_maxcombo_test(d, group = "arm", episode = "episode",
                               inference = "permutation", B = B))
    out["p_maxcombo"] <- if (is.null(f)) NA else f$p.value
    f <- safe(wc_curve_test(d, group = "arm", episode = "episode",
                            statistic = "cvm", inference = "permutation", B = B))
    out["p_cvm"] <- if (is.null(f)) NA else f$p.value
  } else if (context) {
    out[c("p_maxcombo", "p_cvm")] <- NA_real_
  }
  out
}

# ---------------------------------------------------------------- check
if (part == "check") {
  # WC curves at n = 2000 per arm for each part-1 arm design, gaps rounded up
  # to 0.05 to keep the subject x time matrix small (shift <= 0.05 vs median 10).
  designs <- unique(rbind(
    data.frame(frail = c(0, 1, 0, 1, 0.55), win = c(1, 1, 2, 2, 1))
  ))
  set.seed(seed0)
  tq <- qlnorm(c(0.1, 0.25, 0.5, 0.75, 0.9), log(MED), sqrt(SIG2))
  chk <- do.call(rbind, lapply(seq_len(nrow(designs)), function(k) {
    cl <- list(n_A = 2000, n_B = 0, frail_A = designs$frail[k], frail_B = 0,
               win_A = designs$win[k], win_B = 1, mult_B = 1, res = 0.05)
    d <- gen_data(cl)
    w <- wc_surv(d, episode = "episode")
    s_hat <- vapply(tq, function(t) {
      j <- findInterval(t, w$time)
      if (j == 0) 1 else w$surv[j]
    }, numeric(1))
    s_true <- plnorm(ceiling(tq / 0.05) * 0.05, log(MED), sqrt(SIG2),
                     lower.tail = FALSE)
    data.frame(frail_sd = designs$frail[k], win = designs$win[k],
               mbar = nrow(d) / 2000, t = round(tq, 2),
               S_true = round(s_true, 4), S_wc = round(s_hat, 4),
               diff = round(s_hat - s_true, 4))
  }))
  print(chk)
  write.csv(chk, file.path(out_dir, "marginal-check.csv"), row.names = FALSE)
  quit(save = "no")
}

# ---------------------------------------------------------------- summary
summarise_raw <- function(raw) {
  pcols <- grep("^p_", names(raw), value = TRUE)
  rows <- lapply(split(raw, raw$cell_id), function(s) {
    rej <- vapply(pcols, function(p) mean(s[[p]] <= 0.05, na.rm = TRUE), 0)
    nok <- vapply(pcols, function(p) sum(!is.na(s[[p]])), 0)
    data.frame(
      s[1, c("part", "cell", "n_A", "n_B", "frail_A", "frail_B", "win_A",
             "win_B", "mult_B", "res", "null")],
      reps = nrow(s), mbar_A = mean(s$mbar_A), mbar_B = mean(s$mbar_B),
      tie_frac = mean(1 - s$n_times / s$n_events),
      t(setNames(vapply(grep("^nu_", names(s), value = TRUE),
                        function(v) median(s[[v]], na.rm = TRUE), 0),
                 paste0("med_", grep("^nu_", names(s), value = TRUE)))),
      t(setNames(rej, sub("^p_", "rej_", pcols))),
      t(setNames(sqrt(rej * (1 - rej) / nok), sub("^p_", "se_", pcols))),
      t(setNames(nrow(s) - nok, sub("^p_", "na_", pcols))),
      cell_id = s$cell_id[1], check.names = FALSE, row.names = NULL
    )
  })
  summ <- do.call(rbind, rows)
  # Size-adjusted power: reject when p <= the 5% quantile of p in the
  # matching null cell (same part, n, frailty, windows, res; mult_B = 1).
  key <- function(x) paste(x$part, x$n_A, x$n_B, x$frail_A, x$frail_B,
                           x$win_A, x$win_B, x$res)
  for (p in pcols) summ[[sub("^p_", "adj_", p)]] <- NA_real_
  for (i in which(!summ$null)) {
    s_alt <- raw[raw$cell_id == summ$cell_id[i], ]
    nul <- raw[raw$null & key(raw) == key(summ[i, ]), ]
    if (!nrow(nul)) next
    for (p in pcols) {
      if (all(is.na(nul[[p]])) || all(is.na(s_alt[[p]]))) next
      q <- quantile(nul[[p]], 0.05, na.rm = TRUE, type = 1)
      # p-values are discrete (permutation grid); ties at q split the
      # difference so that the null rejection rate is 5%.
      at_q <- mean(nul[[p]] == q, na.rm = TRUE)
      below <- mean(nul[[p]] < q, na.rm = TRUE)
      gam <- if (at_q > 0) (0.05 - below) / at_q else 0
      summ[i, sub("^p_", "adj_", p)] <-
        mean(s_alt[[p]] < q, na.rm = TRUE) +
        gam * mean(s_alt[[p]] == q, na.rm = TRUE)
    }
  }
  summ
}

if (part == "summary") {
  fs <- list.files(ck_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(fs)) stop("No checkpoints in ", ck_dir)
  raw <- lapply(fs, readRDS)
  allc <- unique(unlist(lapply(raw, names)))
  raw <- do.call(rbind, lapply(raw, function(x) {
    x[setdiff(allc, names(x))] <- NA_real_
    x[allc]
  }))
  raw <- raw[order(raw$cell_id), ]
  summ <- summarise_raw(raw)
  saveRDS(raw, file.path(out_dir, "results-raw.rds"))
  write.csv(summ, file.path(out_dir, "results-summary.csv"), row.names = FALSE)
  missing <- setdiff(cells$cell, unique(raw$cell))
  if (length(missing)) cat("Cells not yet run:", paste(missing, collapse = ", "), "\n")
  cat(sprintf("Summarised %d cells (%d rows)\n", nrow(summ), nrow(raw)))
  quit(save = "no")
}

# ---------------------------------------------------------------- run
if (!part %in% c("1", "2", "3")) stop("part must be 1, 2, 3, check or summary")
run <- cells[cells$part == as.integer(part), ]
k <- Sys.getenv("SIM_CELL")
if (nzchar(k)) run <- run[as.integer(k), , drop = FALSE]
run$reps <- ifelse(run$null, reps_null, reps_alt)

if (identical(Sys.getenv("SIM_PILOT"), "1")) {
  for (g in seq_len(nrow(run))) {
    tt <- system.time(r <- one_rep(run[g, ], 1L))
    cat(sprintf("%-26s %6.1fs mbar=%.1f/%.1f times=%d/%d p_lr0_jk=%.3f p_lr0_perm=%.3f\n",
                run$cell[g], tt[["elapsed"]], r[["mbar_A"]], r[["mbar_B"]],
                as.integer(r[["n_times"]]), as.integer(r[["n_events"]]),
                r[["p_lr0_jk"]], r[["p_lr0_perm"]]))
  }
  quit(save = "no")
}

cat(sprintf("part %s: reps = %d/%d, B = %d, cores = %d, cells = %d, context = %s\n",
            part, reps_null, reps_alt, B, cores, nrow(run), context))
dir.create(ck_dir, showWarnings = FALSE, recursive = TRUE)
t_start <- Sys.time()
for (g in seq_len(nrow(run))) {
  cl <- run[g, ]
  ck <- file.path(ck_dir, sprintf("%s-%d-%d.rds", cl$cell, cl$reps, B))
  if (file.exists(ck)) next
  res <- mclapply(seq_len(cl$reps), function(r) {
    tryCatch(one_rep(cl, r), error = function(e) NULL)
  }, mc.cores = cores)
  ok <- !vapply(res, function(x) is.null(x) || inherits(x, "try-error"), TRUE)
  mat <- do.call(rbind, res[ok])
  out <- cbind(cl[rep(1, nrow(mat)), ], as.data.frame(mat), row.names = NULL)
  saveRDS(out, ck)
  cat(sprintf("[%s] %s: %d ok, %d failed\n", format(Sys.time(), "%H:%M:%S"),
              cl$cell, nrow(mat), sum(!ok)))
}
cat(sprintf("Done in %.1f min. Combine with: Rscript data-raw/calibration-open-issues/simulate.R summary\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
