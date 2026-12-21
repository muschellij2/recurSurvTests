# Size and power of the Wang-Chang (WC) gap-time comparisons under dense
# recurrent-event data structures not covered by the earlier simulations
# (roadmap section 5.1).
#
# Tests (all compare WC marginal gap-time survival between two arms):
#   lh_jk      wc_logrank(), Luo-Huang G_rho* score, default inference
#              ("jackknife_df"); rho = 0 unless the column says rho1
#   lh_perm    wc_logrank(inference = "permutation", B)
#   maxcombo   wc_maxcombo_test() (default weights, permutation, B)
#   rmst_<tau> wc_rmst_test() at the stated tau (permutation, B)
#   cvm / ks   wc_curve_test(statistic = "cvm" / "ks") (permutation, B)
# Every p-value column is p_<analysis>_<test>; the summary reports the
# rejection rate at 0.05 (rej_*), its Monte Carlo SE (se_*) and the number of
# failed tests (na_*).
#
# Parts (choose one on the command line):
#   drift_window  Non-stationary gaps (log-gap scale drifts linearly with
#                 elapsed time since window start) crossed with unequal
#                 recording windows by arm (arm B window = ratio x arm A).
#                 Identical process in both arms: every cell is a null.
#                 Extra column: wc_logrank() after wc_truncate_window(
#                 "common") (all subjects cut at the shortest follow-up).
#   alternating   Alternating sleep/wake renewal process on a 30-s epoch
#                 grid, bouts defined as in newcastle_bouts (sleep onset to
#                 final awakening; awakening = >= 2 wake epochs; single wake
#                 epochs join the sleep bout). Structural first sleep bout
#                 (scale x first_mult). Sleep bouts analysed. Scenarios:
#                 null (same process), null_frag (arm B wake bouts 1.5x
#                 longer, sleep process unchanged: fewer bouts per night),
#                 alt (arm B sleep bouts 1.25x longer). Analyses: all bouts,
#                 drop the first bout, drop the last completed bout (recoded
#                 as the censored final gap, which WC then ignores), drop both.
#   heavy_tail    Wake bouts = 1 + Y, Y a 50/50 splice of a body below the
#                 median m (m U) and a Pareto tail above it
#                 (m V^(-1/alpha)): the median is 1 + m in both arms and only
#                 the tail index differs. Null alpha_B = 1.5; alternatives
#                 alpha_B = 1.2, 1.0 (heavier tail). rho = 0 vs 1, RMST at
#                 tau = 5 and 30 min, CvM and KS curve tests.
#   terminal      Gap renewal process with subject frailty u; a terminal
#                 event (death) with hazard lambda0 x HR_arm x u^(-gamma)
#                 ends follow-up (frail subjects, with short gaps, die
#                 sooner when gamma > 0). Same gap process both arms: null.
#                 Vary gamma (0, 1, 2) and the arm B death hazard ratio (1, 3).
#   multi_night   2-3 nights per subject; gap scale = subject frailty x
#                 night effect (lognormal, SD sd_night). Analyses: pooled
#                 (all nights concatenated as one subject history: completed
#                 gaps of every night plus the final censored gap of the last
#                 night, episodes numbered across nights; the package needs
#                 exactly one censored row, the last), night (each night its
#                 own "subject": ignores clustering), one (one random night
#                 per subject). Null and gap scale x1.25 in arm B.
#
# Gap times are in minutes and, as in PSG scoring, completed gaps are rounded
# up to the 30-s epoch grid (parts drift_window, heavy_tail, multi_night,
# alternating). Arms have n = 30 subjects each.
#
# Usage (from the package root):
#   Rscript data-raw/dense-structures/simulate.R <part> [reps_null] [reps_alt] [B] [cores]
#   defaults: 1000 500 999, cores = SLURM_CPUS_PER_TASK or 5.
# SIM_CELL=k runs only cell k of the part and saves it to <part>/cells/;
# without SIM_CELL every missing cell is computed, then all are combined into
# <part>/results-<reps_null>-<reps_alt>-<B>-{raw.rds,summary.csv}.
# Pilot timing (one replicate per cell, then exits; SIM_PILOT_CELLS=1,5
# restricts it to some cells):
#   SIM_PILOT=1 Rscript data-raw/dense-structures/simulate.R <part> 1 1 999 1
# On JHPCE: data-raw/dense-structures/simulate.sbatch (one task per part x cell).
suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)
source("data-raw/sim-progress.R")

parts <- c("drift_window", "alternating", "heavy_tail", "terminal",
           "multi_night")
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || !args[1] %in% parts) {
  stop("First argument must be one of: ", paste(parts, collapse = ", "))
}
part <- args[1]
reps_null <- if (length(args) >= 2) as.integer(args[2]) else 1000L
reps_alt <- if (length(args) >= 3) as.integer(args[3]) else 500L
B <- if (length(args) >= 4) as.integer(args[4]) else 999L
cores <- if (length(args) >= 5) as.integer(args[5]) else
  as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "5"))
seed <- 20261221L
n_arm <- 30L
epoch <- 0.5
out_dir <- file.path("data-raw", "dense-structures", part)
RNGkind("L'Ecuyer-CMRG")

# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------
on_grid <- function(x) pmax(epoch, ceiling(x / epoch) * epoch)

# Renewal history censored at window W; draw(s) gives the next gap that
# starts at elapsed time s.
renewal <- function(W, draw) {
  tot <- 0
  g <- numeric()
  repeat {
    y <- draw(tot)
    if (tot + y >= W) {
      g <- c(g, W - tot)
      break
    }
    g <- c(g, y)
    tot <- tot + y
  }
  g
}

long <- function(id, arm, g, ...) {
  data.frame(id = id, arm = arm, episode = seq_along(g), gap = g,
             status = c(rep(1L, length(g) - 1L), 0L), ..., row.names = NULL)
}

safe_p <- function(expr) {
  r <- tryCatch(suppressWarnings(expr), error = function(e) NULL)
  if (is.null(r) || is.null(r$p.value)) NA_real_ else as.numeric(r$p.value)
}

# The test suite; `which` selects tests, rmst_tau names the RMST horizons.
suite <- function(d, which, rmst_tau = numeric(), rho1 = FALSE) {
  out <- c()
  if ("lh_jk" %in% which)
    out["lh_jk"] <- safe_p(wc_logrank(d, "arm", episode = "episode"))
  if ("lh_perm" %in% which)
    out["lh_perm"] <- safe_p(wc_logrank(d, "arm", episode = "episode",
                                        inference = "permutation", B = B))
  if (rho1) {
    out["lh_jk_rho1"] <- safe_p(wc_logrank(d, "arm", episode = "episode",
                                           rho = 1))
    out["lh_perm_rho1"] <- safe_p(wc_logrank(d, "arm", episode = "episode",
                                             rho = 1, inference = "permutation",
                                             B = B))
  }
  if ("maxcombo" %in% which)
    out["maxcombo"] <- safe_p(wc_maxcombo_test(d, "arm", episode = "episode",
                                               B = B))
  for (tau in rmst_tau)
    out[sprintf("rmst_%g", tau)] <- safe_p(wc_rmst_test(d, "arm", tau = tau,
                                                        episode = "episode",
                                                        B = B))
  if ("cvm" %in% which)
    out["cvm"] <- safe_p(wc_curve_test(d, "arm", episode = "episode", B = B))
  if ("ks" %in% which)
    out["ks"] <- safe_p(wc_curve_test(d, "arm", episode = "episode",
                                      statistic = "ks", B = B))
  out
}
all_tests <- c("lh_jk", "lh_perm", "maxcombo", "cvm")

# Mean completed gaps per subject in each arm.
mbar <- function(d) {
  ev <- tapply(d$status, d$id, sum)
  arm <- tapply(as.character(d$arm), d$id, `[`, 1)
  c(mbar_A = mean(ev[arm == "A"]), mbar_B = mean(ev[arm == "B"]))
}

with_prefix <- function(x, pre) setNames(x, paste0("p_", pre, "_", names(x)))

# ---------------------------------------------------------------------------
# Part 1: drift x recording window
# ---------------------------------------------------------------------------
# Gap starting at elapsed minute s: lognormal, median 2 u exp(drift s / 480),
# sdlog 0.9 (the tod.R pilot); drift is the log change in median gap over
# 8 hours (log 2 = moderate, log 3 = strong, as in tod.R). Arm A windows
# U(360, 420) min; arm B windows ratio x U(360, 420).
gen_drift_window <- function(g) {
  u <- stats::rlnorm(2L * n_arm, 0, g$frailty_sd)
  arm <- rep(c("A", "B"), each = n_arm)
  W <- stats::runif(2L * n_arm, 360, 420) * ifelse(arm == "B", g$ratio, 1)
  W <- round(W / epoch) * epoch
  do.call(rbind, lapply(seq_along(arm), function(i) {
    long(i, arm[i], renewal(W[i], function(s)
      on_grid(stats::rlnorm(1, log(2 * u[i]) + g$drift * s / 480, 0.9))))
  }))
}
rep_drift_window <- function(g) {
  d <- gen_drift_window(g)
  dt <- wc_truncate_window(d, "common", episode = "episode")
  c(mbar(d), window = attr(dt, "window"),
    with_prefix(suite(d, all_tests, rmst_tau = c(5, 15)), "all"),
    p_trunc_lh_jk = safe_p(wc_logrank(dt, "arm", episode = "episode")))
}
cells_drift_window <- function() {
  x <- expand.grid(drift = c(0, log(2), log(3)), ratio = c(1, 1.5, 2),
                   frailty_sd = c(0, 0.5))
  x$null <- TRUE
  x
}

# ---------------------------------------------------------------------------
# Part 2: alternating sleep/wake renewal with a data-defined window
# ---------------------------------------------------------------------------
# Epoch-level hypnogram (TRUE = sleep) of a recording of R epochs: sleep-onset
# latency (wake), then alternating sleep bouts (lognormal, median 8 u min,
# sdlog 1; the first x first_mult; median 8 gives about 18 bouts per night,
# close to the 20 of newcastle_bouts) and wake periods (brief one-epoch arousals
# with probability 0.3, which the >= 2 epoch rule merges into sleep;
# otherwise 2 + lognormal(median 3 x wake_mult min, sdlog 0.8) epochs).
hypnogram <- function(R, u, sleep_mult, wake_mult, first_mult) {
  lat <- max(2L, ceiling(stats::rlnorm(1, log(15), 0.7) / epoch))
  runs <- lat
  vals <- FALSE
  tot <- lat
  first <- TRUE
  while (tot < R) {
    s <- max(1L, ceiling(stats::rlnorm(1, log(8 * u * sleep_mult *
                                                (if (first) first_mult else 1)),
                                        1) / epoch))
    first <- FALSE
    w <- if (stats::runif(1) < 0.3) 1L else
      2L + floor(stats::rlnorm(1, log(3 * wake_mult), 0.8) / epoch)
    runs <- c(runs, s, w)
    vals <- c(vals, TRUE, FALSE)
    tot <- tot + s + w
  }
  inverse.rle(structure(list(lengths = runs, values = vals), class = "rle"))[
    seq_len(R)]
}

# Bout rule of data-raw/newcastle/make_newcastle.R (make_bouts()).
psg_bouts <- function(s) {
  on <- which(s)
  first <- min(on)
  last <- max(on)
  r <- rle(s[first:last])
  r$values[!r$values & r$lengths < 2L] <- TRUE
  r <- rle(inverse.rle(r))
  gap <- r$lengths[r$values] * epoch
  k <- length(gap)
  last_event <- length(s) - last >= 2L
  status <- c(rep(1L, k - 1L), as.integer(last_event))
  if (last_event) {
    gap <- c(gap, 0)
    status <- c(status, 0L)
  }
  data.frame(episode = seq_along(gap), gap = gap, status = status)
}

gen_alternating <- function(g) {
  arm <- rep(c("A", "B"), each = n_arm)
  u <- stats::rlnorm(2L * n_arm, 0, 0.4)
  R <- round(stats::runif(2L * n_arm, 420, 560) / epoch)
  do.call(rbind, lapply(seq_along(arm), function(i) {
    b <- arm[i] == "B"
    s <- hypnogram(R[i], u[i],
                   sleep_mult = if (b && g$scenario == "alt") 1.25 else 1,
                   wake_mult = if (b && g$scenario == "null_frag") 1.5 else 1,
                   first_mult = g$first_mult)
    cbind(id = i, arm = arm[i], psg_bouts(s))
  }))
}

# Recode one subject's bouts. drop_first removes the first bout; drop_last
# recodes the last completed bout before a zero-length closing row as the
# censored final gap (the WC estimators then leave it out).
recode_bouts <- function(z, drop_first, drop_last) {
  if (drop_last && nrow(z) >= 2L && z$gap[nrow(z)] == 0) {
    z <- z[-nrow(z), ]
    z$status[nrow(z)] <- 0L
  }
  if (drop_first) {
    z <- z[-1L, ]
    if (!nrow(z)) return(NULL)
  }
  z$episode <- seq_len(nrow(z))
  z
}
recode_all <- function(d, drop_first, drop_last) {
  out <- do.call(rbind, lapply(split(d, d$id), recode_bouts, drop_first,
                               drop_last))
  rownames(out) <- NULL
  out
}

rep_alternating <- function(g) {
  d <- gen_alternating(g)
  first_A <- mean(d$gap[d$episode == 1 & d$arm == "A"])
  c(mbar(d), first_bout_A = first_A,
    with_prefix(suite(d, all_tests, rmst_tau = 30), "all"),
    with_prefix(suite(recode_all(d, TRUE, FALSE), c("lh_jk", "lh_perm", "cvm"),
                      rmst_tau = 30), "nofirst"),
    with_prefix(suite(recode_all(d, FALSE, TRUE), c("lh_jk", "lh_perm", "cvm"),
                      rmst_tau = 30), "nolast"),
    with_prefix(suite(recode_all(d, TRUE, TRUE), c("lh_jk", "lh_perm", "cvm"),
                      rmst_tau = 30), "neither"))
}
cells_alternating <- function() {
  x <- expand.grid(scenario = c("null", "null_frag", "alt"),
                   first_mult = c(1, 2.5), stringsAsFactors = FALSE)
  x$null <- x$scenario != "alt"
  x
}

# ---------------------------------------------------------------------------
# Part 3: heavy-tailed wake bouts, tail-only shift
# ---------------------------------------------------------------------------
# Wake bout = 1 + Y; with probability 1/2 Y = m U (body, below m), otherwise
# Y = m V^(-1/alpha) (Pareto tail above m), U, V ~ U(0, 1), m = 2 u. The
# median is 1 + m whatever alpha. Window: total wake time U(90, 150) min.
gen_heavy_tail <- function(g) {
  arm <- rep(c("A", "B"), each = n_arm)
  u <- stats::rlnorm(2L * n_arm, 0, g$frailty_sd)
  W <- round(stats::runif(2L * n_arm, 90, 150) / epoch) * epoch
  do.call(rbind, lapply(seq_along(arm), function(i) {
    alpha <- if (arm[i] == "B") g$alpha_B else 1.5
    m <- 2 * u[i]
    long(i, arm[i], renewal(W[i], function(s) {
      y <- if (stats::runif(1) < 0.5) m * stats::runif(1) else
        m * stats::runif(1)^(-1 / alpha)
      on_grid(1 + y)
    }))
  }))
}
rep_heavy_tail <- function(g) {
  d <- gen_heavy_tail(g)
  c(mbar(d), with_prefix(suite(d, c(all_tests, "ks"), rmst_tau = c(5, 30),
                               rho1 = TRUE), "all"))
}
cells_heavy_tail <- function() {
  x <- expand.grid(alpha_B = c(1.5, 1.2, 1.0), frailty_sd = c(0, 0.4))
  x$null <- x$alpha_B == 1.5
  x
}

# ---------------------------------------------------------------------------
# Part 4: terminal event correlated with frailty
# ---------------------------------------------------------------------------
# Time unit days, recorded on a whole-day grid (continuous times made each
# permutation test about 10x slower). Gaps lognormal, median 15 u, sdlog 0.8,
# rounded up to whole days; u ~ lognormal(0, 0.6); administrative end
# U(300, 430) days; follow-up = min(death, end), rounded up to a whole day.
# Death hazard lambda0 HR u^(-gamma), HR = 1 in arm A; lambda0 gives about
# 30% deaths by day 365 in arm A.
gen_terminal <- function(g) {
  arm <- rep(c("A", "B"), each = n_arm)
  sdu <- 0.6
  u <- stats::rlnorm(2L * n_arm, 0, sdu)
  lambda0 <- -log(0.7) / 365 / exp(g$gamma^2 * sdu^2 / 2)
  haz <- lambda0 * ifelse(arm == "B", g$hr, 1) * u^(-g$gamma)
  death <- stats::rexp(2L * n_arm, haz)
  end <- stats::runif(2L * n_arm, 300, 430)
  W <- ceiling(pmin(death, end))
  do.call(rbind, lapply(seq_along(arm), function(i) {
    long(i, arm[i], renewal(W[i], function(s)
      max(1, ceiling(stats::rlnorm(1, log(15 * u[i]), 0.8)))),
      died = as.integer(death[i] < end[i]))
  }))
}
rep_terminal <- function(g) {
  d <- gen_terminal(g)
  dead <- tapply(d$died, d$id, `[`, 1)
  arm <- tapply(d$arm, d$id, `[`, 1)
  c(mbar(d), died_A = mean(dead[arm == "A"]), died_B = mean(dead[arm == "B"]),
    with_prefix(suite(d, all_tests, rmst_tau = c(15, 45)), "all"))
}
cells_terminal <- function() {
  x <- expand.grid(gamma = c(0, 1, 2), hr = c(1, 3))
  x$null <- TRUE
  x
}

# ---------------------------------------------------------------------------
# Part 5: multiple nights per subject
# ---------------------------------------------------------------------------
# Night of a PSG visit as in psg-validation-simulations.R (recording
# lognormal(log 565, 0.23) clipped to [420, 800] min); gaps lognormal,
# median 3.6 u v mult, sdlog 1.1; u ~ lognormal(0, 0.55) subject frailty,
# v ~ lognormal(0, sd_night) night effect; 2 or 3 nights (equal chance).
gen_multi_night <- function(g) {
  arm <- rep(c("A", "B"), each = n_arm)
  u <- stats::rlnorm(2L * n_arm, 0, 0.55)
  nights <- sample(2:3, 2L * n_arm, replace = TRUE)
  do.call(rbind, lapply(seq_along(arm), function(i) {
    mult <- if (arm[i] == "B") g$mult else 1
    do.call(rbind, lapply(seq_len(nights[i]), function(k) {
      v <- stats::rlnorm(1, 0, g$sd_night)
      R <- round(pmin(800, pmax(420, stats::rlnorm(1, log(565), 0.23))) /
                   epoch) * epoch
      long(i, arm[i], renewal(R, function(s)
        on_grid(stats::rlnorm(1, log(3.6 * u[i] * v * mult), 1.1))),
        night = k)
    }))
  }))
}
# (a) pooled: one history per subject; intermediate nights keep only their
# completed gaps, the last night keeps its censored final gap.
pool_nights <- function(d) {
  out <- do.call(rbind, lapply(split(d, d$id), function(z) {
    last <- max(z$night)
    z <- z[z$status == 1L | z$night == last, ]
    z$episode <- seq_len(nrow(z))
    z
  }))
  rownames(out) <- NULL
  out
}
# (b) each night its own "subject".
night_ids <- function(d) {
  d$id <- match(paste(d$id, d$night), unique(paste(d$id, d$night)))
  d
}
# (c) one random night per subject.
one_night <- function(d) {
  pick <- tapply(d$night, d$id, function(n) sample(unique(n), 1L))
  d[d$night == pick[as.character(d$id)], ]
}
rep_multi_night <- function(g) {
  d <- gen_multi_night(g)
  tests <- c("lh_jk", "lh_perm", "maxcombo", "cvm")
  c(mbar(pool_nights(d)),
    with_prefix(suite(pool_nights(d), tests, rmst_tau = 10), "pooled"),
    with_prefix(suite(night_ids(d), tests, rmst_tau = 10), "night"),
    with_prefix(suite(one_night(d), tests, rmst_tau = 10), "one"))
}
cells_multi_night <- function() {
  x <- expand.grid(mult = c(1, 1.25), sd_night = c(0.25, 0.5))
  x$null <- x$mult == 1
  x
}

# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------
cells <- get(paste0("cells_", part))()
cells$cell <- seq_len(nrow(cells))
cells$reps <- ifelse(cells$null, reps_null, reps_alt)
one_rep <- get(paste0("rep_", part))
part_id <- match(part, parts)

run_one <- function(r, k) {
  set.seed(seed + 1e7 * part_id + 1e5 * k + r)
  c(rep = r, one_rep(cells[k, ]))
}

if (identical(Sys.getenv("SIM_PILOT"), "1")) {
  pc <- Sys.getenv("SIM_PILOT_CELLS", "")
  pc <- if (nzchar(pc)) as.integer(strsplit(pc, ",")[[1]]) else
    seq_len(nrow(cells))
  for (k in pc) {
    tt <- system.time(z <- run_one(1L, k))
    p <- z[grep("^p_", names(z))]
    cat(sprintf("%s cell %d (%s): %.1fs  %s\n", part, k,
                paste(names(cells)[seq_len(ncol(cells) - 3L)],
                      unlist(cells[k, seq_len(ncol(cells) - 3L)]), sep = "=",
                      collapse = " "),
                tt[["elapsed"]],
                paste(sprintf("%s=%.3f", sub("^p_", "", names(p)), p),
                      collapse = " ")))
    m <- z[grep("^mbar", names(z))]
    cat("   ", paste(sprintf("%s=%.1f", names(m), m), collapse = " "), "\n")
  }
  quit(save = "no")
}

sim_header(paste0("dense-structures/", part),
           list(reps_null = reps_null, reps_alt = reps_alt, B = B,
                cores = cores, seed = seed))
tag <- sprintf("%d-%d-%d", reps_null, reps_alt, B)
cell_dir <- file.path(out_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE, recursive = TRUE)
cell_file <- function(k) file.path(cell_dir, sprintf("cell-%02d-%s.rds", k, tag))
only <- Sys.getenv("SIM_CELL", "")
run_cells <- if (nzchar(only)) as.integer(only) else seq_len(nrow(cells))
for (k in run_cells) {
  if (file.exists(cell_file(k))) next
  res <- sim_lapply(seq_len(cells$reps[k]), run_one, k = k, cores = cores,
                    label = sprintf("%s cell %d", part, k),
                    checkpoint = file.path(cell_dir,
                                           sprintf("ck-%02d-%s.rds", k, tag)))
  ok <- sim_ok(res)
  mat <- as.data.frame(do.call(rbind, ok))
  saveRDS(cbind(cells[rep(k, nrow(mat)), ], mat, row.names = NULL),
          cell_file(k))
  sim_log(sprintf("%s cell %d: %d ok, %d failed", part, k, nrow(mat),
                  length(res) - length(ok)))
}
if (nzchar(only)) quit(save = "no")

raw <- do.call(rbind, lapply(seq_len(nrow(cells)), function(k) readRDS(cell_file(k))))
saveRDS(raw, file.path(out_dir, sprintf("results-%s-raw.rds", tag)))
pcols <- grep("^p_", names(raw), value = TRUE)
dcols <- setdiff(names(raw), c(names(cells), "rep", pcols))
summ <- do.call(rbind, lapply(split(raw, raw$cell), function(s) {
  rej <- vapply(pcols, function(p) mean(s[[p]] <= 0.05, na.rm = TRUE), 1)
  nok <- vapply(pcols, function(p) sum(!is.na(s[[p]])), 1)
  data.frame(
    s[1, setdiff(names(cells), "reps"), drop = FALSE], reps = nrow(s),
    t(colMeans(s[dcols], na.rm = TRUE)),
    t(setNames(rej, sub("^p_", "rej_", pcols))),
    t(setNames(sqrt(rej * (1 - rej) / nok), sub("^p_", "se_", pcols))),
    t(setNames(nrow(s) - nok, sub("^p_", "na_", pcols))),
    check.names = FALSE, row.names = NULL
  )
}))
write.csv(summ, file.path(out_dir, sprintf("results-%s-summary.csv", tag)),
          row.names = FALSE)
print(summ[, c(setdiff(names(cells), "reps"), "reps",
               grep("^rej_", names(summ), value = TRUE))])
sim_log("done")
