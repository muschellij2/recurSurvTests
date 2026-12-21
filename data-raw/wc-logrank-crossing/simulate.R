# Crossing and delayed gap-time effects: power of the WC comparison tests when
# one directional effect is a poor summary.
#
# Why: the earlier power studies (data-raw/wc-logrank-power,
# data-raw/wc-compare-validation) used proportional shifts of the whole gap
# distribution or a stretch of its upper tail only. Here arm B has shorter
# early gaps and longer late gaps, with the WC survival curves crossing at a
# chosen percentile.
#
# Design: two arms of n subjects each. Arm A gaps are
#   L = log T = 2 + a_i + e_ij, a_i ~ N(0, 0.5), e_ij ~ N(0, 0.5),
# so the WC target is log-normal(2, 1). Arm B transforms the same draw:
#   cross:   L_B = c + s (L - c), c = 2 + qnorm(p_cross),
#            curves cross at the p_cross percentile of arm A;
#   delayed: L_B = L for L <= c, c + s (L - c) above (no early difference;
#            longer late gaps only), c at the median.
#   s = 1 is the null. s in {1.3, 1.6}; p_cross in {0.25, 0.5, 0.75}.
# Follow-up C_i ~ Uniform(20, 60) (about 5 gaps per subject).
# Tests (5% level): wc_logrank rho = 0 and rho = 1 (jackknife_df),
#   wc_maxcombo_test, wc_curve_test (Cramer-von Mises) and wc_rmst_test
#   (tau = 20, the 90th percentile of arm A's gaps truncated at the shortest
#   follow-up), all three by permutation with B draws.
#
# Usage (from the package root):
#   Rscript data-raw/wc-logrank-crossing/simulate.R [reps] [B] [cores]
# On JHPCE, data-raw/wc-logrank-crossing/simulation.sbatch runs one cell per
# array task (SIM_CELL = task id) and saves it to cells/; rerunning the script
# without SIM_CELL then combines the saved cells into the raw and summary
# files (it stops and lists missing tasks; SIM_RUN_MISSING=1 computes them
# in that process). SIM_SUMMARY_ONLY=1 rebuilds the summary CSV from the
# committed raw file. There are 18 cells. An n = 50 cell takes about 9
# CPU-hours with B = 999 and an n = 100 cell several times that (the
# permutation curve and restricted-mean tests dominate).
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("data-raw/sim-progress.R")
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0,
        recurSurvTests.perm_warn_n = Inf)

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 1000L
B <- if (length(args) >= 2) as.integer(args[2]) else 999L
cores <- if (length(args) >= 3) as.integer(args[3]) else
  as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "5"))
seed <- 20261223L
out_dir <- file.path("data-raw", "wc-logrank-crossing")
tau_rmst <- 20

cells <- rbind(
  data.frame(shape = "null", s = 1, p_cross = 0.5),
  expand.grid(shape = "cross", s = c(1.3, 1.6), p_cross = c(0.25, 0.5, 0.75),
              stringsAsFactors = FALSE),
  data.frame(shape = "delayed", s = c(1.3, 1.6), p_cross = 0.5)
)
cells <- merge(cells, data.frame(n = c(50L, 100L)))
cells$cell <- sprintf("%s_s%.1f_p%.2f_n%03d", cells$shape, cells$s,
                      cells$p_cross, cells$n)

transform_b <- function(L, g) {
  c0 <- 2 + stats::qnorm(g$p_cross)
  if (g$shape == "delayed") ifelse(L <= c0, L, c0 + g$s * (L - c0))
  else c0 + g$s * (L - c0)
}

gen_data <- function(g) {
  arm <- rep(c("A", "B"), each = g$n)
  N <- 2 * g$n
  a <- stats::rnorm(N, 0, sqrt(0.5))
  cc <- stats::runif(N, 20, 60)
  do.call(rbind, lapply(seq_len(N), function(i) {
    gg <- numeric(0)
    tot <- 0
    repeat {
      L <- 2 + a[i] + stats::rnorm(1, 0, sqrt(0.5))
      if (arm[i] == "B") L <- transform_b(L, g)
      y <- exp(L)
      if (tot + y > cc[i]) break
      gg <- c(gg, y)
      tot <- tot + y
    }
    k <- length(gg)
    data.frame(id = i, arm = arm[i], episode = seq_len(k + 1),
               gap = c(gg, cc[i] - tot), status = c(rep(1L, k), 0L))
  }))
}

one_rep <- function(r, k) {
  g <- cells[k, ]
  set.seed(seed + 1e6 * k + r)
  d <- gen_data(g)
  data.frame(
    cell = g$cell, rep = r, mbar = nrow(d) / (2 * g$n),
    p_lr0 = wc_logrank(d, "arm", episode = "episode", rho = 0)$p.value,
    p_lr1 = wc_logrank(d, "arm", episode = "episode", rho = 1)$p.value,
    p_maxcombo = wc_maxcombo_test(d, "arm", episode = "episode", B = B)$p.value,
    p_cvm = wc_curve_test(d, "arm", episode = "episode", B = B)$p.value,
    p_rmst = wc_rmst_test(d, "arm", tau = tau_rmst, episode = "episode",
                          B = B)$p.value
  )
}

if (identical(Sys.getenv("WC_PILOT"), "1")) {
  for (k in seq_len(nrow(cells))) {
    tt <- system.time(z <- one_rep(1, k))
    cat(sprintf("%-26s %.2fs mbar=%.1f\n", cells$cell[k], tt[["elapsed"]], z$mbar))
  }
  quit(save = "no")
}

sim_header("wc-logrank-crossing", list(reps = reps, B = B, cores = cores,
                                       seed = seed))
tag <- sprintf("results-%d-%d", reps, B)
cell_dir <- file.path(out_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE)
raw_file <- file.path(out_dir, paste0(tag, "-raw.rds"))
if (identical(Sys.getenv("SIM_SUMMARY_ONLY"), "1")) {
  # Rebuild the summary from the committed raw file (no cells/ needed).
  res <- readRDS(raw_file)
} else {
  only <- Sys.getenv("SIM_CELL", "")
  run_cells <- if (nzchar(only)) as.integer(only) else seq_len(nrow(cells))
  # A combine run (no SIM_CELL) must not silently compute missing cells on one
  # core: list them and stop unless SIM_RUN_MISSING=1.
  missing <- run_cells[!file.exists(file.path(
    cell_dir, sprintf("%s-%s.rds", cells$cell[run_cells], tag)))]
  if (!nzchar(only) && length(missing) && Sys.getenv("SIM_RUN_MISSING") != "1") {
    stop("Cells not yet computed: tasks ", paste(missing, collapse = ","),
         ". Submit them with\n  sbatch --array=", paste(missing, collapse = ","),
         " data-raw/wc-logrank-crossing/simulation.sbatch\nor set SIM_RUN_MISSING=1.")
  }
  res <- list()
  for (k in run_cells) {
    cell_file <- file.path(cell_dir, sprintf("%s-%s.rds", cells$cell[k], tag))
    if (file.exists(cell_file)) {
      res[[k]] <- readRDS(cell_file)
      next
    }
    z <- sim_lapply(seq_len(reps), one_rep, k = k, cores = cores,
                    label = cells$cell[k],
                    checkpoint = file.path(out_dir, "checkpoints",
                                           sprintf("%s-%s.rds", cells$cell[k], tag)))
    ok <- sim_ok(z)
    if (length(ok) < length(z)) {
      sim_log(cells$cell[k], ": dropped ", length(z) - length(ok), " failed replicate(s)")
    }
    res[[k]] <- do.call(rbind, ok)
    saveRDS(res[[k]], cell_file)
  }
  if (nzchar(only)) {
    sim_log("cell ", only, " saved to ", cell_dir)
    quit(save = "no")
  }
  res <- merge(do.call(rbind, res), cells, by = "cell")
  saveRDS(res, raw_file)
}

rr <- function(p) { p <- p[is.finite(p)]; 100 * mean(p < 0.05) }
# p-value columns only: p_cross is a design parameter, not a test.
pcols <- setdiff(grep("^p_", names(res), value = TRUE), "p_cross")
summ <- do.call(rbind, lapply(split(res, res$cell), function(z) {
  data.frame(shape = z$shape[1], s = z$s[1], p_cross = z$p_cross[1],
             n = z$n[1], reps = nrow(z), mbar = mean(z$mbar),
             t(setNames(vapply(pcols, function(p) rr(z[[p]]), numeric(1)),
                        sub("^p_", "rej_", pcols))))
}))
summ <- summ[order(match(summ$shape, c("null", "cross", "delayed")), summ$s,
                   summ$p_cross, summ$n), ]
rownames(summ) <- NULL
# Rejection percentages at 5%; MC SE about 0.7 at 5% and 1.6 at 50% (1000 reps).
utils::write.csv(summ, file.path(out_dir, paste0(tag, "-summary.csv")),
                 row.names = FALSE)
print(summ, digits = 3, row.names = FALSE)
sim_log("done")
