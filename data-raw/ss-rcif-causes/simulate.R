# ss_rcif() and ss_rcif_equal_causes_test() when cause probabilities change
# with gap time, are unequal, or one cause is rare.
#
# Why: data-raw/ss-rcif-tables reproduces the Sivadasan-Sankaran estimator
# designs (fixed and uniform censoring, cause independent of gap length) and
# reports bias only. This study holds the pooled gap distribution fixed and
# varies how the cause depends on gap length, to check bias of each RCIF,
# additivity under both cause_weighting options, and size and power of the
# equal-cause test.
#
# Design: n subjects; gaps L = log T = 2 + a_i + e_ij, a_i ~ N(0, 0.5),
# e_ij ~ N(0, 0.5), so the pooled WC target is log-normal(2, 1) in every
# scenario. A completed gap of length t ends in cause A with probability
#   p(t) = expit(b0 + b1 (log t - 2)), otherwise cause B:
#   equal      b0 = 0,          b1 = 0     (equal-cause null)
#   unequal    b0 = logit 0.6,  b1 = 0     (constant 60:40)
#   rare       b0 = logit 0.1,  b1 = 0     (rare cause A)
#   crossing   b0 = 0,          b1 = 1.5   (B early, A late; equal totals,
#                                           so F_A(inf) = F_B(inf) = 0.5)
# Truth: F_A(t) = int_{-inf}^{log t} phi(l - 2) p(e^l) dl, F_B = Phi - F_A.
# Follow-up C_i ~ Uniform(20, 60). n in {50, 100, 200}.
# Metrics: bias of F_A and F_B at the 25th, 50th, 75th and 90th percentiles of
#   the gap distribution for (shared, paper), (shared, exponential_decrement)
#   and (literal_eq15, paper); mean probability-conservation error
#   max_t |F_A + F_B - (1 - S)| for each; rejection of the equal-cause test
#   (shared, paper; bootstrap Wald and chi-square p-values, B draws).
#   ss_rcif() has no interval estimator, so there is no coverage to report.
#
# Usage (from the package root):
#   Rscript data-raw/ss-rcif-causes/simulate.R [reps] [B] [cores]
# On JHPCE, data-raw/ss-rcif-causes/simulation.sbatch runs one cell per array
# task (SIM_CELL = task id) and saves it to cells/; rerunning the script
# without SIM_CELL combines the saved cells.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("data-raw/sim-progress.R")

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 1000L
B <- if (length(args) >= 2) as.integer(args[2]) else 499L
cores <- if (length(args) >= 3) as.integer(args[3]) else
  as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "5"))
seed <- 20261224L
out_dir <- file.path("data-raw", "ss-rcif-causes")

scen <- data.frame(scenario = c("equal", "unequal", "rare", "crossing"),
                   b0 = c(0, stats::qlogis(0.6), stats::qlogis(0.1), 0),
                   b1 = c(0, 0, 0, 1.5), stringsAsFactors = FALSE)
cells <- merge(scen, data.frame(n = c(50L, 100L, 200L)))
cells$cell <- sprintf("%s_n%03d", cells$scenario, cells$n)
probs <- c(0.25, 0.5, 0.75, 0.9)
tq <- exp(2 + stats::qnorm(probs))
variants <- list(shared_paper = c("shared", "paper"),
                 shared_expdec = c("shared", "exponential_decrement"),
                 literal_paper = c("literal_eq15", "paper"))

true_FA <- function(t, b0, b1) {
  vapply(t, function(tt) stats::integrate(function(l) {
    stats::dnorm(l - 2) * stats::plogis(b0 + b1 * (l - 2))
  }, -Inf, log(tt))$value, numeric(1))
}

gen_data <- function(g) {
  n <- g$n
  a <- stats::rnorm(n, 0, sqrt(0.5))
  cc <- stats::runif(n, 20, 60)
  do.call(rbind, lapply(seq_len(n), function(i) {
    gg <- numeric(0)
    tot <- 0
    repeat {
      y <- exp(2 + a[i] + stats::rnorm(1, 0, sqrt(0.5)))
      if (tot + y > cc[i]) break
      gg <- c(gg, y)
      tot <- tot + y
    }
    k <- length(gg)
    pa <- stats::plogis(g$b0 + g$b1 * (log(gg) - 2))
    cs <- ifelse(stats::runif(k) < pa, "A", "B")
    data.frame(id = i, episode = seq_len(k + 1), gap = c(gg, cc[i] - tot),
               status = c(rep(1L, k), 0L), cause = c(cs, NA_character_))
  }))
}

step_at <- function(time, y, t) {
  k <- findInterval(t, time)
  ifelse(k == 0, 0, y[pmax(k, 1)])
}

one_rep <- function(r, k) {
  g <- cells[k, ]
  set.seed(seed + 1e6 * k + r)
  d <- gen_data(g)
  fa <- true_FA(tq, g$b0, g$b1)
  fb <- stats::pnorm(log(tq) - 2) - fa
  res <- list(cell = g$cell, rep = r, mbar = nrow(d) / g$n,
              frac_A = mean(d$cause[d$status == 1] == "A"))
  for (v in names(variants)) {
    f <- ss_rcif(d, episode = "episode", cause_weighting = variants[[v]][1],
                 cif_method = variants[[v]][2])
    cv <- f$curve
    FA <- if ("F_A" %in% names(cv)) step_at(cv$time, cv$F_A, tq) else rep(0, 4)
    FB <- if ("F_B" %in% names(cv)) step_at(cv$time, cv$F_B, tq) else rep(0, 4)
    for (j in seq_along(probs)) {
      q <- sprintf("q%02d", 100 * probs[j])
      res[[sprintf("errA_%s_%s", v, q)]] <- FA[j] - fa[j]
      res[[sprintf("errB_%s_%s", v, q)]] <- FB[j] - fb[j]
    }
    res[[paste0("conserv_", v)]] <- f$probability_conservation_max_abs
    res[[paste0("additiv_", v)]] <- f$additivity_max_abs_dG
  }
  tst <- ss_rcif_equal_causes_test(d, episode = "episode", B = B)
  res$p_boot <- tst$p.value.bootstrap.wald
  res$p_chisq <- tst$p.value.chisq
  as.data.frame(res)
}

if (identical(Sys.getenv("WC_PILOT"), "1")) {
  for (k in seq_len(nrow(cells))) {
    tt <- system.time(z <- one_rep(1, k))
    cat(sprintf("%-14s %.1fs mbar=%.1f fracA=%.2f p=%.3f\n", cells$cell[k],
                tt[["elapsed"]], z$mbar, z$frac_A, z$p_boot))
  }
  quit(save = "no")
}

sim_header("ss-rcif-causes", list(reps = reps, B = B, cores = cores, seed = seed))
tag <- sprintf("results-%d-%d", reps, B)
cell_dir <- file.path(out_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE)
only <- Sys.getenv("SIM_CELL", "")
run_cells <- if (nzchar(only)) as.integer(only) else seq_len(nrow(cells))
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
saveRDS(res, file.path(out_dir, paste0(tag, "-raw.rds")))

rr <- function(p) { p <- p[is.finite(p)]; 100 * mean(p < 0.05) }
summ <- do.call(rbind, lapply(split(res, res$cell), function(z) {
  out <- data.frame(scenario = z$scenario[1], n = z$n[1], reps = nrow(z),
                    mbar = mean(z$mbar), frac_A = mean(z$frac_A),
                    rej_boot = rr(z$p_boot), rej_chisq = rr(z$p_chisq))
  for (v in names(variants)) {
    for (cz in c("A", "B")) for (j in seq_along(probs)) {
      nm <- sprintf("err%s_%s_q%02d", cz, v, 100 * probs[j])
      out[[sub("^err", "bias", nm)]] <- mean(z[[nm]])
    }
    out[[paste0("conserv_", v)]] <- mean(z[[paste0("conserv_", v)]])
    out[[paste0("additiv_", v)]] <- mean(z[[paste0("additiv_", v)]])
  }
  out
}))
summ <- summ[order(match(summ$scenario, scen$scenario), summ$n), ]
rownames(summ) <- NULL
# Rejection in percent (MC SE about 0.7 at 5%, 1000 reps); bias on the
# probability scale.
utils::write.csv(summ, file.path(out_dir, paste0(tag, "-summary.csv")),
                 row.names = FALSE)
print(summ[, 1:7], digits = 3, row.names = FALSE)
sim_log("done")
