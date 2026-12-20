# Jackknife variance for ss_rcif_equal_causes_test() on the same data sets as
# results-1000-499-raw.rds.
#
# Why: that run used the subject bootstrap, which was oversized under the
# equal-cause null (6.8-8.9% at 5%). variance-check.R traced this to a
# bootstrap SE about 10% too small and found a delete-one-subject jackknife
# closer. This script reruns every cell (nulls and alternatives) with
# variance = "jackknife", regenerating each data set exactly as simulate.R
# did (same cells, same per-replicate seed), so its p-values pair with the
# committed bootstrap p-values replicate by replicate.
#
# For each replicate it records the jackknife F p-value (the new default) and
# chi-square p-value at tau = Inf (as in simulate.R) and at tau = 15 (about
# the 70th gap percentile, where crossing cause curves differ).
#
# Usage (from the package root):
#   Rscript data-raw/ss-rcif-causes/jackknife.R [reps] [cores]
# On JHPCE, data-raw/ss-rcif-causes/jackknife.sbatch runs one cell per array
# task (SIM_CELL = task id, 12 cells) and saves it to cells/. Rerunning the
# script without SIM_CELL combines the saved cells; it stops, listing the
# missing tasks, if any cell is absent (set SIM_RUN_MISSING=1 to compute
# missing cells in that process instead).
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("data-raw/sim-progress.R")

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 1000L
cores <- if (length(args) >= 2) as.integer(args[2]) else
  as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "5"))
out_dir <- file.path("data-raw", "ss-rcif-causes")
taus <- c(Inf, 15)

# Cells, seed and data generator exactly as in simulate.R.
src <- readLines(file.path(out_dir, "simulate.R"))
seed_line <- grep("^seed <- ", src)
eval(parse(text = src[seed_line]))
eval(parse(text = src[grep("^scen <- data.frame", src):
                        (grep("^probs <- ", src) - 1)]))
eval(parse(text = src[grep("^gen_data <- function", src):
                        (grep("^step_at <- function", src) - 1)]))
stopifnot(nrow(cells) == 12L, seed == 20261224L)

one_rep <- function(r, k) {
  g <- cells[k, ]
  set.seed(seed + 1e6 * k + r)
  d <- gen_data(g)
  res <- list(cell = g$cell, rep = r)
  for (tau in taus) {
    lab <- if (is.finite(tau)) sprintf("tau%g", tau) else "tauInf"
    tst <- try(ss_rcif_equal_causes_test(d, episode = "episode", tau = tau,
                                         variance = "jackknife"),
               silent = TRUE)
    ok <- !inherits(tst, "try-error")
    res[[paste0("p_jk_", lab)]] <- if (ok) tst$p.value else NA_real_
    res[[paste0("p_jkchisq_", lab)]] <- if (ok) tst$p.value.chisq else NA_real_
  }
  as.data.frame(res)
}

if (identical(Sys.getenv("WC_PILOT"), "1")) {
  for (k in seq_len(nrow(cells))) {
    tt <- system.time(z <- one_rep(1, k))
    cat(sprintf("%-14s %.1fs p=%.3f\n", cells$cell[k], tt[["elapsed"]],
                z$p_jk_tauInf))
  }
  quit(save = "no")
}

sim_header("ss-rcif-jackknife", list(reps = reps, cores = cores, seed = seed))
tag <- sprintf("jackknife-%d", reps)
cell_dir <- file.path(out_dir, "cells")
dir.create(cell_dir, showWarnings = FALSE)
cell_file <- function(k) file.path(cell_dir, sprintf("%s-%s.rds", cells$cell[k], tag))
only <- Sys.getenv("SIM_CELL", "")
run_cells <- if (nzchar(only)) as.integer(only) else seq_len(nrow(cells))
missing <- run_cells[!file.exists(vapply(run_cells, cell_file, ""))]
if (!nzchar(only) && length(missing) && Sys.getenv("SIM_RUN_MISSING") != "1") {
  stop("Cells not yet computed: tasks ", paste(missing, collapse = ","),
       ". Submit them with\n  sbatch --array=", paste(missing, collapse = ","),
       " data-raw/ss-rcif-causes/jackknife.sbatch\nor set SIM_RUN_MISSING=1.")
}
res <- list()
for (k in run_cells) {
  if (file.exists(cell_file(k))) {
    res[[k]] <- readRDS(cell_file(k))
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
  saveRDS(res[[k]], cell_file(k))
}
if (nzchar(only)) {
  sim_log("cell ", only, " saved to ", cell_dir)
  quit(save = "no")
}
res <- merge(do.call(rbind, res), cells, by = "cell")

# Pair with the committed bootstrap p-values (same data, same replicate).
boot_file <- file.path(out_dir, sprintf("results-%d-499-raw.rds", reps))
if (file.exists(boot_file)) {
  boot <- readRDS(boot_file)[, c("cell", "rep", "p_boot", "p_chisq")]
  res <- merge(res, boot, by = c("cell", "rep"), all.x = TRUE)
}
saveRDS(res, file.path(out_dir, paste0("results-", tag, "-raw.rds")))

rr <- function(p) { p <- p[is.finite(p)]; 100 * mean(p < 0.05) }
pcols <- grep("^p_", names(res), value = TRUE)
summ <- do.call(rbind, lapply(split(res, res$cell), function(z) {
  data.frame(scenario = z$scenario[1], n = z$n[1], reps = nrow(z),
             t(stats::setNames(vapply(pcols, function(p) rr(z[[p]]), numeric(1)),
                               sub("^p_", "rej_", pcols))),
             jk_failures_tauInf = sum(!is.finite(z$p_jk_tauInf)),
             jk_failures_tau15 = sum(!is.finite(z$p_jk_tau15)))
}))
summ <- summ[order(match(summ$scenario, scen$scenario), summ$n), ]
rownames(summ) <- NULL
# Rejection in percent at 5% (MC SE about 0.7 at 5%, 1000 reps). rej_boot and
# rej_chisq are the committed bootstrap results on the same data (tau = Inf).
utils::write.csv(summ, file.path(out_dir, paste0("results-", tag, "-summary.csv")),
                 row.names = FALSE)
print(summ, digits = 3, row.names = FALSE)
sim_log("done")
