# Null calibration of wc_logrank() over a subject-count x gap-count grid
# (roadmap item 1c).
#
# Claim tested: size depends on the number of subjects n (through the kurtosis
# of the subject scores psi_i), not on the number of gaps per subject m.
# docs/jackknife-theory.md, Corollary 6, predicts nu_hat / n -> 2 / (kappa - 1),
# which involves m only through kappa.
#
# Grid
#   n_total in {12, 28, 60, 136, 272}, arms 1:3 (3/9, 7/21, 15/45, 34/102, 68/204)
#   mean gaps per subject m in {20, 200, 2000}, set by scaling the recording
#   window of the PSG-shaped generator (data-raw/exploratory/small-sample/gen.R;
#   frailty SD 0.55, burst/recovery states). Both arms share the generator and
#   window, so the null of equal WC marginal gap-time survival holds exactly and
#   arms are exchangeable.
# 15 cells; one SLURM array task per cell (data-raw/wc-logrank-null-grid/simulation.sbatch).
#
# Per replicate and rho in {0, 1}: p-values for inference = "asymptotic",
# "jackknife_df" and "permutation" (B permutations), plus nu_hat (jackknife),
# the uncentred kurtosis of psi, and the mean number of gaps per subject.
#
# Environment variables
#   GRID_CELL   cell index 1-15 (default 1); "all" runs every cell in turn
#   GRID_REPS   replicates per cell (default 2000)
#   GRID_B      permutations (default 999); 0 skips the permutation test
#   GRID_CORES  cores (default: SLURM_CPUS_PER_TASK or 1)
#   GRID_SEED   base seed (default 20261216)
#   GRID_TAU_Q  optional truncation: tau = this quantile of the pooled completed
#               gaps of each data set (label-free, so permutation stays exact),
#               e.g. 0.9. Default: no truncation (tau = Inf). Output files get a
#               "-tau90"-style suffix so they do not overwrite the main run.
# Output: data-raw/wc-logrank-null-grid/results/<cell>-raw.rds and
#         <cell>-summary.csv (rejection % at 0.05 with MC SE, median nu_hat/n,
#         median kurtosis). Combine with aggregate.R.
#
# Run from the package root, e.g. a local smoke test:
#   GRID_CELL=1 GRID_REPS=20 GRID_B=99 Rscript data-raw/wc-logrank-null-grid/simulate.R

suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("data-raw/exploratory/small-sample/gen.R")
source("data-raw/sim-progress.R")
options(recurSurvTests.min_arm = 0, recurSurvTests.perm_warn_n = Inf)

reps <- as.integer(Sys.getenv("GRID_REPS", "2000"))
B <- as.integer(Sys.getenv("GRID_B", "999"))
cores <- as.integer(Sys.getenv("GRID_CORES", Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
seed <- as.integer(Sys.getenv("GRID_SEED", "20261216"))
tau_q <- suppressWarnings(as.numeric(Sys.getenv("GRID_TAU_Q", "")))
if (length(tau_q) != 1L || is.na(tau_q)) tau_q <- NA_real_
if (!is.na(tau_q) && (tau_q <= 0 || tau_q >= 1)) stop("GRID_TAU_Q must be in (0, 1).")
suffix <- if (is.na(tau_q)) "" else sprintf("-tau%02d", round(100 * tau_q))
out_dir <- file.path("data-raw", "wc-logrank-null-grid", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

grid <- expand.grid(n_total = c(12L, 28L, 60L, 136L, 272L),
                    m_target = c(20L, 200L, 2000L))
grid$cell <- sprintf("n%03d_m%04d%s", grid$n_total, grid$m_target, suffix)

# Gaps per unit of recording window, estimated once with a fixed seed so every
# array task uses the same window scale.
set.seed(seed)
rate <- nrow(simulate(n = c(A = 400))) / 400 / mean(c(360, 480))

cell_arg <- Sys.getenv("GRID_CELL", "1")
cells <- if (identical(cell_arg, "all")) seq_len(nrow(grid)) else as.integer(cell_arg)
if (anyNA(cells) || !all(cells %in% seq_len(nrow(grid)))) {
  stop("GRID_CELL must be 1-", nrow(grid), " or 'all'.")
}

sim_header("wc-logrank-null-grid",
           list(cells = paste(grid$cell[cells], collapse = "+"), reps = reps,
                B = B, cores = cores, seed = seed, tau_q = tau_q,
                gaps_per_unit_window = signif(rate, 4)))

kurt <- function(x) mean(x^4) / mean(x^2)^2

one_rep <- function(r, k) {
  g <- grid[k, ]
  set.seed(seed + 1e6 * k + r)
  win <- c(360, 480) * g$m_target / (rate * 420)
  n_a <- g$n_total / 4
  d <- simulate(n = c(A = n_a, B = 3 * n_a),
                win = list(A = win, B = win))
  tau <- if (is.na(tau_q)) Inf else
    unname(stats::quantile(d$gap[d$status == 1], tau_q, type = 1))
  out <- list()
  for (rho in c(0, 1)) {
    asy <- wc_logrank(d, "arm", episode = "episode", rho = rho, tau = tau,
                      inference = "asymptotic")
    jk <- wc_logrank(d, "arm", episode = "episode", rho = rho, tau = tau,
                     inference = "jackknife_df")
    pm <- if (B > 0) {
      wc_logrank(d, "arm", episode = "episode", rho = rho, tau = tau,
                 inference = "permutation", B = B)$p.value
    } else NA_real_
    out[[length(out) + 1]] <- data.frame(
      cell = g$cell, n_total = g$n_total, m_target = g$m_target, rep = r,
      rho = rho, tau_q = tau_q, mean_gaps = nrow(d) / g$n_total,
      p_asymptotic = asy$p.value, p_jackknife = jk$p.value, p_permutation = pm,
      nu_hat = jk$nu_hat, kurtosis_psi = kurt(asy$subject_influence$psi)
    )
  }
  do.call(rbind, out)
}

summarise_cell <- function(res) {
  do.call(rbind, lapply(split(res, res$rho), function(z) {
    rr <- function(p) {
      p <- p[is.finite(p)]
      c(100 * mean(p < 0.05), 100 * sqrt(mean(p < 0.05) * (1 - mean(p < 0.05)) / length(p)))
    }
    a <- rr(z$p_asymptotic); j <- rr(z$p_jackknife); p <- rr(z$p_permutation)
    data.frame(cell = z$cell[1], n_total = z$n_total[1], m_target = z$m_target[1],
               rho = z$rho[1], tau_q = z$tau_q[1], reps = nrow(z),
               mean_gaps = mean(z$mean_gaps),
               asymptotic_pct = a[1], asymptotic_mcse = a[2],
               jackknife_pct = j[1], jackknife_mcse = j[2],
               permutation_pct = p[1], permutation_mcse = p[2],
               median_nu_over_n = stats::median(z$nu_hat / z$n_total),
               median_kurtosis = stats::median(z$kurtosis_psi),
               predicted_nu_over_n = 2 / (stats::median(z$kurtosis_psi) - 1))
  }))
}

for (k in cells) {
  cell <- grid$cell[k]
  res <- sim_lapply(seq_len(reps), one_rep, k = k, cores = cores, label = cell,
                    checkpoint = file.path(out_dir, "checkpoints",
                                           sprintf("%s-reps%d-B%d.rds", cell, reps, B)))
  ok <- sim_ok(res)
  if (length(ok) < length(res)) {
    sim_log(cell, ": dropped ", length(res) - length(ok), " failed replicate(s)")
  }
  res <- do.call(rbind, ok)
  saveRDS(res, file.path(out_dir, paste0(cell, "-raw.rds")))
  summ <- summarise_cell(res)
  utils::write.csv(summ, file.path(out_dir, paste0(cell, "-summary.csv")),
                   row.names = FALSE)
  print(summ, digits = 3)
}
sim_log("done")
