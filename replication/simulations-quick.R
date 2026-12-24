# Reduced replication of the main simulation tables, for a regular PC.
#
# The full simulations behind Tables 3-7 and the in-text simulation results
# took many core-hours on a Slurm cluster (see replication/README.md and
# replication/run-simulations.sh). This script reruns the designs behind
# Tables 3, 5 and 7 with fewer replicates and resamples, using the same
# simulation scripts and seeds, and compares each estimate with the stored
# full-run value in Monte Carlo standard errors. These studies seed each
# replicate, so the reduced run regenerates the full run's first datasets:
# the reduced estimate is a subset mean of the full one, and the standard
# error of their difference is sqrt(p (1 - p) (1/n - 1/N)) for n reduced and
# N full replicates. Table 6 (crossing effects, about 20 core-seconds per dataset)
# is left to `bash replication/run-simulations.sh crossing`.
#
# Run time: about 26 minutes on 4 cores (Intel i9-9980HK laptop).
#
# Run from the root of the recurSurvTests source repository:
#   Rscript replication/simulations-quick.R [cores] [scale]
# cores: parallel workers (default 4; forked, so on Windows use 1).
# scale: multiplies every replicate count (default 1; 0.25 for a smoke test).
#
# The simulation scripts load the package from source with
# pkgload::load_all("."), so this script copies the package source and the
# study scripts into a temporary directory and runs them there; the
# repository is not modified. Requires pkgload.

args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 4L
scale <- if (length(args) >= 2) as.numeric(args[2]) else 1
stopifnot(file.exists("data-raw/trace-manuscript-numbers.R"), file.exists("DESCRIPTION"))
if (!requireNamespace("pkgload", quietly = TRUE)) stop("Please install pkgload")
repo <- normalizePath(".")
n_of <- function(x) max(20L, as.integer(round(x * scale)))

## ---------------------------------------------------------------------------
## Reduced settings (full-run values in comments)
## ---------------------------------------------------------------------------
R_GRID <- n_of(400)  # Table 7: 2,000 datasets, 999 permutations
B_GRID <- 199L
GRID_CELLS <- 1:10   # the 20- and 200-gap columns; the 2,000-gap column is slow
R_REG <- n_of(500)   # Table 3: 2,000 datasets, 999 multiplier draws, n = 60 and 120
B_REG <- 199L
R_CMP <- n_of(1000)  # Table 5 two-group rows: 5,000 datasets, 999 permutations
B_CMP <- 199L
CMP_CELLS <- c("null_7v21", "bf_7v21_reversed")

## ---------------------------------------------------------------------------
## Working copy: package source plus the study scripts (no stored results)
## ---------------------------------------------------------------------------
work <- file.path(tempdir(), "recurSurvTests-quick")
unlink(work, recursive = TRUE)
dir.create(work)
pkg_items <- intersect(c("DESCRIPTION", "NAMESPACE", "R", "data", "inst", "src"),
                       list.files(repo))
invisible(file.copy(file.path(repo, pkg_items), work, recursive = TRUE))
# Every R script under data-raw/ (some studies source helpers from others).
r_files <- list.files(file.path(repo, "data-raw"), pattern = "\\.R$",
                      recursive = TRUE)
for (f in r_files) {
  dir.create(file.path(work, "data-raw", dirname(f)), recursive = TRUE,
             showWarnings = FALSE)
  invisible(file.copy(file.path(repo, "data-raw", f), file.path(work, "data-raw", f)))
}

run <- function(script, args = character(), env = character()) {
  t0 <- Sys.time()
  owd <- setwd(work)
  on.exit(setwd(owd))
  status <- system2("Rscript", c(script, args), env = env,
                    stdout = file.path(work, "log.txt"), stderr = file.path(work, "log.txt"))
  if (status != 0) {
    cat(tail(readLines(file.path(work, "log.txt")), 20), sep = "\n")
    stop(script, " failed")
  }
  dt <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("  %-50s %6.1f min\n", script, dt))
  dt
}

# z = (reduced - stored) / SE of that difference (percent scale). The reduced
# datasets are the first `reps` of the full run's `full_reps`, so
# Var(reduced - stored) = p (1 - p) (1 / reps - 1 / full_reps). For the
# resampling references (permutation, multiplier) the reduced run also uses
# fewer resamples, which adds a little variation, so their |z| runs slightly
# larger than a standard normal.
compare_pct <- function(label, key, reduced, stored, reps, full_reps) {
  p <- pmax(stored, 0.5)
  se <- sqrt(p * (100 - p) * (1 / reps - 1 / full_reps))
  z <- (reduced - stored) / se
  out <- data.frame(key, stored = round(stored, 1), reduced = round(reduced, 1),
                    z = round(z, 1), check.names = FALSE)
  cat("\n", label, " (reduced: first ", reps, " of ", full_reps, " datasets)\n",
      sep = "")
  print(out, row.names = FALSE)
  z
}

timing <- c()
all_z <- c()

## ---------------------------------------------------------------------------
## Table 7: null grid, rho = 0 (chi-square / jackknife df / permutation)
## ---------------------------------------------------------------------------
cat("\nTable 7 designs\n")
for (k in GRID_CELLS) {
  timing[paste0("grid", k)] <- run(
    "data-raw/wc-logrank-null-grid/simulate.R",
    env = c(paste0("GRID_CELL=", k), paste0("GRID_REPS=", R_GRID),
            paste0("GRID_B=", B_GRID), paste0("GRID_CORES=", cores)))
}
run("data-raw/wc-logrank-null-grid/aggregate.R")
g_new <- read.csv(file.path(work, "data-raw/wc-logrank-null-grid/results-summary.csv"))
g_old <- read.csv(file.path(repo, "data-raw/wc-logrank-null-grid/results-summary.csv"))
g <- merge(g_new[g_new$rho == 0, ], g_old[g_old$rho == 0, ],
           by = c("n_total", "m_target"), suffixes = c("", ".full"))
for (m in c("asymptotic", "jackknife", "permutation")) {
  all_z <- c(all_z, compare_pct(
    paste("Table 7,", m), g[c("n_total", "m_target")],
    g[[paste0(m, "_pct")]], g[[paste0(m, "_pct.full")]], R_GRID, 2000))
}

## ---------------------------------------------------------------------------
## Table 3: WC-weighted Cox estimates and PH checks, n = 60
## ---------------------------------------------------------------------------
cat("\nTable 3 designs (n = 60)\n")
timing["regression"] <- run("data-raw/wc-regression-validation/simulate.R",
                            c(R_REG, 60, B_REG, cores))
r_new <- read.csv(file.path(work, sprintf(
  "data-raw/wc-regression-validation/results-%d-60-%d-%d-summary.csv", R_REG, B_REG, cores)))
r_old <- read.csv(file.path(repo, "data-raw/wc-regression-validation/results-2000-60-999-14-summary.csv"))
rr <- merge(r_new, r_old, by = "design", suffixes = c("", ".full"))
cat("\nTable 3, mean WC estimate (SD) and Wald coverage\n")
print(data.frame(design = rr$design,
                 stored = sprintf("%.2f (%.2f)", rr$mean_beta_wc.full, rr$sd_beta_wc.full),
                 reduced = sprintf("%.2f (%.2f)", rr$mean_beta_wc, rr$sd_beta_wc),
                 z_mean = round((rr$mean_beta_wc - rr$mean_beta_wc.full) /
                                  (rr$sd_beta_wc.full * sqrt(1 / R_REG - 1 / 2000)), 1),
                 cover_stored = 100 * rr$wald_cover_wc.full,
                 cover_reduced = 100 * rr$wald_cover_wc), row.names = FALSE)
pct_of <- function(x) as.numeric(sub(" \\(.*", "", x))
for (m in c("score_proc_gauss", "schoen_km", "zph_unweighted_naive")) {
  all_z <- c(all_z, compare_pct(paste("Table 3,", m), rr["design"],
                                pct_of(rr[[m]]), pct_of(rr[[paste0(m, ".full")]]),
                                R_REG, 2000))
}

## ---------------------------------------------------------------------------
## Table 5: two-group rows (chi-square / jackknife df / permutation)
## ---------------------------------------------------------------------------
cat("\nTable 5 designs\n")
for (cl in CMP_CELLS) {
  # One cell per process, as on the cluster (the seed depends on it).
  timing[cl] <- run("data-raw/wc-compare-validation/simulate.R", env = c(
    "RUN_WC_COMPARE_VALIDATION=true", paste0("WC_COMPARE_N_SIM=", R_CMP),
    paste0("WC_COMPARE_B=", B_CMP), paste0("WC_COMPARE_CORES=", cores),
    paste0("WC_COMPARE_CELLS=", cl)))
  v_new <- read.csv(file.path(work, "data-raw/wc-compare-validation/results",
                              paste0(cl, "-summary.csv")))
  v_old <- read.csv(file.path(repo, "data-raw/wc-compare-validation/results",
                              paste0(cl, "-summary.csv")))
  vv <- merge(v_new, v_old, by = c("cell", "method"), suffixes = c("", ".full"))
  vv <- vv[vv$method %in% c("lh_hc0", "lh_jk", "lh_perm"), ]
  all_z <- c(all_z, compare_pct(paste("Table 5,", cl), vv["method"],
                                vv$reject_pct, vv$reject_pct.full, R_CMP, 5000))
}

## ---------------------------------------------------------------------------
cat(sprintf("\n%d comparisons; |z| > 2 in %d (about %.0f expected by chance), |z| > 3 in %d.\n",
            length(all_z), sum(abs(all_z) > 2), 0.046 * length(all_z), sum(abs(all_z) > 3)))
cat(sprintf("Total simulation time: %.1f minutes on %d cores.\n", sum(timing), cores))
sessionInfo()
