# Two-stage ("test for frailty, then choose rho") size and power for the
# two-group Luo-Huang WRS G_rho* test, wc_logrank(), jackknife_df reference.
#
# Question: rho = 1 held its level in every null design studied, while
# rho = 0 over-rejects under frailty. If an analyst first runs
# gap_frailty_test() and uses rho = 1 only when it rejects, what is the size
# of the combined procedure, and what power does it cost or gain?
#
# Generator: the renewal lognormal-frailty model of
# data-raw/calibration-open-issues/simulate.R (sourced from that file), so
# the two arms share one Wang-Chang curve under the null whatever their
# frailty SDs:
#   log Y_ij = log(10) + log(mult_arm) + F_i + e_ij, F_i ~ N(0, s_f^2),
#   e_ij ~ N(0, 1.25 - s_f^2), windows U(150, 250).
#
# Per replicate we store p-values, so any gate can be evaluated afterwards:
#   p_lr0, p_lr1   wc_logrank(rho = 0 / 1), inference = "jackknife_df"
#   g_pool_od, g_pool_area  gap_frailty_test() on the pooled data
#                  (ignores arm), overdispersion and WC-vs-PSH area p-values
#   g_A_od, g_B_od gap_frailty_test() overdispersion p-value within each arm
# Gate B = 199 renewal simulations.
#
# Cells
#   null, equal spread: frailty SD 0, 0.3, 0.55, 1 in both arms, 10, 14 or
#     30 subjects per arm (12 cells)
#   null, unequal spread: SD 1 in arm A, 0 in arm B, 14v14 and 7v21
#   alternative: mult_B = 1.5, frailty SD 0 or 0.55, 14 or 30 per arm
#
# Run from the package root:
#   Rscript data-raw/two-stage-rho/simulate.R [reps_null] [reps_alt] [cores]
#   Rscript data-raw/two-stage-rho/simulate.R summary
# Results: data-raw/two-stage-rho/results-raw.rds and results-summary.csv.
suppressPackageStartupMessages({
  pkgload::load_all(".", quiet = TRUE)
  library(parallel)
})
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)

args <- commandArgs(trailingOnly = TRUE)
summary_only <- length(args) >= 1 && args[1] == "summary"
reps_null <- if (length(args) >= 1 && !summary_only) as.integer(args[1]) else 1000L
reps_alt <- if (length(args) >= 2) as.integer(args[2]) else 500L
cores <- if (length(args) >= 3) as.integer(args[3]) else 5L
B_GATE <- 199L
out_dir <- "data-raw/two-stage-rho"
ck_dir <- file.path(out_dir, "checkpoints")
dir.create(ck_dir, showWarnings = FALSE, recursive = TRUE)

# Generator shared with the calibration study.
SIG2 <- 1.25
MED <- 10
src <- readLines("data-raw/calibration-open-issues/simulate.R")
eval(parse(text = src[grep("^gen_subject <- function", src):
                        (grep("^# -+ cells", src) - 1L)]))

mk <- function(type, n_A, n_B, frail_A, frail_B, mult_B = 1) {
  data.frame(type = type, n_A = n_A, n_B = n_B, frail_A = frail_A,
             frail_B = frail_B, mult_B = mult_B, win_A = 1, win_B = 1,
             res = NA_real_, stringsAsFactors = FALSE)
}
cells <- rbind(
  do.call(rbind, lapply(c(0, 0.3, 0.55, 1), function(f)
    do.call(rbind, lapply(c(10, 14, 30), function(n) mk("null", n, n, f, f))))),
  mk("null_unequal", 14, 14, 1, 0),
  mk("null_unequal", 7, 21, 1, 0),
  do.call(rbind, lapply(c(0, 0.55), function(f)
    do.call(rbind, lapply(c(14, 30), function(n) mk("alt", n, n, f, f, 1.5)))))
)
cells$cell <- sprintf("%s_fA%s_fB%s_%dv%d_m%s", cells$type, cells$frail_A,
                      cells$frail_B, cells$n_A, cells$n_B, cells$mult_B)

one_rep <- function(cl) {
  d <- gen_data(cl)
  lr <- function(r) wc_logrank(d, "arm", episode = "episode", rho = r)$p.value
  gate <- function(x) {
    out <- tryCatch(gap_frailty_test(x, episode = "episode", B = B_GATE)$results$p.value,
                    error = function(e) c(NA_real_, NA_real_))
    out
  }
  gp <- gate(d)
  c(p_lr0 = lr(0), p_lr1 = lr(1),
    g_pool_od = gp[1], g_pool_area = gp[2],
    g_A_od = gate(d[d$arm == "A", ])[1], g_B_od = gate(d[d$arm == "B", ])[1])
}

if (!summary_only) {
  RNGkind("L'Ecuyer-CMRG")
  for (k in seq_len(nrow(cells))) {
    cl <- cells[k, ]
    f <- file.path(ck_dir, paste0(cl$cell, ".rds"))
    if (file.exists(f)) next
    reps <- if (cl$type == "alt") reps_alt else reps_null
    set.seed(20261231L + k)
    t0 <- Sys.time()
    res <- mclapply(seq_len(reps), function(i) one_rep(cl), mc.cores = cores,
                    mc.set.seed = TRUE)
    res <- as.data.frame(do.call(rbind, res))
    saveRDS(cbind(cl[rep(1, nrow(res)), ], res, row.names = NULL), f)
    message(sprintf("%s: %d reps, %.1f min", cl$cell, reps,
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
}

# ------------------------------------------------------------------ summary
raw <- do.call(rbind, lapply(list.files(ck_dir, full.names = TRUE), readRDS))
saveRDS(raw, file.path(out_dir, "results-raw.rds"))
gate_either <- function(a, b, alpha) pmin(a, b, na.rm = TRUE) < alpha
procedures <- function(x) {
  p0 <- x$p_lr0; p1 <- x$p_lr1
  use1 <- list(
    always_rho0 = rep(FALSE, nrow(x)),
    always_rho1 = rep(TRUE, nrow(x)),
    pooled_05 = x$g_pool_od < 0.05,
    pooled_20 = x$g_pool_od < 0.20,
    within_arm_05 = gate_either(x$g_A_od, x$g_B_od, 0.05),
    within_arm_20 = gate_either(x$g_A_od, x$g_B_od, 0.20))
  data.frame(procedure = names(use1),
             reject = vapply(use1, function(u) mean(ifelse(u, p1, p0) < 0.05), 0),
             chose_rho1 = vapply(use1, mean, 0), row.names = NULL)
}
summ <- do.call(rbind, lapply(split(raw, raw$cell), function(x) {
  pr <- procedures(x)
  data.frame(x[1, c("cell", "type", "n_A", "n_B", "frail_A", "frail_B", "mult_B")],
             reps = nrow(x), pr, se = sqrt(pr$reject * (1 - pr$reject) / nrow(x)),
             row.names = NULL)
}))
summ <- summ[order(summ$type, summ$frail_A, summ$frail_B, summ$n_A), ]
write.csv(summ, file.path(out_dir, "results-summary.csv"), row.names = FALSE)
