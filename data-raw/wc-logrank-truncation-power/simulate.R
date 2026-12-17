# Size and power of wc_logrank(rho = 0) with and without truncation (tau),
# and sensitivity to the truncation quantile.
#
# Why: HPC run 9 (data-raw/wc-logrank-null-grid, GRID_TAU_Q = 0.9) showed that
# truncating at the 90th percentile of pooled completed gaps fixes the rho = 0
# jackknife size for n >= 28, and the manuscript recommends truncation as a
# sensitivity analysis. This run checks (a) what truncation costs in power and
# (b) whether the size result depends on the choice of quantile.
#
# Design (PSG-shaped generator, data-raw/exploratory/small-sample/gen.R, with
# the window scaled as in the null grid; arms 1:3):
#   n_total in {28, 60}; about 20 and 200 gaps per subject.
#   scenario
#     null  : both arms identical (size).
#     scale : arm B gap scale x 1.5 for all gaps (a shift of the whole
#             distribution).
#     long  : arm B gap scale x 1.5 only in the long-gap (recovery) state, so
#             the difference sits in the upper tail, where truncation removes
#             information. This is the adversarial case for truncation.
#   tau: none, and the 0.75, 0.90 and 0.95 quantiles of each data set's pooled
#        completed gaps (label-free, so permutation stays exact). All tau
#        levels are applied to the same data set (paired comparison).
# Methods: asymptotic, jackknife_df, permutation (B draws).
#
# Usage (from the package root):
#   Rscript data-raw/wc-logrank-truncation-power/simulate.R [reps] [B] [cores]
# Output: data-raw/wc-logrank-truncation-power/results-<reps>-<B>-raw.rds and
#         results-<reps>-<B>-summary.csv.

suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("data-raw/exploratory/small-sample/gen.R")
source("data-raw/sim-progress.R")
options(recurSurvTests.min_arm = 0, recurSurvTests.perm_warn_n = Inf,
        recurSurvTests.min_nu = 0)

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 2000L
B <- if (length(args) >= 2) as.integer(args[2]) else 999L
cores <- if (length(args) >= 3) as.integer(args[3]) else
  max(1L, parallel::detectCores() - 2L)
seed <- 20261217L
effect <- 1.5
out_dir <- file.path("data-raw", "wc-logrank-truncation-power")

# Same generator as gen.R, with an optional multiplier on long-state gaps only.
one_subject_long <- function(id, arm, mult_long = 1, win = c(360, 480),
                             stay = .85, frail_sd = .55, res = .5) {
  total <- 0; state <- stats::rbinom(1, 1, .5)
  frailty <- stats::rlnorm(1, 0, frail_sd)
  end <- floor(stats::runif(1, win[1], win[2]) / res) * res; g <- numeric()
  repeat {
    sc <- 2.4 * frailty * (if (state) .55 else 1.8 * mult_long)
    y <- ceiling(stats::rlnorm(1, log(sc), .4) / res) * res
    if (total + y >= end) { g <- c(g, end - total); break }
    g <- c(g, y); total <- total + y
    if (stats::runif(1) > stay) state <- 1 - state
  }
  data.frame(id = id, arm = arm, episode = seq_along(g), gap = g,
             status = c(rep(1L, length(g) - 1), 0L))
}

set.seed(20261216L) # same window calibration as the null grid
rate <- nrow(simulate(n = c(A = 400))) / 400 / mean(c(360, 480))

cells <- expand.grid(n_total = c(28L, 60L), m_target = c(20L, 200L),
                     scenario = c("null", "scale", "long"),
                     stringsAsFactors = FALSE)
cells$cell <- sprintf("%s_n%03d_m%04d", cells$scenario, cells$n_total,
                      cells$m_target)
tau_levels <- c(none = NA, q75 = .75, q90 = .90, q95 = .95)

gen_data <- function(g) {
  win <- c(360, 480) * g$m_target / (rate * 420)
  n_a <- g$n_total / 4
  arms <- rep(c("A", "B"), c(n_a, 3 * n_a))
  if (g$scenario == "long") {
    do.call(rbind, lapply(seq_along(arms), function(i)
      one_subject_long(i, arms[i], if (arms[i] == "B") effect else 1, win = win)))
  } else {
    m_b <- if (g$scenario == "scale") effect else 1
    simulate(n = c(A = n_a, B = 3 * n_a), mult = c(A = 1, B = m_b),
             win = list(A = win, B = win))
  }
}

one_rep <- function(r, k) {
  g <- cells[k, ]
  set.seed(seed + 1e6 * k + r)
  d <- gen_data(g)
  ev <- d$gap[d$status == 1]
  out <- vector("list", length(tau_levels))
  for (j in seq_along(tau_levels)) {
    q <- tau_levels[[j]]
    tau <- if (is.na(q)) Inf else unname(stats::quantile(ev, q, type = 1))
    asy <- wc_logrank(d, "arm", episode = "episode", rho = 0, tau = tau,
                      inference = "asymptotic")
    jk <- wc_logrank(d, "arm", episode = "episode", rho = 0, tau = tau,
                     inference = "jackknife_df")
    pm <- if (B > 0) wc_logrank(d, "arm", episode = "episode", rho = 0,
                                tau = tau, inference = "permutation",
                                B = B)$p.value else NA_real_
    out[[j]] <- data.frame(
      cell = g$cell, scenario = g$scenario, n_total = g$n_total,
      m_target = g$m_target, rep = r, tau = names(tau_levels)[j],
      p_asymptotic = asy$p.value, p_jackknife = jk$p.value,
      p_permutation = pm, nu_hat = jk$nu_hat)
  }
  do.call(rbind, out)
}

sim_header("wc-logrank-truncation-power",
           list(reps = reps, B = B, cores = cores, seed = seed,
                effect = effect))
tag <- sprintf("results-%d-%d", reps, B)
res <- list()
for (k in seq_len(nrow(cells))) {
  z <- sim_lapply(seq_len(reps), one_rep, k = k, cores = cores,
                  label = cells$cell[k],
                  checkpoint = file.path(out_dir, "checkpoints",
                                         sprintf("%s-%s.rds", cells$cell[k], tag)))
  ok <- sim_ok(z)
  if (length(ok) < length(z)) {
    sim_log(cells$cell[k], ": dropped ", length(z) - length(ok), " failed replicate(s)")
  }
  res[[k]] <- do.call(rbind, ok)
}
res <- do.call(rbind, res)
saveRDS(res, file.path(out_dir, paste0(tag, "-raw.rds")))

rr <- function(p) { p <- p[is.finite(p)]; 100 * mean(p < 0.05) }
summ <- do.call(rbind, lapply(split(res, list(res$cell, res$tau), drop = TRUE),
                              function(z) data.frame(
  scenario = z$scenario[1], n_total = z$n_total[1], m_target = z$m_target[1],
  tau = z$tau[1], reps = nrow(z),
  asymptotic_pct = rr(z$p_asymptotic), jackknife_pct = rr(z$p_jackknife),
  permutation_pct = rr(z$p_permutation),
  median_nu_hat = stats::median(z$nu_hat))))
summ$tau <- factor(summ$tau, names(tau_levels))
summ$scenario <- factor(summ$scenario, c("null", "scale", "long"))
summ <- summ[order(summ$scenario, summ$m_target, summ$n_total, summ$tau), ]
summ$tau <- as.character(summ$tau); summ$scenario <- as.character(summ$scenario)
# MC SE of a rejection % p is 100 * sqrt(p (1 - p) / reps): about 0.5 at 5%,
# 1.1 at 50%.
utils::write.csv(summ, file.path(out_dir, paste0(tag, "-summary.csv")),
                 row.names = FALSE)
print(summ, digits = 3, row.names = FALSE)
sim_log("done")
