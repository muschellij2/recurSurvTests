# Size and power of wc_logrank() when some subjects never recur (a cure
# fraction; Louzada, Macera and Cancho 2017).
#
# Why: data-raw/wc-aft-check added a cure-fraction alternative for the model
# checks, but the two-sample test had not been run with cured subjects. A
# cured subject contributes one censored gap (m* = 1) and full weight to every
# risk set until the end of follow-up, so a cure fraction changes both the
# estimand (the gap-time survival curve plateaus) and the weighting.
#
# Design: two arms of n/2 subjects. Susceptible subjects have log-normal gaps
#   log T_ij = 2 + log(mult_arm) + A_i + B_ij,
#   A_i ~ N(0, rho), B_ij ~ N(0, 1 - rho) (rho = 0.5),
# and follow-up C_i ~ Uniform(20, 60) (about 6 gaps for a susceptible
# subject). Cured subjects have no event in follow-up.
#   scenario   cure A  cure B  mult B
#   null0      0       0       1      no cure (reference size)
#   null20     0.2     0.2     1      equal cure fractions: H0 true
#   cure       0.1     0.3     1      only the cure fraction differs
#   scale      0.2     0.2     1.5    equal cure, longer gaps in B
#   both       0.1     0.3     1.5    B has more cure and longer gaps
# Under "cure", the Wang-Chang gap-time survival differs between arms
# (the cured subjects' censored gaps carry weight 1), so H0 is false.
# n in {40, 100, 200}. Methods: rho = 0 and rho = 1 G-rho weights; asymptotic,
# jackknife_df, permutation (B draws).
#
# Usage (from the package root):
#   Rscript data-raw/wc-logrank-cure/simulate.R [reps] [B] [cores]
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("data-raw/sim-progress.R")
options(recurSurvTests.min_arm = 0, recurSurvTests.perm_warn_n = Inf,
        recurSurvTests.min_nu = 0)

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 2000L
B <- if (length(args) >= 2) as.integer(args[2]) else 499L
cores <- if (length(args) >= 3) as.integer(args[3]) else 5L
seed <- 20261221L
out_dir <- file.path("data-raw", "wc-logrank-cure")
rho_frail <- 0.5

scen <- data.frame(
  scenario = c("null0", "null20", "cure", "scale", "both"),
  cure_a = c(0, 0.2, 0.1, 0.2, 0.1), cure_b = c(0, 0.2, 0.3, 0.2, 0.3),
  mult_b = c(1, 1, 1, 1.5, 1.5), stringsAsFactors = FALSE
)
cells <- merge(scen, data.frame(n = c(40L, 100L, 200L)))
cells$cell <- sprintf("%s_n%03d", cells$scenario, cells$n)

gen_data <- function(g) {
  n <- g$n
  arm <- rep(c("A", "B"), each = n / 2)
  pc <- ifelse(arm == "A", g$cure_a, g$cure_b)
  mult <- ifelse(arm == "A", 1, g$mult_b)
  cured <- stats::runif(n) < pc
  cc <- stats::runif(n, 20, 60)
  a <- stats::rnorm(n, 0, sqrt(rho_frail))
  out <- vector("list", n)
  for (i in seq_len(n)) {
    gaps <- numeric(0)
    if (!cured[i]) {
      tot <- 0
      repeat {
        y <- exp(2 + log(mult[i]) + a[i] + stats::rnorm(1, 0, sqrt(1 - rho_frail)))
        if (tot + y > cc[i]) break
        gaps <- c(gaps, y)
        tot <- tot + y
      }
    }
    k <- length(gaps)
    out[[i]] <- data.frame(id = i, arm = arm[i], episode = seq_len(k + 1),
                           gap = c(gaps, cc[i] - sum(gaps)),
                           status = c(rep(1L, k), 0L))
  }
  do.call(rbind, out)
}

one_rep <- function(r, k) {
  g <- cells[k, ]
  set.seed(seed + 1e6 * k + r)
  d <- gen_data(g)
  res <- list(cell = g$cell, rep = r, mbar = nrow(d) / g$n,
              noevent = mean(tapply(d$status, d$id, sum) == 0))
  for (rr in c(0, 1)) {
    s <- paste0("_r", rr)
    res[[paste0("p_asymptotic", s)]] <- wc_logrank(
      d, "arm", episode = "episode", rho = rr, inference = "asymptotic")$p.value
    jk <- wc_logrank(d, "arm", episode = "episode", rho = rr,
                     inference = "jackknife_df")
    res[[paste0("p_jackknife", s)]] <- jk$p.value
    res[[paste0("nu", s)]] <- jk$nu_hat
    res[[paste0("p_permutation", s)]] <- wc_logrank(
      d, "arm", episode = "episode", rho = rr, inference = "permutation",
      B = B)$p.value
  }
  as.data.frame(res)
}

if (identical(Sys.getenv("WC_PILOT"), "1")) {
  for (k in seq_len(nrow(cells))) {
    tt <- system.time(z <- one_rep(1, k))
    cat(sprintf("%-12s %.1fs mbar=%.1f noevent=%.2f\n", cells$cell[k],
                tt[["elapsed"]], z$mbar, z$noevent))
  }
  quit(save = "no")
}

sim_header("wc-logrank-cure", list(reps = reps, B = B, cores = cores,
                                   seed = seed))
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
res <- merge(do.call(rbind, res), cells, by = "cell")
saveRDS(res, file.path(out_dir, paste0(tag, "-raw.rds")))

rr <- function(p) { p <- p[is.finite(p)]; 100 * mean(p < 0.05) }
pcols <- grep("^p_", names(res), value = TRUE)
summ <- do.call(rbind, lapply(split(res, res$cell), function(z) {
  data.frame(scenario = z$scenario[1], n = z$n[1], cure_a = z$cure_a[1],
             cure_b = z$cure_b[1], mult_b = z$mult_b[1], reps = nrow(z),
             mbar = mean(z$mbar), noevent = mean(z$noevent),
             t(vapply(pcols, function(p) rr(z[[p]]), numeric(1))),
             median_nu_r0 = stats::median(z$nu_r0),
             median_nu_r1 = stats::median(z$nu_r1))
}))
summ <- summ[order(match(summ$scenario, scen$scenario), summ$n), ]
rownames(summ) <- NULL
# Values are rejection percentages at 5%; MC SE about 0.5 at 5% with 2000 reps.
utils::write.csv(summ, file.path(out_dir, paste0(tag, "-summary.csv")),
                 row.names = FALSE)
print(summ, digits = 3, row.names = FALSE)
sim_log("done")
