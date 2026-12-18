# Informative dropout: the WC estimator and wc_logrank() when the chance of
# leaving observation depends on the subject's frailty.
#
# Why: every earlier study used follow-up independent of the gap process. A
# terminal event or dropout that shares the subject's frailty makes censoring
# dependent. This is an assumption stress test, not a null calibration of the
# method under its own assumptions.
#
# Design (two arms of n subjects each):
#   log T_ij = 2 + log(mult_arm) + log u_i + e_ij,
#   log u_i ~ N(0, 0.5), e_ij ~ N(0, 0.5),
# so the WC target, the marginal gap distribution of a typical subject, is
#   S(t) = 1 - Phi(log t - 2 - log mult_arm) (log-normal, sd 1).
# Follow-up is min(C_i, D_i): administrative C_i ~ Uniform(20, 60) and dropout
# D_i ~ Exp(rate = u_i^alpha / 60). alpha = 0 is independent censoring;
# alpha > 0 removes subjects with long gaps early; alpha < 0 removes subjects
# with short gaps early. About half of subjects drop out before C.
#   alpha_A, alpha_B in {(0,0), (0,1), (0,2), (0,-1), (1,1)}; mult_B in {1, 1.25}.
#   mult_B = 1 is the gap-time null; then any rejection beyond 5% comes from the
#   dropout mechanism alone.
# Metrics: bias of the WC curve in each arm at arm A's true 25th, 50th and
#   75th percentiles, coverage of recurrent_surv_ci(ci_method = "normal") 95%
#   pointwise intervals there, and wc_logrank() rejection (rho = 0 and 1,
#   jackknife_df).
#
# Usage (from the package root):
#   Rscript data-raw/wc-dropout/simulate.R [reps] [cores]
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("data-raw/sim-progress.R")
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 1000L
cores <- if (length(args) >= 2) as.integer(args[2]) else 5L
seed <- 20261222L
out_dir <- file.path("data-raw", "wc-dropout")
probs <- c(0.25, 0.5, 0.75)
tq <- exp(2 + stats::qnorm(probs))   # true arm-A quartiles
truth <- 1 - probs                    # S at those times

cells <- merge(
  data.frame(alpha_a = c(0, 0, 0, 0, 1), alpha_b = c(0, 1, 2, -1, 1)),
  merge(data.frame(mult_b = c(1, 1.25)), data.frame(n = c(50L, 100L)))
)
cells$cell <- sprintf("aA%+d_aB%+d_m%.2f_n%03d", cells$alpha_a, cells$alpha_b,
                      cells$mult_b, cells$n)

gen_arm <- function(n, alpha, mult, arm, id0) {
  lu <- stats::rnorm(n, 0, sqrt(0.5))
  cc <- stats::runif(n, 20, 60)
  dd <- stats::rexp(n, exp(alpha * lu) / 60)
  fu <- pmin(cc, dd)
  do.call(rbind, lapply(seq_len(n), function(i) {
    g <- numeric(0)
    tot <- 0
    repeat {
      y <- exp(2 + log(mult) + lu[i] + stats::rnorm(1, 0, sqrt(0.5)))
      if (tot + y > fu[i]) break
      g <- c(g, y)
      tot <- tot + y
    }
    k <- length(g)
    data.frame(id = id0 + i, arm = arm, episode = seq_len(k + 1),
               gap = c(g, fu[i] - tot), status = c(rep(1L, k), 0L),
               dropped = dd[i] < cc[i])
  }))
}

one_rep <- function(r, k) {
  g <- cells[k, ]
  set.seed(seed + 1e6 * k + r)
  a <- gen_arm(g$n, g$alpha_a, 1, "A", 0L)
  b <- gen_arm(g$n, g$alpha_b, g$mult_b, "B", g$n)
  d <- rbind(a, b)
  res <- list(cell = g$cell, rep = r, mbar_a = nrow(a) / g$n,
              mbar_b = nrow(b) / g$n,
              dropout_a = mean(tapply(a$dropped, a$id, `[`, 1)),
              dropout_b = mean(tapply(b$dropped, b$id, `[`, 1)))
  for (arm in c("a", "b")) {
    est <- recurrent_surv_ci(if (arm == "a") a else b, episode = "episode",
                             times = tq, ci_method = "normal")$curve
    tr <- if (arm == "a") truth else
      stats::pnorm(log(tq) - 2 - log(g$mult_b), lower.tail = FALSE)
    for (j in seq_along(probs)) {
      q <- sprintf("%s_q%02d", arm, 100 * probs[j])
      res[[paste0("err_", q)]] <- est$surv[j] - tr[j]
      res[[paste0("cover_", q)]] <- est$lower[j] <= tr[j] & tr[j] <= est$upper[j]
    }
  }
  for (rr in c(0, 1)) {
    res[[paste0("p_jk_r", rr)]] <- wc_logrank(d, "arm", episode = "episode",
                                              rho = rr)$p.value
  }
  as.data.frame(res)
}

if (identical(Sys.getenv("WC_PILOT"), "1")) {
  for (k in seq_len(nrow(cells))) {
    tt <- system.time(z <- one_rep(1, k))
    cat(sprintf("%-22s %.2fs mbar=%.1f/%.1f drop=%.2f/%.2f\n", cells$cell[k],
                tt[["elapsed"]], z$mbar_a, z$mbar_b, z$dropout_a, z$dropout_b))
  }
  quit(save = "no")
}

sim_header("wc-dropout", list(reps = reps, cores = cores, seed = seed))
tag <- sprintf("results-%d", reps)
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
summ <- do.call(rbind, lapply(split(res, res$cell), function(z) {
  out <- data.frame(alpha_a = z$alpha_a[1], alpha_b = z$alpha_b[1],
                    mult_b = z$mult_b[1], n = z$n[1], reps = nrow(z),
                    mbar_a = mean(z$mbar_a), dropout_a = mean(z$dropout_a),
                    dropout_b = mean(z$dropout_b))
  for (q in sub("^err_", "", grep("^err_", names(z), value = TRUE))) {
    out[[paste0("bias_", q)]] <- mean(z[[paste0("err_", q)]], na.rm = TRUE)
    out[[paste0("cover_", q)]] <- 100 * mean(z[[paste0("cover_", q)]], na.rm = TRUE)
  }
  out$rej_jk_r0 <- rr(z$p_jk_r0)
  out$rej_jk_r1 <- rr(z$p_jk_r1)
  out
}))
summ <- summ[order(summ$mult_b, summ$alpha_a, summ$alpha_b, summ$n), ]
rownames(summ) <- NULL
# Rejection and coverage in percent; MC SE about 0.7 at 5% and 95% (1000 reps).
utils::write.csv(summ, file.path(out_dir, paste0(tag, "-summary.csv")),
                 row.names = FALSE)
print(summ, digits = 3, row.names = FALSE)
sim_log("done")
