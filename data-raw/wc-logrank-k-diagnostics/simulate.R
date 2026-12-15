# Diagnose the null calibration of the Luo-Huang WRS G_rho* test as subject
# count and allocation change, and compare the small-sample inference options
# of wc_logrank_k() (asymptotic chi-square, HC0 + effective-df F, jackknife +
# effective-df F, studentized label permutation).
#
# Run as a six-task array from the package root.  Tasks 1-4 are the original
# K = 3 exchangeable nulls.  Tasks 5 and 6 are Behrens-Fisher nulls (roadmap
# item 1d): two arms of 7 and 21 subjects with the same marginal gap-time
# distribution but different frailty spread (SD 0.3 vs 0.9).  Task 5 gives the
# small arm the small spread (pooled-variance tests tend to be conservative);
# task 6 gives the small arm the large spread (pooled-variance tests tend to be
# anti-conservative).  Both also record a plain (unstudentized)
# label-permutation p-value, which is not expected to be valid when the arms
# are not exchangeable.
if (Sys.getenv("RUN_WC_K_DIAGNOSTIC") != "true") {
  stop("Set RUN_WC_K_DIAGNOSTIC=true to run this diagnostic simulation.")
}
if (!requireNamespace("devtools", quietly = TRUE)) stop("Install devtools first.")
devtools::load_all(".", quiet = TRUE)

n_sim <- as.integer(Sys.getenv("WC_K_DIAGNOSTIC_N_SIM", "5000"))
task_id <- as.integer(Sys.getenv("WC_K_DIAGNOSTIC_TASK_ID", "1"))
seed <- as.integer(Sys.getenv("WC_K_DIAGNOSTIC_SEED", "20260928"))
n_perm <- as.integer(Sys.getenv("WC_K_DIAGNOSTIC_B", "999"))
rhos <- as.numeric(strsplit(Sys.getenv("WC_K_DIAGNOSTIC_RHO", "0,1"), ",")[[1]])
outdir <- Sys.getenv("WC_K_DIAGNOSTIC_OUTDIR",
                     file.path("data-raw", "wc-logrank-k-diagnostics", "results"))
n_tasks <- 6L
if (anyNA(c(n_sim, task_id, seed, n_perm, rhos)) || n_sim < 1L ||
    !task_id %in% seq_len(n_tasks) || n_perm < 1L) {
  stop("Invalid diagnostic settings; task ID must be in 1-6.")
}

# Tasks 1-4 isolate the original small-sample unbalanced design, allocation
# balance at the same N, and increasing independent-cluster counts.
designs <- list(
  original_unbalanced = list(n = c(A = 30L, B = 45L, C = 60L)),
  balanced_same_N = list(n = c(A = 45L, B = 45L, C = 45L)),
  unbalanced_2xN = list(n = c(A = 60L, B = 90L, C = 120L)),
  unbalanced_4xN = list(n = c(A = 120L, B = 180L, C = 240L)),
  behrens_fisher_7_21 = list(
    n = c(A = 7L, B = 21L),
    frail_sd = c(A = 0.3, B = 0.9),
    # Within-subject log-gap SD chosen so that frailty variance + within
    # variance = 0.9^2 + 0.4^2 in both arms.  Each gap is then marginally
    # lognormal(log 2.4, sqrt(0.97)) in both arms, and gaps are i.i.d. given
    # frailty (no burst/recovery state), so the Wang-Chang marginal gap-time
    # survival curve -- the estimand of the test -- is identical in the two
    # arms while frailty spread and the number of gaps per subject differ.
    within_sd = c(A = sqrt(0.9^2 + 0.4^2 - 0.3^2), B = 0.4),
    renewal = TRUE
  ),
  behrens_fisher_7_21_reversed = list(
    n = c(A = 7L, B = 21L),
    frail_sd = c(A = 0.9, B = 0.3),
    within_sd = c(A = 0.4, B = sqrt(0.9^2 + 0.4^2 - 0.3^2)),
    renewal = TRUE
  )
)
design <- designs[[task_id]]
arm_n <- design$n

one_subject <- function(id, arm, frail_sd = 0.55, within_sd = 0.4,
                        renewal = FALSE) {
  total <- 0
  state <- stats::rbinom(1, 1, 0.5)
  frailty <- stats::rlnorm(1, 0, frail_sd)
  end <- floor(stats::runif(1, 360, 480) / 0.5) * 0.5
  gap <- numeric()
  repeat {
    scale <- if (renewal) 1 else if (state == 1) 0.55 else 1.8
    next_gap <- ceiling(
      stats::rlnorm(1, log(2.4 * frailty * scale), within_sd) / 0.5
    ) * 0.5
    if (total + next_gap >= end) {
      gap <- c(gap, end - total)
      break
    }
    gap <- c(gap, next_gap)
    total <- total + next_gap
    if (!renewal && stats::runif(1) > 0.85) state <- 1 - state
  }
  data.frame(id = id, arm = arm, episode = seq_along(gap), gap = gap,
             status = c(rep(1L, length(gap) - 1L), 0L))
}
simulate_null <- function() {
  arms <- rep(names(arm_n), arm_n)
  pick <- function(x, a, default) if (is.null(x)) default else x[[a]]
  do.call(rbind, lapply(seq_along(arms), function(i) {
    a <- arms[i]
    one_subject(i, a, frail_sd = pick(design$frail_sd, a, 0.55),
                within_sd = pick(design$within_sd, a, 0.4),
                renewal = isTRUE(design$renewal))
  }))
}

# Plain (unstudentized) label permutation of the score vector, using the
# same internal engine as wc_logrank_k().  Distance is the unscaled squared
# norm of G; it is exact only under exchangeability.
plain_permutation_p <- function(d, rho, B) {
  dd <- .validate_gap_data(d, "id", "gap", "status", "episode")
  recs <- .subject_records(dd, "id", "gap", "status", group = "arm")
  grp <- vapply(recs, function(r) as.character(r$group), "")
  lev <- unique(grp)
  Z <- matrix(vapply(lev[-1], function(g) as.numeric(grp == g),
                     numeric(length(grp))), nrow = length(grp))
  cc <- .wrs_components(recs, .event_grid(recs))
  setup <- .wrs_setup(cc, rho)
  stat <- function(Zb) sum(colMeans(.wrs_psi(cc, setup, Zb))^2)
  obs <- stat(Z)
  perm <- vapply(seq_len(B), function(b) stat(Z[sample.int(nrow(Z)), , drop = FALSE]),
                 numeric(1))
  (1 + sum(perm >= obs - 1e-10 * max(1, obs))) / (B + 1)
}

raw <- vector("list", n_sim)
progress <- utils::txtProgressBar(min = 0, max = n_sim, style = 3)
started_at <- proc.time()[["elapsed"]]
report_every <- max(1L, ceiling(n_sim / 20L))
format_duration <- function(seconds) {
  seconds <- max(0, round(seconds))
  sprintf("%02d:%02d:%02d", seconds %/% 3600L,
          (seconds %% 3600L) %/% 60L, seconds %% 60L)
}
n <- sum(arm_n)
for (replicate_id in seq_len(n_sim)) {
  set.seed(seed + task_id * 1000000L + replicate_id)
  dat <- simulate_null()
  rows <- lapply(rhos, function(rho) {
    fit <- wc_logrank_k(dat, group = "arm", episode = "episode", rho = rho,
                        inference = "asymptotic")
    q <- fit$df
    # Fixed n - q F reference: the earlier exploratory finite-sample check.
    p_f <- if (q > 0L && n > q) {
      stats::pf(((n - q) / (q * n)) * fit$chisq, q, n - q, lower.tail = FALSE)
    } else {
      NA_real_
    }
    hc0 <- wc_logrank_k(dat, group = "arm", episode = "episode", rho = rho,
                        inference = "hc0_df")
    jk <- wc_logrank_k(dat, group = "arm", episode = "episode", rho = rho,
                       inference = "jackknife_df")
    perm <- wc_logrank_k(dat, group = "arm", episode = "episode", rho = rho,
                         inference = "permutation", B = n_perm)
    data.frame(
      design = names(designs)[task_id], n_total = n,
      n_A = arm_n[1], n_B = arm_n[2],
      n_C = if (length(arm_n) > 2L) arm_n[3] else NA_integer_,
      replicate = replicate_id, rho = rho,
      chisq = fit$chisq, df = q, p_chisq = fit$p.value, p_f = p_f,
      p_hc0_df = hc0$p.value, nu_hc0 = hc0$nu_hat,
      chisq_jackknife = jk$chisq, p_jackknife_df = jk$p.value,
      nu_jackknife = jk$nu_hat,
      p_permutation = perm$p.value,
      p_plain_permutation = if (isTRUE(design$renewal)) {
        plain_permutation_p(dat, rho, n_perm)
      } else {
        NA_real_
      },
      kurtosis_psi = {
        z <- scale(fit$subject_influence[, 1])
        mean(z^4)
      },
      mean_m = mean(table(dat$id)),
      row.names = NULL
    )
  })
  raw[[replicate_id]] <- do.call(rbind, rows)
  utils::setTxtProgressBar(progress, replicate_id)
  if (replicate_id == 1L || replicate_id %% report_every == 0L ||
      replicate_id == n_sim) {
    elapsed <- proc.time()[["elapsed"]] - started_at
    remaining <- elapsed / replicate_id * (n_sim - replicate_id)
    message(sprintf(
      "\nWRS null diagnostic %s: %d/%d replicates; elapsed %s; ETA %s",
      names(designs)[task_id], replicate_id, n_sim,
      format_duration(elapsed), format_duration(remaining)
    ))
  }
}
close(progress)
raw <- do.call(rbind, raw)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
saveRDS(list(settings = list(n_sim = n_sim, task_id = task_id, seed = seed,
  alpha = 0.05, arm_sizes = arm_n, design = design, B = n_perm, rho = rhos),
  raw = raw),
  file.path(outdir, sprintf("task-%02d-of-%02d.rds", task_id, n_tasks)))
message("Saved ", nrow(raw), " null rows for ", names(designs)[task_id])
