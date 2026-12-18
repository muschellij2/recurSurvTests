# Null calibration of small-sample corrections for the WRS G_rho* score.
# Usage: Rscript calib.R <design> <nrep> <seed>
args <- commandArgs(TRUE); design <- args[1]; nrep <- as.integer(args[2]); seed <- as.integer(args[3])
source("data-raw/exploratory/small-sample/engine.R"); source("data-raw/exploratory/small-sample/gen.R")
designs <- list(
  k3   = list(n = c(A = 30, B = 45, C = 60)),
  k3x2 = list(n = c(A = 60, B = 90, C = 120)),
  two_7_21 = list(n = c(A = 7, B = 21)),
  two_14_14 = list(n = c(A = 14, B = 14)),
  two_30_90 = list(n = c(A = 30, B = 90)),
  k3_nofrail = list(n = c(A = 30, B = 45, C = 60), frail_sd = 0.05)
)
D <- designs[[design]]
ginv <- function(V) { e <- eigen((V + t(V)) / 2, TRUE); k <- e$values > 1e-10 * max(e$values, 1)
  list(inv = e$vectors[, k, drop = FALSE] %*% diag(1 / e$values[k], sum(k)) %*% t(e$vectors[, k, drop = FALSE]), r = sum(k)) }
qf <- function(G, V) { g <- ginv(V); c(stat = drop(t(G) %*% g$inv %*% G), df = g$r) }
one <- function(r) {
  set.seed(seed + r)
  d <- simulate(n = D$n, frail_sd = if (is.null(D$frail_sd)) .55 else D$frail_sd)
  p <- wrs_prep(d); lev <- names(D$n); K <- length(lev)
  out <- list()
  for (rho in 0:1) {
    s <- wrs_score(p, rho, lev); n <- s$n; psi <- s$psi; G <- s$G
    V0 <- crossprod(psi) / n^2
    # group-centered Welch-type covariance with n_g/(n_g-1)
    Vw <- Reduce(`+`, lapply(lev, function(l) { ii <- p$grp == l; ng <- sum(ii)
      pc <- sweep(psi[ii, , drop = FALSE], 2, colMeans(psi[ii, , drop = FALSE]))
      ng / (ng - 1) * crossprod(pc) })) / n^2
    # leave-one-subject-out jackknife
    Gj <- t(sapply(seq_len(n), function(i) {
      q <- list(R = p$R[-i, , drop = FALSE], dN = p$dN[-i, , drop = FALSE], grp = p$grp[-i])
      wrs_score(q, rho, lev)$G }))
    if (K == 2) Gj <- matrix(Gj, ncol = 1)
    Vj <- (n - 1) / n * crossprod(sweep(Gj, 2, colMeans(Gj)))
    t0 <- qf(G, V0); tw <- qf(G, Vw); tj <- qf(G, Vj)
    df <- t0[["df"]]
    # sign-flip wild bootstrap of fixed psi (HC0 studentised with flipped psi)
    B <- 499; sf <- replicate(B, { xi <- sample(c(-1, 1), n, TRUE); ps <- psi * xi
      qf(colMeans(ps), crossprod(ps) / n^2)[["stat"]] })
    # studentised label permutation (recompute full statistic)
    Bp <- 199; pm <- replicate(Bp, { q <- p; q$grp <- sample(p$grp)
      sp <- wrs_score(q, rho, lev); qf(sp$G, crossprod(sp$psi) / n^2)[["stat"]] })
    out[[rho + 1]] <- data.frame(rho = rho, rep = r,
      G = I(list(G)), V0 = I(list(V0)), Vw = I(list(Vw)), Vj = I(list(Vj)),
      p_hc0 = pchisq(t0[["stat"]], df, lower.tail = FALSE),
      p_hc1 = pchisq(t0[["stat"]] * (n - 1) / n, df, lower.tail = FALSE),
      p_hc0_F = pf(t0[["stat"]] / df, df, n - K, lower.tail = FALSE),
      p_welch = pchisq(tw[["stat"]], df, lower.tail = FALSE),
      p_welch_F = pf(tw[["stat"]] / df, df, n - K, lower.tail = FALSE),
      p_jack = pchisq(tj[["stat"]], df, lower.tail = FALSE),
      p_jack_F = pf(tj[["stat"]] / df, df, n - K, lower.tail = FALSE),
      p_signflip = (1 + sum(sf >= t0[["stat"]])) / (B + 1),
      p_perm = (1 + sum(pm >= t0[["stat"]])) / (Bp + 1),
      mean_m = mean(p$m), cv_m = sd(p$m) / mean(p$m))
  }
  do.call(rbind, out)
}
res <- parallel::mclapply(seq_len(nrep), one, mc.cores = 9)
res <- do.call(rbind, res)
dir.create("data-raw/exploratory/small-sample/results", FALSE)
saveRDS(res, sprintf("data-raw/exploratory/small-sample/results/%s-%d.rds", design, seed))
cat(design, "done\n")
