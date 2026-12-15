# Effective-df (Satterthwaite / Wishart moment-matched) F reference for the WRS Wald test.
# nu = (tr(V^2) + tr(V)^2) / sum_i ||A_i - V/n||_F^2, A_i = c_i c_i' (c_i = contribution to V)
# T2 * (nu - q + 1) / (nu * q) ~ F(q, nu - q + 1)   (Hotelling-type)
args <- commandArgs(TRUE); design <- args[1]; nrep <- as.integer(args[2]); seed <- as.integer(args[3])
source("data-raw/exploratory/small-sample/engine.R"); source("data-raw/exploratory/small-sample/gen.R")
designs <- list(k3 = c(A = 30, B = 45, C = 60), k3x2 = c(A = 60, B = 90, C = 120),
  two_7_21 = c(A = 7, B = 21), two_14_14 = c(A = 14, B = 14), two_30_90 = c(A = 30, B = 90))
nn <- designs[[design]]; lev <- names(nn)
nu_hat <- function(contrib, V) {  # contrib: n x q rows c_i with V = sum c_i c_i'
  n <- nrow(contrib); dev <- sum(apply(contrib, 1, function(ci) sum((tcrossprod(ci) - V / n)^2)))
  (sum(V * t(V)) + sum(diag(V))^2) / dev }
fref <- function(G, V, nu) { q <- length(G); T2 <- drop(t(G) %*% solve(V) %*% G)
  nu <- max(nu, q + 0.5); pf(T2 * (nu - q + 1) / (nu * q), q, nu - q + 1, lower.tail = FALSE) }
one <- function(r) { set.seed(seed + r); d <- simulate(n = nn); p <- wrs_prep(d)
  do.call(rbind, lapply(0:1, function(rho) {
    s <- wrs_score(p, rho, lev); n <- s$n; psi <- s$psi; G <- s$G; q <- ncol(psi)
    V0 <- crossprod(psi) / n^2
    Gj <- matrix(t(sapply(seq_len(n), function(i) wrs_score(list(R = p$R[-i, , drop = FALSE],
      dN = p$dN[-i, , drop = FALSE], grp = p$grp[-i]), rho, lev)$G)), ncol = q)
    cj <- sqrt((n - 1) / n) * sweep(Gj, 2, colMeans(Gj)); Vj <- crossprod(cj)
    nu0 <- nu_hat(psi / n, V0); nuj <- nu_hat(cj, Vj)
    # late-time share of each subject's |psi| (t above 75th pct of event grid) and kurtosis of psi
    tt <- p$tt; late <- tt > quantile(tt, .75)
    dl <- colSums(p$dN) / colSums(p$R)
    data.frame(rho, rep = r, nu_hc0 = nu0, nu_jack = nuj, n = n,
      p_hc0 = pchisq(drop(t(G) %*% solve(V0) %*% G), q, lower.tail = FALSE),
      p_hc0_nuF = fref(G, V0, nu0), p_jack_nuF = fref(G, Vj, nuj),
      p_jack_nF = fref(G, Vj, n - length(lev) + q - 1 + 1),
      kurt_psi = mean(scale(psi[, 1])^4)) })) }
res <- do.call(rbind, parallel::mclapply(seq_len(nrep), one, mc.cores = 14))
saveRDS(res, sprintf("data-raw/exploratory/small-sample/results/df-%s.rds", design))
agg <- aggregate(cbind(hc0 = p_hc0 < .05, hc0_nuF = p_hc0_nuF < .05, jack_nuF = p_jack_nuF < .05,
  jack_nF = p_jack_nF < .05) ~ rho, res, mean)
cat(design, "\n"); print(cbind(agg[, 1, drop = FALSE], round(100 * agg[, -1], 2),
  med_nu_hc0 = tapply(res$nu_hc0, res$rho, median), med_nu_jack = tapply(res$nu_jack, res$rho, median),
  n = res$n[1], med_kurt_psi = tapply(res$kurt_psi, res$rho, median)))
