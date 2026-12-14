# Why do different recording lengths give significant WC log-rank tests?
# Factorial: drift (none / across-night) x windows (same / different) x analysis
# (full window / truncated to common 360-minute window). Same process in both arms.
source("data-raw/exploratory/small-sample/engine.R"); source("data-raw/exploratory/small-sample/gen.R")
truncate_at <- function(d, T0) {
  do.call(rbind, lapply(split(d, d$id), function(s) {
    end <- cumsum(s$gap); start <- end - s$gap
    keep <- start < T0; s <- s[keep, ]; end <- end[keep]
    last <- nrow(s)
    if (end[last] >= T0) { s$gap[last] <- T0 - (end[last] - s$gap[last]); s$status[last] <- 0L }
    s }))
}
hc0_p <- function(d, rho = 0) { s <- wrs_score(wrs_prep(d), rho, c("A", "B"))
  z <- s$G / sqrt(sum(s$psi^2) / s$n^2); 2 * pnorm(-abs(z)) }
cells <- expand.grid(drift = c(0, 2), windows = c("same", "different"),
                     analysis = c("full", "truncated_360"), stringsAsFactors = FALSE)
win_of <- function(w) if (w == "same") list(A = c(360, 500), B = c(360, 500)) else
  list(A = c(360, 420), B = c(440, 500))
nrep <- 1000
res <- do.call(rbind, lapply(seq_len(nrow(cells)), function(k) {
  cl <- cells[k, ]
  p <- unlist(parallel::mclapply(seq_len(nrep), function(r) { set.seed(5000 + r)
    d <- simulate(n = c(A = 20, B = 20), win = win_of(cl$windows), drift = cl$drift)
    if (cl$analysis == "truncated_360") d <- truncate_at(d, 360)
    hc0_p(d) }, mc.cores = 6))
  data.frame(cl, reject = mean(p < .05), mcse = sqrt(mean(p < .05) * (1 - mean(p < .05)) / nrep))
}))
print(res)
# Estimand check: WC curve from one huge sample per window, with and without drift
big <- function(win, drift) { set.seed(9); d <- simulate(n = c(A = 3000), win = list(A = win), drift = drift)
  p <- wrs_prep(d, group = "arm"); Rt <- colSums(p$R); dl <- colSums(p$dN) / Rt
  S <- cumprod(1 - dl); approx(p$tt, S, xout = c(2, 4, 8, 16), method = "constant", rule = 2)$y }
cat("\nLarge-sample WC S(t) at t = 2, 4, 8, 16 minutes\n")
for (dr in c(0, 2)) for (w in list(c(360, 420), c(440, 500))) {
  cat(sprintf("drift %d window %d-%d: %s\n", dr, w[1], w[2], paste(round(big(w, dr), 3), collapse = "  "))) }
