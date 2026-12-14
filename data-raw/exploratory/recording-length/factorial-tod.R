# Same factorial with the tod.R generator: no frailty, no burst states,
# lognormal sdlog 0.9, scale 2 * (1 + drift * elapsed / 480), 30-second epochs.
source("data-raw/exploratory/small-sample/engine.R")
subj <- function(id, arm, win, drift, frail_sd = 0) {
  C <- runif(1, win[1], win[2]); f <- rlnorm(1, 0, frail_sd); tot <- 0; g <- c()
  repeat { sc <- 2 * f * (1 + drift * tot / 480)
    y <- max(.5, ceiling(rlnorm(1, log(sc), .9) / .5) * .5)
    if (tot + y >= C) { g <- c(g, C - tot); break }; g <- c(g, y); tot <- tot + y }
  data.frame(id = id, arm = arm, episode = seq_along(g), gap = g, status = c(rep(1, length(g) - 1), 0)) }
truncate_at <- function(d, T0) do.call(rbind, lapply(split(d, d$id), function(s) {
  end <- cumsum(s$gap); keep <- end - s$gap < T0; s <- s[keep, ]; end <- end[keep]; L <- nrow(s)
  if (end[L] >= T0) { s$gap[L] <- T0 - (end[L] - s$gap[L]); s$status[L] <- 0 }; s }))
hc0_p <- function(d) { s <- wrs_score(wrs_prep(d), 0, c("A", "B"))
  2 * pnorm(-abs(s$G / sqrt(sum(s$psi^2) / s$n^2))) }
cells <- expand.grid(frail_sd = c(0, .55), drift = c(0, 2), windows = c("same", "different"),
  analysis = c("full", "truncated_360"), stringsAsFactors = FALSE)
nrep <- 1000
res <- do.call(rbind, lapply(seq_len(nrow(cells)), function(k) { cl <- cells[k, ]
  wA <- if (cl$windows == "same") c(360, 500) else c(360, 420)
  wB <- if (cl$windows == "same") c(360, 500) else c(440, 500)
  p <- unlist(parallel::mclapply(seq_len(nrep), function(r) { set.seed(7000 + r)
    d <- rbind(do.call(rbind, lapply(1:20, function(i) subj(i, "A", wA, cl$drift, cl$frail_sd))),
               do.call(rbind, lapply(21:40, function(i) subj(i, "B", wB, cl$drift, cl$frail_sd))))
    if (cl$analysis == "truncated_360") d <- truncate_at(d, 360)
    hc0_p(d) }, mc.cores = 6))
  data.frame(cl, reject = mean(p < .05)) }))
print(res)
