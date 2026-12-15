# PSG-shaped generator copied from data-raw/wc-logrank-k-validation-simulation.R,
# with arguments for recording window, persistence and drift.
# Copied from data-raw/exploratory/small-sample/gen.R (2026-12-14) and extended
# with `tail_q`/`tail_mult`: gaps above tail_q are stretched as
# tail_q + (y - tail_q) * tail_mult, which changes only the upper tail.
one_subject <- function(id, arm, multiplier = 1, win = c(360, 480), stay = .85,
                        frail_sd = .55, drift = 0, res = .5,
                        tail_q = Inf, tail_mult = 1, within_sd = .4,
                        renewal = FALSE) {
  total <- 0; state <- stats::rbinom(1, 1, .5); frailty <- stats::rlnorm(1, 0, frail_sd)
  end <- floor(stats::runif(1, win[1], win[2]) / res) * res; g <- numeric()
  repeat {
    burst <- if (renewal) 1 else if (state) .55 else 1.8
    sc <- 2.4 * frailty * multiplier * burst * (1 + drift * total / 480)
    y <- stats::rlnorm(1, log(sc), within_sd)
    if (y > tail_q) y <- tail_q + (y - tail_q) * tail_mult
    y <- ceiling(y / res) * res
    if (total + y >= end) { g <- c(g, end - total); break }
    g <- c(g, y); total <- total + y
    if (stats::runif(1) > stay) state <- 1 - state
  }
  data.frame(id = id, arm = arm, episode = seq_along(g), gap = g,
             status = c(rep(1L, length(g) - 1), 0L))
}
# `frail` and `within` are optional per-arm frailty and within-subject log-gap
# SDs (Behrens-Fisher designs, as in data-raw/wc-logrank-k-diagnostics).
simulate <- function(n = c(A = 30, B = 45, C = 60), mult = NULL, win = NULL,
                     tail = NULL, frail = NULL, within = NULL, ...) {
  a <- rep(names(n), n)
  if (is.null(mult)) mult <- stats::setNames(rep(1, length(n)), names(n))
  if (is.null(win)) win <- stats::setNames(rep(list(c(360, 480)), length(n)), names(n))
  do.call(rbind, lapply(seq_along(a), function(i)
    do.call(one_subject, c(list(i, a[i], mult[[a[i]]], win = win[[a[i]]],
                tail_mult = if (is.null(tail)) 1 else tail[[a[i]]]),
                if (!is.null(frail)) list(frail_sd = frail[[a[i]]]),
                if (!is.null(within)) list(within_sd = within[[a[i]]]),
                list(...)))))
}
