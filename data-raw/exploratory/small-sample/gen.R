# PSG-shaped generator copied from data-raw/wc-logrank-k-validation-simulation.R,
# with arguments for recording window, persistence and drift.
one_subject <- function(id, arm, multiplier = 1, win = c(360, 480), stay = .85,
                        frail_sd = .55, drift = 0, res = .5) {
  total <- 0; state <- stats::rbinom(1, 1, .5); frailty <- stats::rlnorm(1, 0, frail_sd)
  end <- floor(stats::runif(1, win[1], win[2]) / res) * res; g <- numeric()
  repeat {
    sc <- 2.4 * frailty * multiplier * (if (state) .55 else 1.8) * (1 + drift * total / 480)
    y <- ceiling(stats::rlnorm(1, log(sc), .4) / res) * res
    if (total + y >= end) { g <- c(g, end - total); break }
    g <- c(g, y); total <- total + y
    if (stats::runif(1) > stay) state <- 1 - state
  }
  data.frame(id = id, arm = arm, episode = seq_along(g), gap = g,
             status = c(rep(1L, length(g) - 1), 0L))
}
simulate <- function(n = c(A = 30, B = 45, C = 60), mult = NULL, win = NULL, ...) {
  a <- rep(names(n), n)
  if (is.null(mult)) mult <- stats::setNames(rep(1, length(n)), names(n))
  if (is.null(win)) win <- stats::setNames(rep(list(c(360, 480)), length(n)), names(n))
  do.call(rbind, lapply(seq_along(a), function(i)
    one_subject(i, a[i], mult[[a[i]]], win = win[[a[i]]], ...)))
}
