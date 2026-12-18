# Data generators for the recurSurvTests simulation benchmark.
#
# Each sim_*() function takes one design cell (a one-row data frame or a
# list with the cell's parameters) and returns a data frame in the package's
# long gap format: one row per gap, the terminal censored gap last within a
# subject, columns id, episode, gap, status, plus arm (two-group studies) or
# cause (RCIF studies). The true target is attached as attr(x, "truth"), a
# list with `null` (is the study's null hypothesis true in this cell?) and
# functions of gap time for the target curves.
#
# Each generator draws random numbers in exactly the order of the study script
# that produced the committed results (named under each function), so after
# set.seed(study$seed + 1e6 * k + r) it returns the same data set that script
# analyzed for cell k, replicate r. data-raw/benchmark/verify.R checks this.
#
# Do not change the order of random draws in a generator: that would break the
# match with the committed results. Add a new generator instead.

## ---------------------------------------------------------------------------
## Shared pieces
## ---------------------------------------------------------------------------
# Log gap = 2 + subject frailty N(0, 0.5) + gap noise N(0, 0.5), so the
# marginal log gap of a typical subject is N(2, 1).
.lognormal_surv <- function(t, mu = 2, sd = 1) {
  stats::pnorm(log(t), mu, sd, lower.tail = FALSE)
}

.subject_rows <- function(id, gaps, last_gap, ...) {
  # last_gap is computed by the caller exactly as the study script did
  # (follow-up minus sum(gaps), or minus a running total), so the data are
  # bit-identical to the committed runs.
  k <- length(gaps)
  data.frame(id = id, ..., episode = seq_len(k + 1),
             gap = c(gaps, last_gap), status = c(rep(1L, k), 0L))
}

## ---------------------------------------------------------------------------
## Cure fraction (data-raw/wc-logrank-cure/simulate.R)
## cell: n (total), cure_a, cure_b, mult_b
## ---------------------------------------------------------------------------
sim_cure <- function(g, rho_frail = 0.5) {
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
        y <- exp(2 + log(mult[i]) + a[i] +
                   stats::rnorm(1, 0, sqrt(1 - rho_frail)))
        if (tot + y > cc[i]) break
        gaps <- c(gaps, y)
        tot <- tot + y
      }
    }
    out[[i]] <- .subject_rows(i, gaps, cc[i] - sum(gaps), arm = arm[i])
  }
  d <- do.call(rbind, out)
  attr(d, "truth") <- list(
    null = g$cure_a == g$cure_b && g$mult_b == 1,
    # Typical subject's next gap: infinite (cured) with probability cure.
    surv = list(
      A = function(t) g$cure_a + (1 - g$cure_a) * .lognormal_surv(t),
      B = function(t) g$cure_b + (1 - g$cure_b) *
        .lognormal_surv(t, 2 + log(g$mult_b))
    )
  )
  d
}

## ---------------------------------------------------------------------------
## Informative dropout (data-raw/wc-dropout/simulate.R)
## cell: n (per arm), alpha_a, alpha_b, mult_b
## ---------------------------------------------------------------------------
.dropout_arm <- function(n, alpha, mult, arm, id0) {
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
    d <- .subject_rows(id0 + i, g, fu[i] - tot, arm = arm)
    d$dropped <- dd[i] < cc[i]
    d
  }))
}

sim_dropout <- function(g) {
  a <- .dropout_arm(g$n, g$alpha_a, 1, "A", 0L)
  b <- .dropout_arm(g$n, g$alpha_b, g$mult_b, "B", g$n)
  d <- rbind(a, b)
  attr(d, "truth") <- list(
    # Dropout does not change the target, so the null is equal gap laws.
    null = g$mult_b == 1,
    surv = list(A = function(t) .lognormal_surv(t),
                B = function(t) .lognormal_surv(t, 2 + log(g$mult_b)))
  )
  d
}

## ---------------------------------------------------------------------------
## Crossing and delayed effects (data-raw/wc-logrank-crossing/simulate.R)
## cell: n (per arm), shape ("null", "cross", "delayed"), s, p_cross
## ---------------------------------------------------------------------------
.crossing_transform <- function(L, g) {
  c0 <- 2 + stats::qnorm(g$p_cross)
  if (g$shape == "delayed") ifelse(L <= c0, L, c0 + g$s * (L - c0))
  else c0 + g$s * (L - c0)
}

sim_crossing <- function(g) {
  arm <- rep(c("A", "B"), each = g$n)
  N <- 2 * g$n
  a <- stats::rnorm(N, 0, sqrt(0.5))
  cc <- stats::runif(N, 20, 60)
  d <- do.call(rbind, lapply(seq_len(N), function(i) {
    gg <- numeric(0)
    tot <- 0
    repeat {
      L <- 2 + a[i] + stats::rnorm(1, 0, sqrt(0.5))
      if (arm[i] == "B") L <- .crossing_transform(L, g)
      y <- exp(L)
      if (tot + y > cc[i]) break
      gg <- c(gg, y)
      tot <- tot + y
    }
    .subject_rows(i, gg, cc[i] - tot, arm = arm[i])
  }))
  c0 <- 2 + stats::qnorm(g$p_cross)
  surv_b <- function(t) {
    # L_B is a monotone transform h(L) of L ~ N(2, 1): S_B(t) = S_A(h^-1(log t))
    l <- log(t)
    linv <- if (g$shape == "delayed") ifelse(l <= c0, l, c0 + (l - c0) / g$s)
            else c0 + (l - c0) / g$s
    stats::pnorm(linv, 2, 1, lower.tail = FALSE)
  }
  attr(d, "truth") <- list(
    null = g$s == 1,
    surv = list(A = function(t) .lognormal_surv(t), B = surv_b)
  )
  d
}

## ---------------------------------------------------------------------------
## RCIF cause patterns (data-raw/ss-rcif-causes/simulate.R)
## cell: n, b0, b1 (P(cause A | gap t) = expit(b0 + b1 (log t - 2)))
## ---------------------------------------------------------------------------
sim_rcif_causes <- function(g) {
  n <- g$n
  a <- stats::rnorm(n, 0, sqrt(0.5))
  cc <- stats::runif(n, 20, 60)
  d <- do.call(rbind, lapply(seq_len(n), function(i) {
    gg <- numeric(0)
    tot <- 0
    repeat {
      y <- exp(2 + a[i] + stats::rnorm(1, 0, sqrt(0.5)))
      if (tot + y > cc[i]) break
      gg <- c(gg, y)
      tot <- tot + y
    }
    k <- length(gg)
    pa <- stats::plogis(g$b0 + g$b1 * (log(gg) - 2))
    cs <- ifelse(stats::runif(k) < pa, "A", "B")
    data.frame(id = i, episode = seq_len(k + 1), gap = c(gg, cc[i] - tot),
               status = c(rep(1L, k), 0L), cause = c(cs, NA_character_))
  }))
  cif_a <- function(t) {
    vapply(t, function(tt) stats::integrate(function(l) {
      stats::dnorm(l - 2) * stats::plogis(g$b0 + g$b1 * (l - 2))
    }, -Inf, log(tt))$value, numeric(1))
  }
  attr(d, "truth") <- list(
    # Equal-cause null: F_A(t) = F_B(t) for all t
    null = g$b0 == 0 && g$b1 == 0,
    surv = list(all = function(t) .lognormal_surv(t)),
    cif = list(A = cif_a,
               B = function(t) stats::pnorm(log(t) - 2) - cif_a(t))
  )
  d
}
