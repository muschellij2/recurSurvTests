# Diagnostics of the Wang-Chang assumptions (roadmap Phase 2).
#
# Notation used throughout this file:
# * m_i       number of observed gap rows for subject i (completed gaps plus the
#             terminal censored gap);
# * completed the completed recurrent gaps of subject i, i.e. the `status = 1`
#             rows, in episode order.  The terminal censored gap is a residual
#             time, not a gap, and is never permuted or paired.
#
# Exchangeability null.  Under the Wang-Chang working model, given a subject's
# frailty z and censoring time C, gaps are i.i.d. from F_z and C is independent
# of the gaps.  The probability of observing completed gaps y_1, ..., y_k and
# then being censored is prod_j f_z(y_j) * S_z(C - sum_j y_j), which is
# symmetric in (y_1, ..., y_k).  Hence, conditional on (z, C, k), the completed
# gaps are exchangeable, and the same holds after mixing over z and C.  Uniform
# random permutation of each subject's completed gaps, independently across
# subjects, is therefore an exact (finite-sample) reference distribution for any
# statistic of the ordered gaps, even though the window makes the gaps
# dependent (they must sum to at most C).

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

#' Completed gaps per subject
#'
#' @return A list with the validated data `d`, subject records `recs`, and
#'   `comp`, a list of numeric vectors of completed gaps in episode order.
#' @keywords internal
#' @noRd
.diag_prepare <- function(data, id, gap, status, episode) {
  d <- .validate_gap_data(data, id, gap, status, episode)
  recs <- .subject_records(d, id, gap, status)
  comp <- lapply(recs, function(r) as.numeric(r$gaps[r$status == 1]))
  names(comp) <- vapply(recs, function(r) as.character(r$id), character(1))
  list(d = d, recs = recs, comp = comp)
}

#' Validate the number of resamples
#' @keywords internal
#' @noRd
.diag_check_B <- function(B) {
  if (!is.numeric(B) || length(B) != 1L || is.na(B) || B < 19) {
    stop("B must be a single number >= 19")
  }
  as.integer(B)
}

#' Exact Monte-Carlo permutation p-values
#'
#' `obs` is a length-K vector and `null` a B x K matrix of statistics computed
#' on independent within-subject permutations. For two-sided p-values the
#' statistics are centered at the mean of all B + 1 values (observed and
#' permuted). Because that centre is a symmetric function of the B + 1 values,
#' which are exchangeable under the null, the resulting p-value is exactly
#' valid: P(p <= alpha) <= alpha.
#'
#' @keywords internal
#' @noRd
.diag_perm_p <- function(obs, null, alternative = "two.sided") {
  null <- as.matrix(null)
  out <- numeric(length(obs))
  for (k in seq_along(obs)) {
    z <- null[, k]
    ok <- is.finite(z)
    if (!is.finite(obs[k]) || !any(ok)) {
      out[k] <- NA_real_
      next
    }
    z <- z[ok]
    tol <- 1e-10 * max(1, abs(obs[k]))
    if (alternative == "two.sided") {
      ctr <- mean(c(obs[k], z))
      cnt <- sum(abs(z - ctr) >= abs(obs[k] - ctr) - tol)
    } else if (alternative == "greater") {
      cnt <- sum(z >= obs[k] - tol)
    } else {
      cnt <- sum(z <= obs[k] + tol)
    }
    out[k] <- (1 + cnt) / (1 + length(z))
  }
  out
}

#' Pearson correlation of each column pair of two matrices
#' @keywords internal
#' @noRd
.diag_colcor <- function(X, Y) {
  X <- sweep(X, 2, colMeans(X))
  Y <- sweep(Y, 2, colMeans(Y))
  den <- sqrt(colSums(X^2) * colSums(Y^2))
  r <- colSums(X * Y) / den
  r[!is.finite(r)] <- 0
  r
}

#' Random within-subject permutations of one vector, as an m x B matrix
#' @keywords internal
#' @noRd
.diag_perm_matrix <- function(y, B) {
  m <- length(y)
  if (m < 2L) {
    return(matrix(y, m, B))
  }
  idx <- vapply(seq_len(B), function(b) sample.int(m), integer(m))
  matrix(y[idx], m, B)
}

#' Permute completed gaps within each subject
#' @keywords internal
#' @noRd
.diag_permute <- function(comp) {
  lapply(comp, function(y) {
    if (length(y) > 1L) y[sample.int(length(y))] else y
  })
}

# ---------------------------------------------------------------------------
# wc_truncate_window()
# ---------------------------------------------------------------------------

#' Truncate recurrent gap-time histories to a common analysis window
#'
#' Censors every subject's recurrent-event history at elapsed time `window`
#' (time since the start of that subject's observation) and returns the result
#' in the package's long gap-time format. Gaps that start at or after `window`
#' are dropped, and the gap in progress at `window` becomes the terminal
#' censored gap.
#'
#' The Wang-Chang estimand is the average over subjects of the distribution of
#' *completed gaps observed inside that subject's window*. When the gap
#' distribution drifts with elapsed time (for example, longer sleep or wake
#' bouts later in the night) and the observation windows differ between
#' groups, the groups have genuinely different Wang-Chang curves even when the
#' underlying process is identical. Truncating every record to a common window
#' removes this recording-length confounding. It is recommended as a
#' sensitivity analysis whenever recording lengths differ by group; see also
#' [gap_drift_test()].
#'
#' In package simulations (`data-raw/dense-structures/drift_window/`; 30
#' subjects per arm, identical processes, the median gap drifting by a factor
#' of 2 or 3 over 8 hours, one arm's windows 1.5 or 2 times longer), every
#' test rejected in 98-100% of datasets without frailty and 13-68% with
#' frailty. After `window = "common"` the jackknife [wc_logrank()] rejected
#' 3.8-7.2%.
#'
#' @param data A data frame in long gap-time format with one row per observed
#'   gap.
#' @param window Either a positive number giving the elapsed-time window, or
#'   `"common"`, which uses the minimum total follow-up over subjects, so that
#'   every subject is observed for the full window.
#' @param id Character scalar naming the subject identifier column.
#' @param gap Character scalar naming the gap-duration column.
#' @param status Character scalar naming the event indicator column. Completed
#'   recurrent gaps are coded `1`; the final censored gap is coded `0`.
#' @param episode Optional character scalar naming the within-subject episode
#'   order column.
#'
#' @return A data frame with the same columns as `data`, ordered by subject and
#'   episode, in which each subject's history ends with a censored gap at
#'   `min(window, follow-up)`. The window used is stored in the attribute
#'   `"window"`.
#'
#' @details
#' The window is half-open, `[0, window)`: an event occurring exactly at
#' `window` is treated as censored, so the gap that ends at `window` becomes
#' the terminal censored gap. Subjects whose total follow-up is at most
#' `window` are returned unchanged. Columns other than `gap` and `status` are
#' copied from the retained rows, so episode numbers remain a prefix of the
#' original numbering.
#'
#' Truncation changes the estimand to the gap distribution within a common
#' window. Under a stationary renewal process this is the same as the
#' untruncated Wang-Chang target; under elapsed-time drift it is not, but it
#' is then the same for every subject and group.
#'
#' @references
#' Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent survival
#' function. *Journal of the American Statistical Association*, 94, 146-153.
#' \doi{10.1080/01621459.1999.10473831}.
#'
#' @seealso [gap_drift_test()], [wc_diagnostics()]
#'
#' @examples
#' dat <- data.frame(
#'   id = rep(1:3, c(4, 3, 2)),
#'   gap = c(2, 3, 4, 1, 5, 2, 1, 6, 3),
#'   status = c(1, 1, 1, 0, 1, 1, 0, 1, 0)
#' )
#' wc_truncate_window(dat, window = 6)
#' wc_truncate_window(dat, window = "common")
#'
#' @export
wc_truncate_window <- function(data, window = "common", id = "id",
                               gap = "gap", status = "status",
                               episode = NULL) {
  d <- .validate_gap_data(data, id, gap, status, episode)
  rows <- split(seq_len(nrow(d)), d[[id]], drop = TRUE)
  rows <- rows[order(vapply(rows, `[`, integer(1), 1L))]
  followup <- vapply(rows, function(ii) sum(d[[gap]][ii]), numeric(1))

  if (is.character(window)) {
    if (!identical(window, "common")) {
      stop("window must be a positive number or \"common\"")
    }
    window <- min(followup)
  }
  if (!is.numeric(window) || length(window) != 1L || !is.finite(window) ||
      window <= 0) {
    stop("window must be a positive number or \"common\"")
  }

  keep <- logical(nrow(d))
  new_gap <- as.numeric(d[[gap]])
  new_status <- d[[status]]
  for (ii in rows) {
    g <- as.numeric(d[[gap]][ii])
    end <- cumsum(g)
    start <- end - g
    k <- start < window
    if (!any(k)) {
      # Only possible when window <= 0, which is rejected above; keep the
      # first row as a zero-length censored gap for safety.
      k[1] <- TRUE
    }
    last <- max(which(k))
    keep[ii[k]] <- TRUE
    if (end[last] >= window) {
      new_gap[ii[last]] <- window - start[last]
      new_status[ii[last]] <- 0
    }
  }

  d[[gap]] <- new_gap
  d[[status]] <- new_status
  out <- d[keep, , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "window") <- window
  out
}

# ---------------------------------------------------------------------------
# wc_psh_contrast_test()
# ---------------------------------------------------------------------------

#' Per-subject pooled (PSH) risk-set and event components
#' @keywords internal
#' @noRd
.diag_psh_components <- function(recs, times) {
  n <- length(recs)
  nt <- length(times)
  R_i <- matrix(0, n, nt)
  dN_i <- matrix(0, n, nt)
  for (i in seq_len(n)) {
    g <- recs[[i]]$gaps
    s <- recs[[i]]$status
    R_i[i, ] <- colSums(outer(g, times, ">="))
    ev <- g[s == 1]
    if (length(ev)) {
      dN_i[i, ] <- colSums(outer(ev, times, "=="))
    }
  }
  list(R_i = R_i, dN_i = dN_i)
}

#' Product-limit survival from (B x T) risk and event matrices
#' @keywords internal
#' @noRd
.diag_pl <- function(risk, dN) {
  f <- ifelse(risk > 0, 1 - dN / risk, 1)
  f[f < 0] <- 0
  if (is.null(dim(f))) {
    return(cumprod(f))
  }
  if (ncol(f) == 1L) {
    return(f)
  }
  t(apply(f, 1, cumprod))
}

#' Wang-Chang versus pooled Kaplan-Meier (PSH) contrast diagnostic
#'
#' Compares the Wang-Chang (WC) marginal recurrent gap-time survival curve,
#' [wc_surv()], with the Pena-Strawderman-Hollander pooled product-limit curve,
#' [psh_surv()], computed on the same data. The two curves estimate the same
#' gap-time distribution when the number of observed gaps carries no
#' information about a subject's gap distribution. They separate when the
#' cluster size is informative, which in a fixed observation window is
#' typically caused by between-subject heterogeneity (frailty): subjects with
#' short gaps contribute many gaps, so the pooled curve over-represents them.
#'
#' This is a *diagnostic*, not a test of a fully specified model. A
#' significant result indicates informative cluster size or frailty, and so
#' favours the subject-weighted WC estimand over the gap-weighted pooled
#' Kaplan-Meier curve. A non-significant result does not establish that the
#' WC assumptions hold: it says nothing about gap order, serial dependence or
#' elapsed-time drift (see [gap_order_test()], [gap_serial_association()] and
#' [gap_drift_test()]).
#'
#' @inheritParams wc_truncate_window
#' @param tau Upper limit of the comparison range. The default `NULL` uses the
#'   90th percentile of completed gap times, which avoids the unstable right
#'   tail of both curves.
#' @param B Number of subject-bootstrap resamples (at least 19; 999 or more
#'   recommended).
#' @param seed Optional random-number seed.
#'
#' @return A list of class `"wc_diagnostic"` with components:
#'   * `results`: a data frame with one row per statistic (`"integrated"`,
#'     the signed integral of `S_WC(t) - S_PSH(t)` over `[0, tau]`, and
#'     `"supremum"`, the maximum of `|S_WC(t) - S_PSH(t)|` over event times up
#'     to `tau`), with the bootstrap standard error and p-value, and, for the
#'     integrated statistic, a delete-one-subject jackknife standard error
#'     with a `t` (`n - 1` df) p-value;
#'   * `curve`: the two curves, their difference and pointwise bootstrap
#'     standard errors at each event time up to `tau`;
#'   * `tau`, `B`, `n_subjects`.
#'
#' @details
#' Let `D(t) = S_WC(t) - S_PSH(t)`. The statistics are
#' `I = integral_0^tau D(t) dt` and `K = sup_{t <= tau} |D(t)|`, evaluated over
#' the completed-gap event times. Note that the PSH curve, as in
#' [psh_surv()], includes each subject's terminal censored gap, whereas WC
#' uses only completed gaps (except for subjects with no completed gap).
#'
#' **Null distribution.** There is no label to permute (both curves come from
#' the same subjects), so the null is approximated by the subject bootstrap
#' of the centered difference: whole subjects are resampled with replacement,
#' both curves are recomputed on the resample, and `D*(t) - D(t)` is used as a
#' draw from the null law of `D(t)`. Both estimators are smooth functionals of
#' the empirical distribution of independent subject histories, so this
#' bootstrap is consistent as the number of subjects grows; it is the same
#' resampling unit used by [recurrent_surv_ci()]. Resampling is implemented
#' with multinomial subject counts applied to per-subject risk-set and event
#' matrices on the observed event-time grid, which reproduces the curves of the
#' resampled data exactly at those times. The p-values are
#' `(1 + #{|I* - I| >= |I|}) / (B + 1)` and
#' `(1 + #{sup|D* - D| >= K}) / (B + 1)`.
#'
#' **Caveat: prefer [gap_frailty_test()] for testing.** In a finite window
#' the WC curve drops each subject's long-biased censored last gap while the
#' pooled curve keeps it, so `I` has a small bias even without frailty. The
#' centered bootstrap cannot see that bias. With dense data (many gaps per
#' subject) the bias is comparable to the standard error and grows relative to
#' it with the number of subjects. In package simulations of PSG-shaped null
#' data (about 140 gaps per subject), this bootstrap test rejected about 21%
#' of null samples at the 5% level with 20 and with 60 subjects, while
#' [gap_frailty_test()], which simulates the null within each subject's
#' window, rejected 5-7%. Use this function for the curves and their
#' difference, and [gap_frailty_test()] for the p-value. For the
#' integrated statistic a jackknife-`t` p-value, `I / se_jack` referred to a
#' `t` distribution with `n - 1` degrees of freedom, is also reported; in
#' small pilot simulations (20 subjects, stationary renewal, no frailty) it was
#' closer to nominal than the bootstrap p-value.
#'
#' @references
#' Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent survival
#' function. *Journal of the American Statistical Association*, 94, 146-153.
#' \doi{10.1080/01621459.1999.10473831}.
#'
#' Pena EA, Strawderman RL, Hollander M (2001). Nonparametric estimation with
#' recurrent event data. *Journal of the American Statistical Association*,
#' 96, 1299-1315. \doi{10.1198/016214501753381922}.
#'
#' Williamson JM, Datta S, Satten GA (2003). Marginal analyses of clustered
#' data when cluster size is informative. *Biometrics*, 59, 36-42.
#' \doi{10.1111/1541-0420.00005}.
#'
#' @seealso [wc_surv()], [psh_surv()], [wc_diagnostics()]
#'
#' @examples
#' set.seed(1)
#' sim <- do.call(rbind, lapply(1:15, function(i) {
#'   z <- exp(rnorm(1, 0, 0.7))
#'   g <- rexp(40, rate = z)
#'   end <- cumsum(g)
#'   k <- sum(end < 10) + 1
#'   g <- g[seq_len(k)]
#'   g[k] <- 10 - sum(g[-k])
#'   data.frame(id = i, gap = g, status = c(rep(1, k - 1), 0))
#' }))
#' wc_psh_contrast_test(sim, B = 199, seed = 2)$results
#'
#' @export
wc_psh_contrast_test <- function(data, id = "id", gap = "gap",
                                 status = "status", episode = NULL,
                                 tau = NULL, B = 999, seed = NULL) {
  B <- .diag_check_B(B)
  pr <- .diag_prepare(data, id, gap, status, episode)
  recs <- pr$recs
  n <- length(recs)
  all_events <- unlist(pr$comp, use.names = FALSE)
  if (!length(all_events)) {
    stop("No completed recurrent gaps")
  }
  if (is.null(tau)) {
    tau <- as.numeric(stats::quantile(all_events, 0.9, type = 7))
  }
  times <- .event_grid(recs, tau)
  if (!length(times)) {
    stop("No completed recurrent gaps within tau")
  }

  wc <- .wrs_components(recs, times)
  ps <- .diag_psh_components(recs, times)
  s_wc <- .diag_pl(colSums(wc$R_i), colSums(wc$dN_i))
  s_ps <- .diag_pl(colSums(ps$R_i), colSums(ps$dN_i))
  D <- s_wc - s_ps
  # Right-continuous step function, zero on [0, t_1): integrate to tau.
  widths <- diff(c(times, tau))
  I_obs <- sum(D * widths)
  K_obs <- max(abs(D))

  if (!is.null(seed)) {
    set.seed(seed)
  }
  cnt <- stats::rmultinom(B, n, rep(1 / n, n))
  tc <- t(cnt)
  Db <- .diag_pl(tc %*% wc$R_i, tc %*% wc$dN_i) -
    .diag_pl(tc %*% ps$R_i, tc %*% ps$dN_i)
  Delta <- sweep(Db, 2, D)
  I_b <- as.numeric(Db %*% widths)
  K_null <- apply(abs(Delta), 1, max)
  tol <- 1e-12

  # Delete-one-subject jackknife for the integrated statistic.
  jk <- 1 - diag(n)
  I_jk <- as.numeric(
    (.diag_pl(jk %*% wc$R_i, jk %*% wc$dN_i) -
       .diag_pl(jk %*% ps$R_i, jk %*% ps$dN_i)) %*% widths
  )
  se_jk <- sqrt((n - 1) / n * sum((I_jk - mean(I_jk))^2))
  p_jk <- if (se_jk > 0) {
    2 * stats::pt(-abs(I_obs / se_jk), df = n - 1)
  } else {
    NA_real_
  }

  results <- data.frame(
    statistic = c("integrated", "supremum"),
    estimate = c(I_obs, K_obs),
    std.error = c(stats::sd(I_b), NA_real_),
    p.value = c(
      (1 + sum(abs(I_b - I_obs) >= abs(I_obs) - tol)) / (B + 1),
      (1 + sum(K_null >= K_obs - tol)) / (B + 1)
    ),
    std.error_jackknife = c(se_jk, NA_real_),
    p.value_jackknife_t = c(p_jk, NA_real_),
    null = c("subject bootstrap of centered difference",
             "subject bootstrap of centered difference"),
    stringsAsFactors = FALSE
  )

  out <- list(
    method = "Wang-Chang vs pooled Kaplan-Meier (PSH) contrast diagnostic",
    results = results,
    curve = data.frame(
      time = times, surv_wc = s_wc, surv_psh = s_ps, difference = D,
      std.error = apply(Db, 2, stats::sd)
    ),
    tau = tau,
    B = B,
    n_subjects = n
  )
  class(out) <- c("wc_diagnostic", "list")
  out
}

# ---------------------------------------------------------------------------
# gap_order_test()
# ---------------------------------------------------------------------------

#' Order-specific gap equality and episode-trend diagnostic
#'
#' Tests whether the completed gap at a given order (by default the first) has
#' the same distribution as a subject's other completed gaps, and whether gap
#' length trends with episode number. Both are consequences of the
#' within-subject exchangeability (renewal given frailty) that the Wang-Chang
#' estimator assumes. A structural first gap, such as sleep-onset latency or a
#' first interval measured from an arbitrary origin, is the typical violation.
#'
#' @inheritParams wc_psh_contrast_test
#' @param order Positive integer: the gap order compared against the rest.
#' @param min_gaps Minimum number of completed gaps for a subject to enter the
#'   episode-trend statistic (default 3; a subject with two gaps has a
#'   within-subject Spearman correlation of exactly +1 or -1).
#' @param B Number of within-subject permutations (at least 19).
#'
#' @return A list of class `"wc_diagnostic"` whose `results` data frame has
#'   one row per statistic:
#'   * `"order_vs_rest"`: the standardized weighted log-rank score comparing
#'     order-`order` gaps with the subject's other completed gaps. Positive
#'     values mean the order-`order` gap tends to be *shorter* (higher hazard).
#'   * `"episode_trend"`: the mean over subjects of the within-subject Spearman
#'     correlation between episode number and gap length. Positive values mean
#'     gaps lengthen over successive episodes.
#'
#'   The list also contains the observed medians of order-`order` gaps and of
#'   the other completed gaps.
#'
#' @details
#' Only completed gaps (`status = 1`) are used; the terminal censored gap is a
#' residual time and is excluded.
#'
#' *Order statistic.* Every completed gap of subject `i` receives the
#' Wang-Chang weight `w_i = 1 / k_i`, where `k_i` is the subject's number of
#' completed gaps. With the weighted Nelson-Aalen cumulative hazard
#' `Lambda_w(t)` of the pooled completed gaps, the weighted-risk-set log-rank
#' score comparing order-`order` gaps with the rest is linear in the gap
#' labels, with gap score `a(y) = 1 - Lambda_w(y)`. The statistic is
#' `U = sum_i w_i {a(y_{i,order}) - mean_j a(y_ij)}` over subjects with at
#' least `max(2, order)` completed gaps, standardized by its exact permutation
#' variance `sum_i w_i^2 var_j a(y_ij)`.
#'
#' *Trend statistic.* The mean of within-subject Spearman correlations between
#' episode number and gap length over subjects with at least `min_gaps`
#' completed gaps. Subjects are weighted equally, matching the Wang-Chang
#' estimand.
#'
#' **Null distribution.** Under renewal given frailty with censoring
#' independent of the gaps, the joint law of a subject's completed gaps given
#' the observation window is symmetric in their order, even though the window
#' makes them dependent. Uniformly permuting the order of each subject's
#' completed gaps, independently across subjects, is therefore an exact null
#' for the exchangeability hypothesis. Monte-Carlo p-values
#' `(1 + #{|T* - c| >= |T - c|}) / (B + 1)`, with `c` the mean of the
#' observed and permuted statistics, are exactly valid for any `B`. Naive
#' tests that treat gaps as independent (for example, a Kendall's tau of gap
#' versus episode) are not valid, because the window induces negative
#' dependence among a subject's gaps.
#'
#' The order statistic is related to the nonparametric order-specific gap-time
#' tests of Lin and Ying (2001) and the trend analysis of Wang and Chen
#' (2000). Those methods handle censoring of later gaps directly; this
#' diagnostic instead conditions on the observed completed gaps and uses the
#' permutation null.
#'
#' @references
#' Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent survival
#' function. *Journal of the American Statistical Association*, 94, 146-153.
#' \doi{10.1080/01621459.1999.10473831}.
#'
#' Lin DY, Ying Z (2001). Nonparametric tests for the gap time distributions of
#' serial events based on censored data. *Biometrics*, 57, 369-375.
#' \doi{10.1111/j.0006-341X.2001.00369.x}.
#'
#' Wang MC, Chen YQ (2000). Nonparametric and semiparametric trend analysis for
#' stratified recurrence times. *Biometrics*, 56, 789-794.
#' \doi{10.1111/j.0006-341X.2000.00789.x}.
#'
#' @seealso [gap_serial_association()], [gap_drift_test()],
#'   [wc_diagnostics()]
#'
#' @examples
#' set.seed(3)
#' sim <- do.call(rbind, lapply(1:12, function(i) {
#'   g <- c(rexp(1, 0.3), rexp(30, 1))
#'   k <- sum(cumsum(g) < 12) + 1
#'   g <- g[seq_len(k)]
#'   g[k] <- 12 - sum(g[-k])
#'   data.frame(id = i, gap = g, status = c(rep(1, k - 1), 0))
#' }))
#' gap_order_test(sim, B = 199, seed = 4)$results
#'
#' @export
gap_order_test <- function(data, id = "id", gap = "gap", status = "status",
                           episode = NULL, order = 1L, min_gaps = 3L,
                           B = 999, seed = NULL) {
  B <- .diag_check_B(B)
  order <- as.integer(order)
  if (length(order) != 1L || is.na(order) || order < 1L) {
    stop("order must be a positive integer")
  }
  pr <- .diag_prepare(data, id, gap, status, episode)
  comp <- pr$comp
  k <- lengths(comp)

  # Weighted Nelson-Aalen on pooled completed gaps, weights 1 / k_i.
  yy <- unlist(comp, use.names = FALSE)
  ww <- rep(ifelse(k > 0, 1 / pmax(k, 1), 0), k)
  if (!length(yy)) {
    stop("No completed recurrent gaps")
  }
  ut <- sort(unique(yy))
  dN <- as.numeric(tapply(ww, factor(yy, levels = ut), sum))
  risk <- rev(cumsum(rev(dN)))
  Lambda <- cumsum(dN / risk)
  score <- function(y) 1 - Lambda[match(y, ut)]

  if (!is.null(seed)) {
    set.seed(seed)
  }

  # --- order-vs-rest statistic (linear; vectorized permutation) ----------
  use_o <- which(k >= max(2L, order))
  U_obs <- NA_real_
  z_obs <- NA_real_
  p_o <- NA_real_
  p_norm <- NA_real_
  med_k <- NA_real_
  med_rest <- NA_real_
  if (length(use_o)) {
    a_list <- lapply(comp[use_o], score)
    w_o <- 1 / k[use_o]
    abar <- vapply(a_list, mean, numeric(1))
    a_k <- vapply(a_list, `[`, numeric(1), order)
    U_obs <- sum(w_o * (a_k - abar))
    v_perm <- sum(w_o^2 * vapply(a_list, function(a) mean((a - mean(a))^2),
                                 numeric(1)))
    U_null <- numeric(B)
    for (j in seq_along(use_o)) {
      a <- a_list[[j]]
      U_null <- U_null + w_o[j] * (a[sample.int(length(a), B, replace = TRUE)] -
                                     abar[j])
    }
    if (v_perm > 0) {
      z_obs <- U_obs / sqrt(v_perm)
      p_norm <- 2 * stats::pnorm(-abs(z_obs))
      p_o <- .diag_perm_p(U_obs, matrix(U_null, ncol = 1))
    }
    med_k <- stats::median(vapply(comp[use_o], `[`, numeric(1), order))
    med_rest <- stats::median(unlist(lapply(comp[use_o], function(y) y[-order])))
  }

  # --- episode trend: mean within-subject Spearman ------------------------
  use_t <- which(k >= max(2L, as.integer(min_gaps)))
  T_obs <- NA_real_
  p_t <- NA_real_
  if (length(use_t)) {
    T_null <- numeric(B)
    T_sum <- 0
    for (i in use_t) {
      r <- rank(comp[[i]])
      jj <- seq_along(r)
      T_sum <- T_sum + .diag_colcor(matrix(jj), matrix(r))
      P <- .diag_perm_matrix(r, B)
      T_null <- T_null + .diag_colcor(matrix(jj, length(jj), B), P)
    }
    T_obs <- T_sum / length(use_t)
    T_null <- T_null / length(use_t)
    p_t <- .diag_perm_p(T_obs, matrix(T_null, ncol = 1))
  }

  results <- data.frame(
    statistic = c("order_vs_rest", "episode_trend"),
    estimate = c(z_obs, T_obs),
    p.value = c(p_o, p_t),
    p.value_normal = c(p_norm, NA_real_),
    n_subjects = c(length(use_o), length(use_t)),
    null = "within-subject permutation of completed-gap order",
    stringsAsFactors = FALSE
  )
  out <- list(
    method = "Gap-order and episode-trend exchangeability diagnostic",
    results = results,
    order = order,
    score = U_obs,
    median_order_gap = med_k,
    median_other_gaps = med_rest,
    B = B
  )
  class(out) <- c("wc_diagnostic", "list")
  out
}

# ---------------------------------------------------------------------------
# gap_serial_association()
# ---------------------------------------------------------------------------

#' Pooled lag-k association between completed gaps
#' @keywords internal
#' @noRd
.diag_lag_assoc <- function(comp, lags, method) {
  vapply(lags, function(L) {
    x <- unlist(lapply(comp, function(y) {
      if (length(y) > L) y[seq_len(length(y) - L)] else numeric()
    }), use.names = FALSE)
    z <- unlist(lapply(comp, function(y) {
      if (length(y) > L) y[(L + 1):length(y)] else numeric()
    }), use.names = FALSE)
    if (length(x) < 3L) {
      return(NA_real_)
    }
    r <- suppressWarnings(stats::cor(x, z, method = method))
    if (is.finite(r)) r else NA_real_
  }, numeric(1))
}

#' Serial association between successive completed gaps
#'
#' Estimates the lag-`k` association, `k` in `lags`, between a subject's
#' completed gaps `Y_j` and `Y_{j+k}`, pooling the within-subject pairs over
#' subjects, and compares each with its distribution under within-subject
#' exchangeability.
#'
#' Under the Wang-Chang working model (renewal given frailty), pooled
#' association between gaps of the same subject arises only from frailty and
#' is the same at every lag. Association that is elevated at lag 1 and decays
#' with lag indicates Markov-type serial dependence (for example persistent
#' burst and recovery states), which violates the Wang-Chang assumptions.
#'
#' @inheritParams gap_order_test
#' @param lags Positive integer lags.
#' @param method Either `"spearman"` (default) or `"kendall"`. Pooled
#'   Kendall's tau is computed with [stats::cor()], which is quadratic in the
#'   number of pairs and becomes slow for dense data.
#'
#' @return A list of class `"wc_diagnostic"` whose `results` data frame has
#'   one row per lag (`"lag_k"`) and, when at least two lags are requested, a
#'   `"lag_decay"` row. Columns are the observed association (`estimate`), its
#'   mean under the permutation null (`null_mean`), the excess
#'   `estimate - null_mean`, the permutation p-value, and the number of pairs.
#'   `lag_decay` is the lag-1 association minus the mean association at the
#'   remaining lags; it is zero in expectation under exchangeability and
#'   positive under decaying serial dependence.
#'
#' @details
#' Only completed gaps are used. The pooled correlation mixes within-pair and
#' between-subject comparisons, so frailty produces a positive association at
#' every lag even under exchangeability. Rather than comparing with zero, each
#' lag is compared with its permutation distribution: each subject's completed
#' gaps are permuted uniformly and independently across subjects, which keeps
#' the frailty-induced component and the window-induced dependence. As argued
#' in [gap_order_test()], this permutation null is exact under
#' exchangeability; p-values are two-sided with centring at the mean of the
#' observed and permuted statistics, which keeps them exactly valid. The same
#' permutation draws are used for all lags, so `lag_decay` is a valid joint
#' contrast.
#'
#' Censoring-adjusted estimators of serial Kendall's tau that target the
#' association of the underlying (uncensored) gap pairs are given by
#' Lakhal-Chaieb, Cook and Lin (2010) and Fu, Su and Chang (2016). This
#' function does not estimate that population quantity; it is a test of
#' exchangeability that conditions on the observed completed gaps.
#'
#' @references
#' Lakhal-Chaieb L, Cook RJ, Lin X (2010). Inverse probability of censoring
#' weighted estimates of Kendall's tau for gap time analyses. *Biometrics*,
#' 66, 1145-1152. \doi{10.1111/j.1541-0420.2010.01404.x}.
#'
#' Fu TC, Su DH, Chang SH (2016). Serial association analyses of recurrent gap
#' time data via Kendall's tau. *Biostatistics*, 17, 188-202.
#'
#' Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent survival
#' function. *Journal of the American Statistical Association*, 94, 146-153.
#' \doi{10.1080/01621459.1999.10473831}.
#'
#' @seealso [gap_order_test()], [wc_diagnostics()]
#'
#' @examples
#' set.seed(5)
#' sim <- do.call(rbind, lapply(1:12, function(i) {
#'   g <- rexp(40, exp(rnorm(1, 0, 0.5)))
#'   k <- sum(cumsum(g) < 15) + 1
#'   g <- g[seq_len(k)]
#'   g[k] <- 15 - sum(g[-k])
#'   data.frame(id = i, gap = g, status = c(rep(1, k - 1), 0))
#' }))
#' gap_serial_association(sim, lags = 1:2, B = 199, seed = 6)$results
#'
#' @export
gap_serial_association <- function(data, id = "id", gap = "gap",
                                   status = "status", episode = NULL,
                                   lags = 1:3,
                                   method = c("spearman", "kendall"),
                                   B = 999, seed = NULL) {
  B <- .diag_check_B(B)
  method <- match.arg(method)
  lags <- as.integer(lags)
  if (!length(lags) || anyNA(lags) || any(lags < 1L)) {
    stop("lags must be positive integers")
  }
  pr <- .diag_prepare(data, id, gap, status, episode)
  comp <- pr$comp
  obs <- .diag_lag_assoc(comp, lags, method)

  if (!is.null(seed)) {
    set.seed(seed)
  }
  null <- matrix(NA_real_, B, length(lags))
  for (b in seq_len(B)) {
    null[b, ] <- .diag_lag_assoc(.diag_permute(comp), lags, method)
  }
  n_pairs <- vapply(lags, function(L) {
    sum(pmax(lengths(comp) - L, 0L))
  }, numeric(1))

  stat_names <- paste0("lag_", lags)
  est <- obs
  nm <- colMeans(null, na.rm = TRUE)
  p <- .diag_perm_p(obs, null)
  if (length(lags) >= 2L) {
    dec_obs <- obs[1] - mean(obs[-1])
    dec_null <- null[, 1] - rowMeans(null[, -1, drop = FALSE])
    stat_names <- c(stat_names, "lag_decay")
    est <- c(est, dec_obs)
    nm <- c(nm, mean(dec_null, na.rm = TRUE))
    p <- c(p, .diag_perm_p(dec_obs, matrix(dec_null, ncol = 1)))
    n_pairs <- c(n_pairs, NA_real_)
  }

  results <- data.frame(
    statistic = stat_names,
    estimate = est,
    null_mean = nm,
    excess = est - nm,
    p.value = p,
    n_pairs = n_pairs,
    method = method,
    null = "within-subject permutation of completed-gap order",
    stringsAsFactors = FALSE
  )
  out <- list(
    method = "Serial association of completed gaps (exchangeability diagnostic)",
    results = results,
    lags = lags,
    B = B
  )
  class(out) <- c("wc_diagnostic", "list")
  out
}

# ---------------------------------------------------------------------------
# gap_drift_test()
# ---------------------------------------------------------------------------

#' Elapsed-time drift diagnostic for recurrent gaps
#'
#' Tests whether gap length is associated with the elapsed time at which the
#' gap starts (for example, time since lights-off or sleep onset). Under the
#' Wang-Chang working model the gap distribution does not change over a
#' subject's follow-up. Drift with elapsed time, combined with recording
#' windows that differ between groups, confounds Wang-Chang comparisons; see
#' [wc_truncate_window()].
#'
#' @inheritParams gap_order_test
#' @param per_subject Logical; if `TRUE`, also return per-subject
#'   correlations and least-squares slopes of gap length on start time.
#'
#' @return A list of class `"wc_diagnostic"` whose `results` data frame has
#'   one row (`"elapsed_time"`) giving the pooled within-subject correlation
#'   between gap start time and gap rank, its mean under the permutation null,
#'   and the permutation p-value. Positive values mean gaps lengthen as
#'   follow-up proceeds. With `per_subject = TRUE`, a `per_subject` data frame
#'   is added with each subject's correlation between start time and gap
#'   rank and the least-squares slope of gap length on start time.
#'
#' @details
#' The start time `s_ij` of completed gap `j` is the sum of the subject's
#' preceding gaps, measured from the start of that subject's observation.
#' Only completed gaps are used, and only subjects with at least `min_gaps` of
#' them. Let `r_ij` be the mid-rank of gap `y_ij` among all pooled completed
#' gaps. The statistic is the pooled within-subject correlation
#' `sum_ij (s_ij - mean_i s)(r_ij - mean_i r) /
#' sqrt(sum_ij (s_ij - mean_i s)^2 sum_ij (r_ij - mean_i r)^2)`, which uses
#' elapsed time on its own scale, so that subjects with longer windows carry
#' more information about drift. (A within-subject Spearman correlation with
#' start time would be identical to the episode-number trend of
#' [gap_order_test()], because start times are increasing in episode.)
#'
#' Even under exchangeability this correlation is not zero in expectation,
#' because start times are sums of the other gaps and the window bounds their
#' total. Each subject's completed gaps are therefore permuted, start times
#' recomputed from the permuted order, and the statistic recomputed; this
#' within-subject permutation null is exact under exchangeability (see
#' [gap_order_test()]).
#'
#' A Laplace-type trend test for a single recurrent-event process
#' (Lindqvist, Elvebakk and Heggland 2003) addresses a related question on the
#' calendar-time scale; this diagnostic stays on the gap-time scale.
#'
#' @references
#' Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent survival
#' function. *Journal of the American Statistical Association*, 94, 146-153.
#' \doi{10.1080/01621459.1999.10473831}.
#'
#' Wang MC, Chen YQ (2000). Nonparametric and semiparametric trend analysis for
#' stratified recurrence times. *Biometrics*, 56, 789-794.
#' \doi{10.1111/j.0006-341X.2000.00789.x}.
#'
#' Lindqvist BH, Elvebakk G, Heggland K (2003). The trend-renewal process for
#' statistical analysis of repairable systems. *Technometrics*, 45, 31-44.
#' \doi{10.1198/004017002188618671}.
#'
#' @seealso [wc_truncate_window()], [gap_order_test()], [wc_diagnostics()]
#'
#' @examples
#' set.seed(7)
#' sim <- do.call(rbind, lapply(1:12, function(i) {
#'   g <- numeric(); tot <- 0
#'   repeat {
#'     y <- rexp(1, 1 / (1 + tot / 10))
#'     if (tot + y >= 20) { g <- c(g, 20 - tot); break }
#'     g <- c(g, y); tot <- tot + y
#'   }
#'   data.frame(id = i, gap = g, status = c(rep(1, length(g) - 1), 0))
#' }))
#' gap_drift_test(sim, B = 199, seed = 8)$results
#'
#' @export
gap_drift_test <- function(data, id = "id", gap = "gap", status = "status",
                           episode = NULL, min_gaps = 3L,
                           per_subject = FALSE, B = 999, seed = NULL) {
  B <- .diag_check_B(B)
  pr <- .diag_prepare(data, id, gap, status, episode)
  comp <- pr$comp
  k <- lengths(comp)
  use <- which(k >= max(2L, as.integer(min_gaps)))

  # Pooled mid-ranks of all completed gaps, attached to the gaps.
  rk_all <- rank(unlist(comp, use.names = FALSE))
  rk <- split(rk_all, rep(seq_along(comp), k))
  rk_list <- vector("list", length(comp))
  rk_list[as.integer(names(rk))] <- rk

  if (!is.null(seed)) {
    set.seed(seed)
  }
  obs <- NA_real_
  p <- NA_real_
  nm <- NA_real_
  if (length(use)) {
    num_o <- 0
    ds_o <- 0
    dr <- 0
    num_b <- numeric(B)
    ds_b <- numeric(B)
    for (i in use) {
      y <- comp[[i]]
      r <- rk_list[[i]]
      m <- length(y)
      rc <- r - mean(r)
      dr <- dr + sum(rc^2)
      s <- cumsum(y) - y
      sc <- s - mean(s)
      num_o <- num_o + sum(sc * rc)
      ds_o <- ds_o + sum(sc^2)
      idx <- vapply(seq_len(B), function(b) sample.int(m), integer(m))
      idx <- matrix(idx, m, B)
      Py <- matrix(y[idx], m, B)
      Pr <- matrix(rc[idx], m, B)
      S <- apply(Py, 2, cumsum) - Py
      S <- sweep(S, 2, colMeans(S))
      num_b <- num_b + colSums(S * Pr)
      ds_b <- ds_b + colSums(S^2)
    }
    obs <- if (ds_o > 0 && dr > 0) num_o / sqrt(ds_o * dr) else NA_real_
    null <- ifelse(ds_b > 0 & dr > 0, num_b / sqrt(ds_b * dr), NA_real_)
    nm <- mean(null, na.rm = TRUE)
    p <- .diag_perm_p(obs, matrix(null, ncol = 1))
  }

  results <- data.frame(
    statistic = "elapsed_time",
    estimate = obs,
    null_mean = nm,
    excess = obs - nm,
    p.value = p,
    n_subjects = length(use),
    null = "within-subject permutation of completed-gap order",
    stringsAsFactors = FALSE
  )
  out <- list(
    method = "Elapsed-time drift diagnostic (exchangeability)",
    results = results,
    B = B
  )
  if (isTRUE(per_subject)) {
    out$per_subject <- data.frame(
      id = names(comp),
      n_completed = k,
      correlation = vapply(seq_along(comp), function(i) {
        y <- comp[[i]]
        s <- cumsum(y) - y
        if (length(y) >= 2L && stats::var(s) > 0 &&
            stats::var(rk_list[[i]]) > 0) {
          stats::cor(s, rk_list[[i]])
        } else {
          NA_real_
        }
      }, numeric(1)),
      slope = vapply(comp, function(y) {
        s <- cumsum(y) - y
        if (length(y) >= 2L && stats::var(s) > 0) {
          stats::cov(s, y) / stats::var(s)
        } else {
          NA_real_
        }
      }, numeric(1)),
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  }
  class(out) <- c("wc_diagnostic", "list")
  out
}

# ---------------------------------------------------------------------------
# wc_diagnostics()
# ---------------------------------------------------------------------------

#' Diagnostics of the Wang-Chang assumptions
#'
#' Runs the Wang-Chang assumption diagnostics and returns one tidy data frame:
#' the WC versus pooled Kaplan-Meier contrast ([wc_psh_contrast_test()]), the
#' gap-order and episode-trend tests ([gap_order_test()]), lag-wise serial
#' association ([gap_serial_association()]), elapsed-time drift
#' ([gap_drift_test()]), and descriptive summaries of the number of gaps per
#' subject. When `group` is supplied, it also reports the kurtosis of the
#' subject-level contributions `psi` of [wc_logrank()].
#'
#' @inheritParams gap_order_test
#' @inheritParams wc_psh_contrast_test
#' @param group Optional character scalar naming a two-level subject-level
#'   group column, used only for the [wc_logrank()] contribution kurtosis.
#' @param lags Lags passed to [gap_serial_association()].
#' @param rho Rank weight passed to [wc_logrank()].
#' @param B Number of permutations and bootstrap resamples per diagnostic.
#'
#' @return A data frame with columns `diagnostic`, `statistic`, `estimate`,
#'   `p.value` and `interpretation`. Diagnostics are computed on all subjects
#'   pooled over groups. Summary rows (`m_summary`, `completed_gaps`,
#'   `psi_kurtosis`) have `p.value = NA`.
#'
#' @details
#' Rows and their reading:
#' * `frailty` and `wc_vs_psh`: the overdispersion and Wang-Chang-minus-pooled
#'   area statistics of [gap_frailty_test()], both referred to its renewal-null
#'   simulation. Significance indicates between-subject heterogeneity or
#'   informative cluster size; it supports using WC rather than pooled
#'   Kaplan-Meier and is not by itself a violation of WC (but see the caveat
#'   in [gap_frailty_test()] about other departures from renewal).
#' * `gap_order`, `serial_association`, `elapsed_drift`: significance
#'   indicates a violation of within-subject exchangeability, the key WC
#'   assumption. All use the exact within-subject permutation null described
#'   in [gap_order_test()].
#' * `psi_kurtosis`: the standardized kurtosis (normal = 3) of the centered
#'   subject contributions of [wc_logrank()]. Heavy tails (large values)
#'   signal that the Wald variance will be unstable with few subjects.
#' * `completed_gaps`: the share of subjects with no completed gap (`m = 1`),
#'   with exactly one completed gap, and with the package's `m* = 1` (either
#'   case). Subjects with `m* = 1` carry no information for the
#'   within-subject diagnostics.
#' * `m_summary`: the distribution of the number of gap rows `m` per subject.
#'
#' No multiplicity adjustment is applied.
#'
#' @references
#' Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent survival
#' function. *Journal of the American Statistical Association*, 94, 146-153.
#' \doi{10.1080/01621459.1999.10473831}.
#'
#' Luo X, Huang CY (2011). Analysis of recurrent gap time data using the
#' weighted risk-set method and the modified within-cluster resampling method.
#' *Statistics in Medicine*, 30, 301-311. \doi{10.1002/sim.4074}.
#'
#' Williamson JM, Datta S, Satten GA (2003). Marginal analyses of clustered
#' data when cluster size is informative. *Biometrics*, 59, 36-42.
#' \doi{10.1111/1541-0420.00005}.
#'
#' Lin DY, Ying Z (2001). Nonparametric tests for the gap time distributions of
#' serial events based on censored data. *Biometrics*, 57, 369-375.
#' \doi{10.1111/j.0006-341X.2001.00369.x}.
#'
#' Lakhal-Chaieb L, Cook RJ, Lin X (2010). Inverse probability of censoring
#' weighted estimates of Kendall's tau for gap time analyses. *Biometrics*,
#' 66, 1145-1152. \doi{10.1111/j.1541-0420.2010.01404.x}.
#'
#' @seealso [wc_truncate_window()]
#'
#' @examples
#' set.seed(9)
#' sim <- do.call(rbind, lapply(1:16, function(i) {
#'   g <- rexp(40, exp(rnorm(1, 0, 0.5)))
#'   k <- sum(cumsum(g) < 15) + 1
#'   g <- g[seq_len(k)]
#'   g[k] <- 15 - sum(g[-k])
#'   data.frame(id = i, gap = g, status = c(rep(1, k - 1), 0),
#'              arm = if (i <= 8) "A" else "B")
#' }))
#' wc_diagnostics(sim, group = "arm", lags = 1:2, B = 99, seed = 10)
#'
#' @export
wc_diagnostics <- function(data, group = NULL, id = "id", gap = "gap",
                           status = "status", episode = NULL, tau = NULL,
                           order = 1L, lags = 1:3, rho = 0, B = 999,
                           seed = NULL) {
  B <- .diag_check_B(B)
  pr <- .diag_prepare(data, id, gap, status, episode)
  if (!is.null(seed)) {
    set.seed(seed)
  }
  args <- list(data = pr$d, id = id, gap = gap, status = status, B = B)

  rows <- list()
  add <- function(diagnostic, res, interp) {
    rows[[length(rows) + 1L]] <<- data.frame(
      diagnostic = diagnostic,
      statistic = res$statistic,
      estimate = res$estimate,
      p.value = if (is.null(res$p.value)) NA_real_ else res$p.value,
      interpretation = interp,
      stringsAsFactors = FALSE
    )
  }

  # Both rows use the renewal-null simulation of gap_frailty_test(); the
  # subject bootstrap of wc_psh_contrast_test() is liberal for dense data.
  fr <- do.call(gap_frailty_test, c(args, list(tau = tau)))
  add("frailty", fr$results[1, ],
      "small p: between-subject heterogeneity (or another departure from renewal)")
  add("wc_vs_psh", fr$results[2, ],
      "small p: informative cluster size/frailty; favours WC over pooled KM")

  go <- do.call(gap_order_test, c(args, list(order = order)))
  add("gap_order", go$results,
      "small p: gap order matters; violates within-subject exchangeability")

  sa <- do.call(gap_serial_association, c(args, list(lags = lags)))
  add("serial_association", sa$results,
      "small p: serial dependence beyond frailty; violates exchangeability")

  dr <- do.call(gap_drift_test, args)
  add("elapsed_drift", dr$results,
      "small p: gap length drifts with elapsed time; consider wc_truncate_window()")

  if (!is.null(group)) {
    lr_tau <- if (is.null(tau)) Inf else tau
    lr <- .quiet_size_check(wc_logrank(pr$d, group = group, id = id,
                     gap = gap, status = status, rho = rho, tau = lr_tau,
                     inference = "asymptotic"))
    psi <- lr$subject_influence$psi
    psi <- psi - mean(psi)
    m2 <- mean(psi^2)
    kurt <- if (m2 > 0) mean(psi^4) / m2^2 else NA_real_
    add("psi_kurtosis",
        data.frame(statistic = "kurtosis", estimate = kurt, p.value = NA_real_),
        "standardized kurtosis of wc_logrank subject contributions (normal = 3)")
  }

  m <- vapply(pr$recs, function(r) r$m, numeric(1))
  add("completed_gaps",
      data.frame(
        statistic = c("share_m_eq_1", "share_one_completed", "share_mstar_eq_1"),
        estimate = c(mean(m == 1), mean(m == 2), mean(m <= 2)),
        p.value = NA_real_
      ),
      "share of subjects (no / one completed gap) with no within-subject information")
  qs <- stats::quantile(m, c(0, 0.25, 0.5, 0.75, 1), names = FALSE)
  add("m_summary",
      data.frame(
        statistic = c("n_subjects", "mean", "min", "q25", "median", "q75", "max"),
        estimate = c(length(m), mean(m), qs),
        p.value = NA_real_
      ),
      "number of gap rows m per subject")

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' @export
print.wc_diagnostic <- function(x, ...) {
  cat(x$method, "\n\n")
  print(.fmt_p_cols(x$results, 4), row.names = FALSE)
  invisible(x)
}

# ---------------------------------------------------------------------------
# gap_frailty_test()
# ---------------------------------------------------------------------------

#' Test for between-subject heterogeneity (frailty) in recurrent gap times
#'
#' Tests the null hypothesis that every subject's gaps form a renewal process
#' with one common gap distribution (no frailty and no informative cluster
#' size) against between-subject heterogeneity. The null distribution is
#' simulated under that hypothesis: gaps are redrawn from the pooled
#' Kaplan-Meier estimate of the common gap distribution and laid down inside
#' each subject's own observation window, so window lengths, censoring of the
#' last gap and small-sample bias are all reproduced.
#'
#' @inheritParams wc_psh_contrast_test
#' @param B Number of null simulations (at least 19; 999 or more
#'   recommended).
#'
#' @return A list of class `"wc_diagnostic"` with `results`, a data frame with
#'   one row per statistic:
#'   * `"overdispersion"`: `D = sum_i (sum_j M_ij)^2 / sum_i N_i`, where
#'     `M_ij = delta_ij - Lambda(X_ij)` are gap-time martingale residuals from
#'     the pooled Nelson-Aalen estimate and `N_i` is subject `i`'s number of
#'     completed gaps. `D` is near 1 without frailty and larger with it;
#'     one-sided p-value.
#'   * `"wc_vs_psh"`: the signed area `I = integral_0^tau (S_WC - S_PSH)`, as
#'     in [wc_psh_contrast_test()]; two-sided p-value.
#'
#'   Each row gives the observed value, the mean of the simulated null values
#'   and the Monte-Carlo p-value `(1 + #{null as or more extreme}) / (B + 1)`.
#'   Also returned: `tau`, `B`, `n_subjects`.
#'
#' @details
#' **Statistics.** Under the null, each gap's counting-process martingale
#' `M_ij` has mean zero and the subject sum `sum_j M_ij` has variance
#' `E(N_i)`, so `E(sum_i (sum_j M_ij)^2) = E(sum_i N_i)`. A shared frailty
#' makes a subject's gaps all short or all long, so the subject sums are
#' overdispersed and `D > 1`. The numerator `sum_i (sum_j M_ij)^2` is the
#' leading term of the Commenges and Andersen (1995) score statistic for a
#' frailty variance of zero, `T = sum_i (sum_j M_ij)^2 - N + int sum_i p_i^2
#' dN` (their Equation 2), with subjects as their groups and gaps as group
#' members. `D` scales by the number of events `N` instead of subtracting `N`
#' and the small correction term. Without covariates their statistic reduces
#' to the within-group pairwise correlation of martingale residuals (their
#' Section 4), so `D - 1` measures the within-subject correlation of gap
#' residuals. Their asymptotic variance assumes parallel censoring within a
#' group; recurrent gaps are censored serially, so `D` is calibrated here by
#' simulating the renewal null instead. The `wc_vs_psh` statistic measures the consequence of
#' frailty for estimation: in a fixed window, subjects with short gaps
#' contribute more gaps, so the pooled curve sits below the Wang-Chang curve.
#'
#' **Why a null simulation.** The subject bootstrap in
#' [wc_psh_contrast_test()] resamples the observed (possibly heterogeneous)
#' subjects and is liberal with about 20 subjects. Simulating from the fitted
#' null removes that problem. The test is exact up to Monte-Carlo error and
#' the estimation of the common gap distribution, which is consistent as the
#' number of gaps grows.
#'
#' **What a rejection means.** The null is the whole renewal model, not just
#' "no frailty". Serial dependence between successive gaps, elapsed-time
#' drift, or a first gap with a different distribution can also produce
#' rejections. In package simulations of PSG-shaped data with a persistent
#' two-state gap process and no frailty, the test rejected 93-95% of samples
#' with 20 subjects and 100% with 60. Check those with [gap_serial_association()],
#' [gap_drift_test()] and [gap_order_test()] before attributing a rejection
#' to frailty.
#'
#' **Assumptions.** Each subject's window is its total follow-up, the sum of
#' its gaps, and observation starts at a renewal (an event or the start of
#' the process). Mass of the pooled Kaplan-Meier curve beyond its largest
#' event time is placed at infinity, so such draws are censored at the end of
#' the window.
#'
#' @references
#' Commenges D, Andersen PK (1995). Score test of homogeneity for survival
#' data. *Lifetime Data Analysis*, 1(2), 145-156. \doi{10.1007/BF00985764}.
#'
#' Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent survival
#' function. *Journal of the American Statistical Association*, 94, 146-153.
#' \doi{10.1080/01621459.1999.10473831}.
#'
#' Pena EA, Strawderman RL, Hollander M (2001). Nonparametric estimation with
#' recurrent event data. *Journal of the American Statistical Association*,
#' 96, 1299-1315. \doi{10.1198/016214501753381922}.
#'
#' @seealso [wc_psh_contrast_test()], [wc_diagnostics()]
#'
#' @examples
#' set.seed(1)
#' sim <- do.call(rbind, lapply(1:20, function(i) {
#'   z <- exp(rnorm(1, 0, 0.7))
#'   g <- rexp(40, rate = z)
#'   k <- sum(cumsum(g) < 10) + 1
#'   g <- g[seq_len(k)]
#'   g[k] <- 10 - sum(g[-k])
#'   data.frame(id = i, gap = g, status = c(rep(1, k - 1), 0))
#' }))
#' gap_frailty_test(sim, B = 199, seed = 2)$results
#'
#' @export
gap_frailty_test <- function(data, id = "id", gap = "gap", status = "status",
                             episode = NULL, tau = NULL, B = 999,
                             seed = NULL) {
  B <- .diag_check_B(B)
  pr <- .diag_prepare(data, id, gap, status, episode)
  recs <- pr$recs
  n <- length(recs)
  all_events <- unlist(pr$comp, use.names = FALSE)
  if (length(all_events) < 2) stop("At least two completed gaps are needed")
  if (is.null(tau)) {
    tau <- as.numeric(stats::quantile(all_events, 0.9, type = 7))
  }
  times <- sort(unique(all_events[all_events <= tau]))
  if (!length(times)) stop("No completed recurrent gaps within tau")

  # Observed data as flat vectors; WC uses the package's used gaps (1/m*).
  sid <- rep.int(seq_len(n), vapply(recs, function(r) r$m, integer(1)))
  x <- unlist(lapply(recs, function(r) r$gaps), use.names = FALSE)
  dlt <- unlist(lapply(recs, function(r) r$status), use.names = FALSE)
  used <- unlist(lapply(recs, function(r) seq_len(r$m) <= r$mstar),
                 use.names = FALSE)
  w_wc <- unlist(lapply(recs, function(r) rep(1 / r$mstar, r$m)),
                 use.names = FALSE)
  obs <- .frailty_stats(x, dlt, sid, used, w_wc, n, times, tau)

  # Null model: pooled Kaplan-Meier (all gaps, unit weights).
  ev_t <- sort(unique(x[dlt == 1]))
  s_pl <- .wkm_grid(x, dlt, rep(1, length(x)), ev_t)
  mass <- -diff(c(1, s_pl))
  atoms <- c(ev_t, Inf)
  prob <- pmax(c(mass, s_pl[length(s_pl)]), 0)
  win <- vapply(recs, function(r) r$followup, numeric(1))

  if (!is.null(seed)) set.seed(seed)
  null <- matrix(NA_real_, B, 2)
  K0 <- max(8L, 2L * max(vapply(recs, function(r) r$m, integer(1))))
  for (b in seq_len(B)) {
    sim <- .renewal_draw(atoms, prob, win, K0)
    null[b, ] <- .frailty_stats(sim$x, sim$d, sim$id, sim$used, sim$w, n,
                                times, tau)
  }
  ok <- stats::complete.cases(null)
  null <- null[ok, , drop = FALSE]
  Bv <- nrow(null)
  tol <- 1e-12
  p_over <- (1 + sum(null[, 1] >= obs[1] - tol)) / (Bv + 1)
  ctr <- mean(null[, 2])
  p_area <- (1 + sum(abs(null[, 2] - ctr) >= abs(obs[2] - ctr) - tol)) /
    (Bv + 1)

  results <- data.frame(
    statistic = c("overdispersion", "wc_vs_psh"),
    estimate = obs,
    null_mean = c(mean(null[, 1]), ctr),
    p.value = c(p_over, p_area),
    alternative = c("greater", "two.sided"),
    null = "renewal simulation from pooled Kaplan-Meier",
    stringsAsFactors = FALSE
  )
  out <- list(
    method = "Renewal-null test for between-subject heterogeneity (frailty)",
    results = results, null_draws = null, tau = tau, B = Bv, n_subjects = n
  )
  class(out) <- c("wc_diagnostic", "list")
  out
}

#' Weighted product-limit survival evaluated at a time grid
#'
#' `S(t) = prod_{t_k <= t} (1 - dN_k / R_k)` with weighted risk
#' `R(t) = sum w I(x >= t)` and weighted events `dN(t) = sum w d I(x = t)`.
#' @keywords internal
#' @noRd
.wkm_grid <- function(x, d, w, times) {
  o <- order(x)
  xs <- x[o]
  rc <- c(rev(cumsum(rev(w[o]))), 0)
  risk <- rc[findInterval(times, xs, left.open = TRUE) + 1L]
  ev <- d == 1
  k <- match(x[ev], times)
  keep <- !is.na(k)
  dN <- numeric(length(times))
  if (any(keep)) {
    s <- rowsum(w[ev][keep], k[keep])
    dN[as.integer(rownames(s))] <- s[, 1]
  }
  f <- ifelse(risk > 0, 1 - dN / risk, 1)
  cumprod(pmax(f, 0))
}

#' Overdispersion and WC-PSH area statistics for gap_frailty_test()
#' @keywords internal
#' @noRd
.frailty_stats <- function(x, d, sid, used, w_wc, n, times, tau) {
  # Pooled Nelson-Aalen on the gap scale, all gaps with unit weight.
  ev_t <- sort(unique(x[d == 1]))
  o <- order(x)
  rc <- c(rev(seq_along(x)), 0)
  risk <- rc[findInterval(ev_t, x[o], left.open = TRUE) + 1L]
  dN <- tabulate(match(x[d == 1], ev_t), nbins = length(ev_t))
  cumhaz <- cumsum(dN / risk)
  Lam <- c(0, cumhaz)[findInterval(x, ev_t) + 1L]
  Msum <- rowsum(d - Lam, sid)[, 1]
  Nsum <- rowsum(d, sid)[, 1]
  over <- if (sum(Nsum) > 0) sum(Msum^2) / sum(Nsum) else NA_real_

  s_wc <- .wkm_grid(x[used], d[used], w_wc[used], times)
  s_ps <- .wkm_grid(x, d, rep(1, length(x)), times)
  area <- sum((s_wc - s_ps) * diff(c(times, tau)))
  c(over, area)
}

#' Simulate renewal gaps inside fixed observation windows
#'
#' Gaps are drawn from the discrete distribution `atoms`/`prob`; a subject's
#' gaps are recorded until their running sum reaches its window, and the last
#' gap is censored at the window end.
#' @keywords internal
#' @noRd
.renewal_draw <- function(atoms, prob, win, K0) {
  n <- length(win)
  G <- matrix(atoms[sample.int(length(atoms), n * K0, replace = TRUE,
                               prob = prob)], n, K0)
  cs <- t(apply(G, 1, cumsum))
  if (n == 1L) cs <- matrix(cs, 1)
  while (any(cs[, ncol(cs)] < win)) {
    G2 <- matrix(atoms[sample.int(length(atoms), n * K0, replace = TRUE,
                                  prob = prob)], n, K0)
    G <- cbind(G, G2)
    cs <- cbind(cs, cs[, ncol(cs)] + t(apply(G2, 1, cumsum)))
  }
  done <- cs < win                     # completed gaps (monotone in column)
  k <- rowSums(done)
  last_end <- ifelse(k > 0, cs[cbind(seq_len(n), pmax(k, 1L))], 0)
  ev_id <- row(G)[done]
  ev_x <- G[done]
  id <- c(ev_id, seq_len(n))
  xx <- c(ev_x, win - last_end)
  dd <- c(rep(1, length(ev_x)), rep(0, n))
  o <- order(id, -dd)
  id <- id[o]; xx <- xx[o]; dd <- dd[o]
  m <- k + 1L
  mstar <- ifelse(m == 1L, 1L, m - 1L)
  used <- dd == 1 | m[id] == 1L
  list(x = xx, d = dd, id = id, used = used, w = 1 / mstar[id])
}
