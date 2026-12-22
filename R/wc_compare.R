# Richer comparisons of Wang-Chang (WC) recurrent gap-time survival curves.
#
# Estimand reminder (see AGENTS.md): every function in this file targets the
# Wang-Chang marginal recurrent *gap-time survival* curve, or a functional of
# it (restricted mean gap time, Fleming-Harrington weighted hazard contrast on
# the weighted risk set).  Nothing here targets a calendar-time mean cumulative
# function or a recurrent cumulative-incidence function.  The rank tests are
# Luo-Huang `G_rho*`-type weighted-risk-set (WRS) statistics, not the exact
# Zhao et al. (2020) tests.
#
# Inference helpers in this file are deliberately self-contained (prefix
# `.wcc_`) so that they do not depend on calibration options being added to
# `wc_logrank()` elsewhere.

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

#' Prepare subject-level weighted-risk-set components for comparisons
#' @keywords internal
#' @noRd
.wcc_prep <- function(data, group, id, gap, status, episode, tau,
                      strata = NULL, two_groups = TRUE, min_per_group = 2L) {
  d <- .validate_gap_data(data, id, gap, status, episode)
  if (!group %in% names(d)) stop("Missing group column: ", group)
  recs <- .subject_records(d, id, gap, status, group = group)
  grp <- vapply(recs, function(r) as.character(r$group), character(1))
  lev <- .group_levels(d[[group]], grp)
  if (two_groups && length(lev) != 2) {
    stop("This test requires exactly two groups; found ", length(lev))
  }
  if (length(lev) < 2) stop("At least two groups are required")
  if (any(table(grp) < min_per_group)) {
    stop("Each group needs at least ", min_per_group, " subjects")
  }
  st <- NULL
  if (!is.null(strata)) {
    if (!strata %in% names(d)) stop("Missing strata column: ", strata)
    sl <- split(d[[strata]], d[[id]], drop = TRUE)
    ok <- vapply(sl, function(x) length(unique(x)) == 1L, logical(1))
    if (!all(ok)) stop("strata must be constant within subject")
    st <- vapply(sl, function(x) as.character(x[[1]]), character(1))
    st <- unname(st[as.character(vapply(recs, function(r) as.character(r$id), ""))])
  }
  times <- .event_grid(recs, tau)
  if (!length(times)) stop("No completed recurrent gaps within tau")
  cc <- .wrs_components(recs, times)
  max_event_gap <- vapply(lev, function(g) {
    z <- unlist(lapply(recs[grp == g], function(r) r$used_gaps[r$used_status == 1]))
    if (length(z)) max(z) else 0
  }, numeric(1))
  list(
    ids = vapply(recs, function(r) as.character(r$id), character(1)),
    grp = grp, lev = lev, strata = st, times = times,
    R = cc$R_i, dN = cc$dN_i, n = length(recs), max_event_gap = max_event_gap,
    has_partial = any(vapply(recs, function(r) any(r$used_status == 0), logical(1)))
  )
}

#' Left-continuous pooled WRS product-limit survival
#' @keywords internal
#' @noRd
.wcc_surv_left <- function(dl) {
  # Same recursion as wc_logrank(): S(t_j-) with factors max(0, 1 - dLambda).
  sl <- numeric(length(dl))
  s <- 1
  for (j in seq_along(dl)) {
    sl[j] <- s
    s <- s * max(0, 1 - dl[j])
  }
  sl
}

#' Fleming-Harrington weighted WRS score with subject influence vectors
#'
#' @param R,dN Subject x time WRS matrices.
#' @param Zm Subject x q covariate matrix (group indicators or trend scores).
#' @param rg L x 2 matrix of (rho, gamma) weight parameters.
#' @param strata Optional subject-level strata vector.
#' @return List with `G` (length q*L; weight-major), `psi` (n x q*L), and the
#'   pooled weights/survival of the (single or last) stratum.
#' @keywords internal
#' @noRd
.wcc_core <- function(R, dN, Zm, rg, strata = NULL) {
  n <- nrow(R)
  q <- ncol(Zm)
  L <- nrow(rg)
  psi <- matrix(0, n, q * L)
  es <- matrix(0, n, q * L)
  if (is.null(strata)) strata <- rep("1", n)
  W <- NULL
  sl <- NULL
  for (s in unique(strata)) {
    ii <- which(strata == s)
    Rs <- R[ii, , drop = FALSE]
    dNs <- dN[ii, , drop = FALSE]
    Zs <- Zm[ii, , drop = FALSE]
    Rt <- colSums(Rs)
    dNt <- colSums(dNs)
    dl <- ifelse(Rt > 0, dNt / Rt, 0)
    sl <- .wcc_surv_left(dl)
    W <- vapply(seq_len(L), function(l) sl^rg[l, 1] * (1 - sl)^rg[l, 2],
                numeric(length(sl)))
    W <- matrix(W, ncol = L)
    E <- crossprod(Rs, Zs) / ifelse(Rt > 0, Rt, 1)
    E[Rt <= 0, ] <- 0
    dM <- dNs - sweep(Rs, 2, dl, "*")
    for (l in seq_len(L)) {
      w <- W[, l]
      a_m <- drop(dM %*% w)
      a_n <- drop(dNs %*% w)
      for (k in seq_len(q)) {
        col <- (l - 1L) * q + k
        psi[ii, col] <- Zs[, k] * a_m - drop(dM %*% (w * E[, k]))
        es[ii, col] <- Zs[, k] * a_n - drop(dNs %*% (w * E[, k]))
      }
    }
  }
  list(G = colSums(es) / n, psi = psi, event_score = es, weight = W,
       surv_left = sl)
}

#' Exact delete-one-subject replicates of the `.wcc_core()` score
#'
#' Row `i` equals `.wcc_core(R[-i, ], dN[-i, ], Zm[-i, ], rg, strata[-i])$G`.
#' Deleting subject `i` changes only its own stratum's pooled risk set,
#' hazard, FH weights and covariate fractions, and the divisor `n - 1`; each
#' is rebuilt from column sums with row `i` subtracted, so no refit over all
#' subjects is needed (the same device as `.wrs_jackknife()`). Covariates
#' must be subject-wise, i.e. `Zm[-i, ]` is the covariate matrix without
#' subject `i`, which holds for every `zfun` in this file.
#' @return `n x (q * L)` matrix of replicates, weight-major as in `.wcc_core()`.
#' @keywords internal
#' @noRd
.wcc_core_jackknife <- function(R, dN, Zm, rg, strata = NULL) {
  n <- nrow(R)
  q <- ncol(Zm)
  L <- nrow(rg)
  if (is.null(strata)) strata <- rep("1", n)
  contrib <- function(Rt, Dt, R1, D1) {
    pos <- Rt > 0
    dl <- numeric(length(Rt))
    dl[pos] <- Dt[pos] / Rt[pos]
    sl <- c(1, utils::head(cumprod(pmax(0, 1 - dl)), -1))
    E <- R1 / ifelse(pos, Rt, 1)
    E[!pos, ] <- 0
    A <- D1 - Dt * E
    out <- numeric(q * L)
    for (l in seq_len(L)) {
      w <- sl^rg[l, 1] * (1 - sl)^rg[l, 2]
      out[(l - 1L) * q + seq_len(q)] <- colSums(w * A)
    }
    out
  }
  us <- unique(strata)
  agg <- lapply(us, function(s) {
    ii <- which(strata == s)
    Rs <- R[ii, , drop = FALSE]
    dNs <- dN[ii, , drop = FALSE]
    Zs <- Zm[ii, , drop = FALSE]
    list(ii = ii, Rt = colSums(Rs), Dt = colSums(dNs),
         R1 = crossprod(Rs, Zs), D1 = crossprod(dNs, Zs))
  })
  full <- lapply(agg, function(a) contrib(a$Rt, a$Dt, a$R1, a$D1))
  total <- Reduce(`+`, full)
  out <- matrix(0, n, q * L)
  for (k in seq_along(us)) {
    a <- agg[[k]]
    rest <- total - full[[k]]
    for (i in a$ii) {
      ci <- contrib(a$Rt - R[i, ], a$Dt - dN[i, ],
                    a$R1 - outer(R[i, ], Zm[i, ]),
                    a$D1 - outer(dN[i, ], Zm[i, ]))
      out[i, ] <- (rest + ci) / (n - 1)
    }
  }
  out
}

#' HC0 (uncentered) covariance of the WRS score, as in wc_logrank()
#' @keywords internal
#' @noRd
.wcc_hc0 <- function(psi) crossprod(psi) / nrow(psi)^2

#' Effective degrees of freedom of a sum-of-outer-products variance estimate
#'
#' Scaled-Wishart moment match from docs/small-sample-correction.md:
#' nu = (tr(V^2) + tr(V)^2) / sum_i ||c_i c_i' - V / n_g||_F^2, where the
#' centring V/n_g is done within `blocks` (one block = pooled jackknife).
#' @keywords internal
#' @noRd
.wcc_nu <- function(C, blocks = NULL) {
  C <- as.matrix(C)
  V <- crossprod(C)
  if (is.null(blocks)) blocks <- rep(1L, nrow(C))
  den <- 0
  for (b in unique(blocks)) {
    ii <- which(blocks == b)
    Cb <- C[ii, , drop = FALSE]
    Vb <- crossprod(Cb) / length(ii)
    for (i in seq_along(ii)) {
      den <- den + sum((tcrossprod(Cb[i, ]) - Vb)^2)
    }
  }
  num <- sum(V^2) + sum(diag(V))^2
  nu <- if (den > 0) num / den else Inf
  max(1, nu)
}

#' Pooled delete-one-subject jackknife of a vector statistic
#'
#' `stat_drop` is either a function of `i` returning the statistic without
#' subject `i`, or the `n`-row matrix of those replicates.
#' @keywords internal
#' @noRd
.wcc_jackknife <- function(stat_drop, n) {
  Gi <- if (is.matrix(stat_drop)) stat_drop else
    do.call(rbind, lapply(seq_len(n), stat_drop))
  Gi <- matrix(Gi, nrow = n)
  C <- sqrt((n - 1) / n) * sweep(Gi, 2, colMeans(Gi), "-")
  V <- crossprod(C)
  list(V = V, nu = .wcc_nu(C), C = C)
}

#' Shuffle group labels, optionally within strata
#' @keywords internal
#' @noRd
.wcc_shuffle <- function(lab, strata = NULL) {
  if (is.null(strata)) return(sample(lab))
  out <- lab
  for (s in unique(strata)) {
    ii <- which(strata == s)
    out[ii] <- lab[ii][sample.int(length(ii))]
  }
  out
}

#' Permutation p-value for "large values are extreme"
#' @keywords internal
#' @noRd
.wcc_perm_p <- function(obs, null) {
  null <- null[is.finite(null)]
  tol <- 1e-10 * max(1, abs(obs))
  (1 + sum(null >= obs - tol)) / (length(null) + 1)
}

#' Wald / Hotelling inference for a score vector
#' @keywords internal
#' @noRd
.wcc_wald <- function(G, V, nu = Inf) {
  pin <- .pinv_rank(V)
  q <- pin$rank
  if (!q) return(list(chisq = NA_real_, df = 0L, p.value = NA_real_,
                      F = NA_real_, df2 = NA_real_))
  T2 <- as.numeric(t(G) %*% pin$inv %*% G)
  if (is.finite(nu)) {
    df2 <- max(1, nu - q + 1)
    Fs <- T2 * df2 / (nu * q)
    p <- stats::pf(Fs, q, df2, lower.tail = FALSE)
  } else {
    df2 <- Inf
    Fs <- NA_real_
    p <- stats::pchisq(T2, q, lower.tail = FALSE)
  }
  list(chisq = T2, df = q, p.value = p, F = Fs, df2 = df2)
}

#' Common argument checks
#' @keywords internal
#' @noRd
.wcc_check_B <- function(B) {
  if (!is.numeric(B) || length(B) != 1 || B < 1 || B != as.integer(B)) {
    stop("B must be a positive integer")
  }
  invisible(TRUE)
}

#' @keywords internal
#' @noRd
.wcc_check_rg <- function(rho, gamma) {
  if (!is.numeric(rho) || !is.numeric(gamma) || any(rho < 0) || any(gamma < 0)) {
    stop("rho and gamma must be nonnegative")
  }
  invisible(TRUE)
}

#' @keywords internal
#' @noRd
.wcc_has_mvtnorm <- function() requireNamespace("mvtnorm", quietly = TRUE)

#' Group WC curve and jackknife pseudo-curves (subject-level curves)
#'
#' For data in which every subject has at least one completed gap, the WC
#' curve is the mean of the subject empirical survival curves, so the
#' delete-one pseudo-values reproduce those subject curves exactly.  In
#' general they are the subject-level linearisation of the product limit.
#' @keywords internal
#' @noRd
.wcc_pseudo <- function(R, dN) {
  ng <- nrow(R)
  nt <- ncol(R)
  Rt <- colSums(R)
  dNt <- colSums(dN)
  dl <- ifelse(Rt > 0, dNt / ifelse(Rt > 0, Rt, 1), 0)
  S <- cumprod(pmax(0, 1 - dl))
  # rep(x, each = ng) recycles a length-nt vector across the rows of an
  # ng x nt matrix, as matrix(x, ng, nt, byrow = TRUE) does, without the copy.
  Rm <- rep(Rt, each = ng) - R
  dNm <- rep(dNt, each = ng) - dN
  ok <- Rm > 1e-12
  dlm <- matrix(0, ng, nt)
  dlm[ok] <- dNm[ok] / Rm[ok]
  Sm <- pmax(1 - dlm, 0)
  for (j in seq_len(nt)[-1]) Sm[, j] <- Sm[, j - 1] * Sm[, j]
  X <- ng * rep(S, each = ng) - (ng - 1) * Sm
  list(S = S, S_left = c(1, utils::head(S, -1)), X = X, Rbar = Rt / ng, n = ng)
}

#' Welch-Satterthwaite two-cumulant approximation for an L2-type statistic
#'
#' T = sum_j v_j D_j^2 with D = mean(X1) - mean(X0).  Under H0, T is
#' approximately a weighted sum of chi-square(1) variables with weights the
#' eigenvalues of Omega = Sigma_1 / n_1 + Sigma_0 / n_0 (Behrens-Fisher form);
#' it is approximated by beta * chi-square(d) with the first two cumulants
#' matched, using bias-corrected trace estimators (normal theory).
#' @keywords internal
#' @noRd
.wcc_ws <- function(Tobs, X0, X1, v) {
  sv <- sqrt(v)
  one <- function(X) {
    n <- nrow(X)
    Xc <- (X - rep(colMeans(X), each = n)) * rep(sv, each = n)
    Gm <- tcrossprod(Xc) / (n - 1)
    a <- sum(Gm^2)              # tr(Sigma_hat^2)
    t1 <- sum(diag(Gm))         # tr(Sigma_hat)
    b <- t1^2                   # tr(Sigma_hat)^2
    N <- n - 1
    A <- if (n >= 3) N^2 * (a - b / N) / ((N + 2) * (N - 1)) else a
    B <- b - 2 * A / N
    if (!is.finite(A) || A <= 0) A <- a
    if (!is.finite(B) || B <= 0) B <- b
    list(n = n, Xc = Xc, tr = t1, A = A, B = B, N = N)
  }
  g0 <- one(X0)
  g1 <- one(X1)
  cross <- sum(tcrossprod(g0$Xc, g1$Xc)^2) / (g0$N * g1$N)
  trO <- g0$tr / g0$n + g1$tr / g1$n
  trO2 <- g0$A / g0$n^2 + g1$A / g1$n^2 + 2 * cross / (g0$n * g1$n)
  tr2O <- g0$B / g0$n^2 + g1$B / g1$n^2 + 2 * g0$tr * g1$tr / (g0$n * g1$n)
  if (!(trO > 0) || !(trO2 > 0)) {
    return(list(beta = NA_real_, d = NA_real_, p.value = NA_real_))
  }
  beta <- trO2 / trO
  dd <- tr2O / trO2
  list(beta = beta, d = dd,
       p.value = stats::pchisq(Tobs / beta, dd, lower.tail = FALSE))
}

#' Column variances (same as apply(X, 2, stats::var), without the loop)
#' @keywords internal
#' @noRd
.wcc_colvar <- function(X) {
  n <- nrow(X)
  if (n < 2) return(rep(NA_real_, ncol(X)))
  colSums((X - rep(colMeans(X), each = n))^2) / (n - 1)
}

#' All two-group curve summaries for one labelling
#' @keywords internal
#' @noRd
.wcc_curve_stats <- function(prep, lab, len, dF, t1, which) {
  i0 <- which(lab == prep$lev[1])
  i1 <- which(lab == prep$lev[2])
  p0 <- .wcc_pseudo(prep$R[i0, , drop = FALSE], prep$dN[i0, , drop = FALSE])
  p1 <- .wcc_pseudo(prep$R[i1, , drop = FALSE], prep$dN[i1, , drop = FALSE])
  D <- p1$S - p0$S
  v <- .wcc_colvar(p1$X) / p1$n + .wcc_colvar(p0$X) / p0$n
  out <- list(D = D, v = v, S0 = p0$S, S1 = p1$S, p0 = p0, p1 = p1)
  if ("ks" %in% which) {
    ok <- v > 1e-12
    out$ks <- if (any(ok)) max(abs(D[ok]) / sqrt(v[ok])) else 0
    out$ks_ok <- ok
  }
  if ("l2" %in% which) {
    out$l2 <- sum(D^2 * len)
    out$l2_ws <- .wcc_ws(out$l2, p0$X, p1$X, len)
  }
  if ("cvm" %in% which) {
    out$cvm <- sum(D^2 * dF)
    out$cvm_ws <- .wcc_ws(out$cvm, p0$X, p1$X, dF)
  }
  if ("integrated" %in% which) {
    # Pepe-Fleming stabilising weight with the WRS analogue of the censoring
    # survival in each group: C_g(t) = Rbar_g(t) / S_g(t-), capped at 1.
    cfun <- function(p) {
      cc <- ifelse(p$S_left > 0, p$Rbar / ifelse(p$S_left > 0, p$S_left, 1), 0)
      pmin(1, cc)
    }
    c0 <- cfun(p0)
    c1 <- cfun(p1)
    pr1 <- p1$n / (p0$n + p1$n)
    den <- pr1 * c1 + (1 - pr1) * c0
    w <- ifelse(den > 0, c0 * c1 / ifelse(den > 0, den, 1), 0)
    a0 <- drop(p0$X %*% (w * len))
    a1 <- drop(p1$X %*% (w * len))
    est <- sum(w * D * len)
    se <- sqrt(stats::var(a1) / p1$n + stats::var(a0) / p0$n)
    out$integrated <- est
    out$integrated_se <- se
    out$integrated_weight <- w
    out$integrated_pseudo <- list(a0 = a0, a1 = a1)
  }
  if ("rmst" %in% which) {
    a0 <- t1 + drop(p0$X %*% len)
    a1 <- t1 + drop(p1$X %*% len)
    out$rmst0 <- t1 + sum(p0$S * len)
    out$rmst1 <- t1 + sum(p1$S * len)
    out$rmst <- out$rmst1 - out$rmst0
    out$rmst_se <- sqrt(stats::var(a1) / p1$n + stats::var(a0) / p0$n)
    out$rmst_pseudo <- list(a0 = a0, a1 = a1)
  }
  out
}

#' Group-wise jackknife effective df for a two-sample pseudo-value contrast
#' @keywords internal
#' @noRd
.wcc_nu_two <- function(a0, a1) {
  c0 <- (a0 - mean(a0)) / sqrt(length(a0) * (length(a0) - 1))
  c1 <- (a1 - mean(a1)) / sqrt(length(a1) * (length(a1) - 1))
  nu <- .wcc_nu(matrix(c(c0, c1), ncol = 1),
                blocks = rep(1:2, c(length(c0), length(c1))))
  # Normal-theory Welch-Satterthwaite df; heavy-tailed pseudo-values can only
  # lower the effective df, and the moment-matched nu is noisy for small
  # groups, so the smaller of the two is used.
  v0 <- stats::var(a0) / length(a0)
  v1 <- stats::var(a1) / length(a1)
  ws <- (v0 + v1)^2 / (v0^2 / (length(a0) - 1) + v1^2 / (length(a1) - 1))
  if (!is.finite(ws)) ws <- length(a0) + length(a1) - 2
  max(1, min(nu, ws, length(a0) + length(a1) - 2))
}

#' @keywords internal
#' @noRd
.wcc_new <- function(x) structure(x, class = c("wc_compare_test", "list"))

#' Print a Wang-Chang comparison test
#'
#' @param x An object returned by one of the `wc_*_test()` comparison
#'   functions.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @export
print.wc_compare_test <- function(x, ...) {
  cat(x$method, "\n", sep = "")
  if (!is.null(x$estimand)) cat("Estimand: ", x$estimand, "\n", sep = "")
  if (!is.null(x$group0)) {
    cat("Groups: ", x$group0, " (reference) vs ", x$group1, "\n", sep = "")
  }
  cat("Subjects: ", x$n_subjects, "; inference: ", x$inference, "\n", sep = "")
  if (!is.null(x$estimate)) cat("Estimate: ", format(signif(x$estimate, 5)), "\n", sep = "")
  if (!is.null(x$statistic)) {
    cat("Statistic: ", format(signif(x$statistic, 5)), "\n", sep = "")
  }
  if (!is.null(x$nu) && is.finite(x$nu)) {
    cat("Effective df (nu_hat): ", format(signif(x$nu, 4)), "\n", sep = "")
  }
  cat("p-value: ", format.pval(x$p.value, digits = 4), "\n", sep = "")
  invisible(x)
}

# ---------------------------------------------------------------------------
# Shared roxygen fragments are repeated in each function for clarity.
# ---------------------------------------------------------------------------

#' Fleming-Harrington weighted recurrent gap-time rank test (WRS)
#'
#' Two-sample Fleming-Harrington `G(rho, gamma)` weighted rank test for
#' Wang-Chang marginal recurrent gap-time survival, built on the Luo-Huang
#' weighted-risk-set (WRS) representation. The weight at completed gap time
#' `t` is `S(t-)^rho * (1 - S(t-))^gamma`, where `S` is the pooled Wang-Chang
#' curve. With `gamma = 0` this is exactly the Luo-Huang `G_rho*` statistic of
#' [wc_logrank()]; `rho = gamma = 0` is the recurrent gap-time log-rank
#' analogue. Positive `gamma` emphasizes late (long-gap) differences.
#'
#' @param data A data frame in long recurrent gap-time format (one row per
#'   gap, final row per subject censored).
#' @param group Character scalar naming a subject-level two-group variable.
#'   The first group (first factor level, or smallest value) is the
#'   reference.
#' @param id,gap,status,episode Column names, as for [wc_logrank()].
#' @param rho,gamma Nonnegative Fleming-Harrington weight parameters.
#' @param tau Optional upper truncation time for the event-time grid.
#' @param inference One of `"permutation"` (studentized subject-label
#'   permutation; default), `"jackknife_df"` (delete-one-subject jackknife
#'   variance with an effective-degrees-of-freedom `t` reference), or
#'   `"asymptotic"` (HC0 subject-sandwich normal reference, identical to
#'   `wc_logrank(inference = "asymptotic")`).
#'   Analytic references warn when the smallest group has fewer than 15
#'   subjects, and permutation warns above 2000 subjects; see the
#'   *Small-sample inference* section of [wc_logrank()].
#' @param B Number of permutations.
#' @param seed Optional random seed.
#'
#' @return An object of class `wc_compare_test` (a list) with the score `G`,
#'   standard error, `z`, `p.value`, `nu` (effective df; `Inf` unless
#'   `inference = "jackknife_df"`), subject influence contributions, and an
#'   event-time `detail` data frame. Positive `z` means the second group has
#'   more completed gaps than expected at a given WRS risk, i.e. shorter gaps.
#'
#' @details
#' **Estimand.** The test compares Wang-Chang marginal gap-time survival
#' curves; it is not a test of calendar-time mean cumulative functions and not
#' a recurrent cumulative-incidence contrast. It is a Luo-Huang-type WRS
#' statistic, not an implementation of the exact Zhao et al. (2020) tests.
#'
#' **Inference.** The HC0 subject sandwich over-rejects with few subjects and
#' frailty because the variance estimate is noisy (its effective degrees of
#' freedom are far below the number of subjects). `"jackknife_df"` uses the
#' delete-one-subject jackknife variance and refers `z` to a `t` distribution
#' with `nu_hat = 2 V^2 / sum_i (c_i^2 - V/n)^2` degrees of freedom (scaled
#' chi-square moment match). `"permutation"` permutes subject group labels and
#' recomputes the studentized statistic `|G / se|`; it is exact when the arms
#' are exchangeable under the null and, being studentized, asymptotically valid
#' when the arms differ in censoring or frailty spread (Janssen 1997; Brendel
#' et al. 2014). With `gamma > 0` the weight concentrates on long gaps, where
#' only a few high-frailty subjects remain, and the HC0 normal reference is
#' badly anti-conservative: in a PSG-shaped smoke test
#' (`data-raw/wc-compare-validation/`) FH(0,1) rejected 17% of null data sets
#' at 7 vs 21 subjects and 10.5% at 30 vs 90, against 4-4.5% for the
#' permutation version. Use `"permutation"` whenever `gamma > 0`.
#'
#' @section Calibration in package simulations:
#' Null rejection rates at the 5% level from 5,000 replicates of PSG-shaped
#' data (B = 999; `data-raw/wc-compare-validation/`). Exchangeable arms: equal
#' frailty spread in both arms. Unequal spread: frailty SD 0.9 in the small arm
#' and 0.3 in the large arm, with the same marginal gap distribution.
#'
#' | Test | 7 vs 21 | 30 vs 90 | Unequal spread, 7 vs 21 | Unequal spread, 28 vs 84 |
#' |---|---|---|---|---|
#' | FH(0,0) permutation | 5.2 | 4.6 | 11.7 | 6.5 |
#' | FH(0,0) jackknife | 5.7 | 5.1 | 9.3 | 5.7 |
#' | FH(0,1) permutation | 4.9 | 5.1 | 29.1 | 13.5 |
#' | FH(0,1) asymptotic | 14.1 | 9.7 | 30.1 | 15.2 |
#'
#' Late-weighted tests (`gamma > 0`) are not robust to unequal frailty
#' spread between arms, even with permutation and 28 vs 84 subjects.
#'
#' @references
#' Harrington DP, Fleming TR (1982). A class of rank test procedures for
#' censored survival data. *Biometrika*, 69, 553-566.
#' \doi{10.1093/biomet/69.3.553}.
#'
#' Luo X, Huang CY (2011). Analysis of recurrent gap time data using the
#' weighted risk-set method and the modified within-cluster resampling method.
#' *Statistics in Medicine*, 30, 301-311. \doi{10.1002/sim.4074}.
#'
#' Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent survival
#' function. *Journal of the American Statistical Association*, 94, 146-153.
#'
#' Janssen A (1997). Studentized permutation tests for non-i.i.d. hypotheses
#' and the generalized Behrens-Fisher problem. *Statistics & Probability
#' Letters*, 36, 9-21. \doi{10.1016/S0167-7152(97)00043-6}.
#'
#' Brendel M, Janssen A, Mayer CD, Pauly M (2014). Weighted logrank
#' permutation tests for randomly right censored life science data.
#' *Scandinavian Journal of Statistics*, 41, 742-761. \doi{10.1111/sjos.12059}.
#'
#' @seealso [wc_logrank()], [wc_maxcombo_test()].
#' @examples
#' dat <- data.frame(
#'   id = rep(1:6, each = 3), episode = rep(1:3, 6),
#'   gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1),
#'   status = rep(c(1, 1, 0), 6),
#'   arm = rep(c("A", "B"), each = 9)
#' )
#' wc_fh_test(dat, group = "arm", episode = "episode", rho = 0, gamma = 1,
#'            inference = "asymptotic")
#' @export
wc_fh_test <- function(data, group, id = "id", gap = "gap", status = "status",
                       episode = NULL, rho = 0, gamma = 0, tau = Inf,
                       inference = c("permutation", "jackknife_df", "asymptotic"),
                       B = 999, seed = NULL) {
  inference <- match.arg(inference)
  .wcc_check_rg(rho, gamma)
  if (length(rho) != 1 || length(gamma) != 1) stop("rho and gamma must be scalars")
  prep <- .wcc_prep(data, group, id, gap, status, episode, tau)
  .inference_size_check(prep$grp, inference)
  rg <- matrix(c(rho, gamma), 1)
  zfun <- function(lab) matrix(as.numeric(lab == prep$lev[2]), ncol = 1)
  core <- .wcc_core(prep$R, prep$dN, zfun(prep$grp), rg)
  n <- prep$n
  G <- core$G
  se_hc0 <- sqrt(mean(core$psi^2) / n)
  z <- if (se_hc0 > 0) G / se_hc0 else NA_real_
  nu <- Inf
  se <- se_hc0
  null <- NULL
  if (inference == "asymptotic") {
    p <- stats::pchisq(z^2, 1, lower.tail = FALSE)
  } else if (inference == "jackknife_df") {
    jk <- .wcc_jackknife(.wcc_core_jackknife(prep$R, prep$dN,
                                             zfun(prep$grp), rg), n)
    se <- sqrt(jk$V[1, 1])
    nu <- jk$nu
    .inference_nu_check(nu, inference)
    z <- if (se > 0) G / se else NA_real_
    p <- 2 * stats::pt(abs(z), df = nu, lower.tail = FALSE)
  } else {
    .wcc_check_B(B)
    if (!is.null(seed)) set.seed(seed)
    null <- vapply(seq_len(B), function(b) {
      cb <- .wcc_core(prep$R, prep$dN, zfun(.wcc_shuffle(prep$grp)), rg)
      s <- sqrt(mean(cb$psi^2) / n)
      if (s > 0) abs(cb$G / s) else NA_real_
    }, numeric(1))
    p <- .wcc_perm_p(abs(z), null)
  }
  .wcc_new(list(
    method = "Fleming-Harrington weighted WRS (Luo-Huang G_rho*-type) recurrent gap-time rank test",
    estimand = "Wang-Chang marginal recurrent gap-time survival (weighted hazard contrast)",
    rho = rho, gamma = gamma, inference = inference,
    group0 = prep$lev[1], group1 = prep$lev[2], n_subjects = n,
    G = G, se = se, se_hc0 = se_hc0, z = z, statistic = z, chisq = z^2, df = 1L,
    nu = nu, p.value = p, B = if (is.null(null)) NULL else B,
    subject_influence = data.frame(id = prep$ids, psi = core$psi[, 1],
                                   event_score = core$event_score[, 1]),
    detail = data.frame(time = prep$times, risk = colSums(prep$R),
                        dN = colSums(prep$dN), surv_left = core$surv_left,
                        weight = core$weight[, 1])
  ))
}

#' MaxCombo test over Fleming-Harrington weights for recurrent gap times (WRS)
#'
#' Computes WRS Fleming-Harrington statistics [wc_fh_test()] for several
#' `(rho, gamma)` pairs and uses the maximum absolute standardized statistic.
#' The joint null covariance of the component statistics is estimated from
#' the stacked subject-level influence vectors, so within-subject dependence of
#' recurrent gaps is preserved in both the variances and the correlations.
#'
#' @inheritParams wc_fh_test
#' @param weights A list of length-2 numeric vectors `c(rho, gamma)`, or a
#'   two-column matrix. The default is the MaxCombo set of Lin et al. (2020):
#'   FH(0,0), FH(0,1), FH(1,0), FH(1,1).
#' @param alternative `"two.sided"` (max `|Z|`), `"greater"` (max `Z`: the
#'   second group has shorter gaps), or `"less"` (max `-Z`).
#' @param inference `"permutation"` (default; studentized subject-label
#'   permutation of the max statistic), `"asymptotic"` (multivariate normal
#'   with the HC0 influence covariance via \pkg{mvtnorm}), or `"jackknife_df"`
#'   (jackknife covariance and a multivariate `t` with `floor(nu_hat)` df via
#'   \pkg{mvtnorm}). If \pkg{mvtnorm} is not installed the analytic options fall
#'   back to permutation with a warning.
#'   Analytic references warn when the smallest group has fewer than 15
#'   subjects, and permutation warns above 2000 subjects; see the
#'   *Small-sample inference* section of [wc_logrank()].
#'
#' @return A `wc_compare_test` list with component `z` statistics, their
#'   correlation matrix, the max statistic, and the p-value.
#'
#' @details
#' The p-value accounts for the selection of the best weight. Components with
#' zero estimated variance are dropped. Lin et al. (2020) define MaxCombo for
#' independent subjects using the standard log-rank variance; here the
#' component statistics and their correlations are the WRS versions for
#' recurrent gap times. Existing implementations (for example the `nph` and
#' `maxcombo` packages) assume independent observations and are not
#' appropriate for clustered recurrent gaps.
#'
#' Because the late-weighted components (`gamma > 0`) have heavy-tailed
#' subject contributions, the analytic references inherit their
#' over-rejection: in the PSG-shaped smoke test the multivariate-normal
#' version rejected 11.5% (7 vs 21) and 9% (30 vs 90) of null data sets, and
#' the jackknife multivariate-`t` version 9.5% and 8%. The studentized
#' permutation version held its level (4-4.5%) and is the recommended choice.
#'
#' @section Calibration in package simulations:
#' Null rejection rates at the 5% level from 5,000 replicates of PSG-shaped
#' data (B = 999; `data-raw/wc-compare-validation/`). Exchangeable arms: equal
#' frailty spread in both arms. Unequal spread: frailty SD 0.9 in the small arm
#' and 0.3 in the large arm, with the same marginal gap distribution.
#'
#' | Reference | 7 vs 21 | 30 vs 90 | Unequal spread, 7 vs 21 | Unequal spread, 28 vs 84 |
#' |---|---|---|---|---|
#' | permutation | 5.0 | 5.2 | 28.9 | 12.7 |
#' | jackknife | 9.5 | 7.3 | 20.9 | 11.0 |
#' | asymptotic (mvtnorm) | 10.6 | 8.4 | 26.4 | 13.7 |
#'
#' Use the permutation reference, and avoid MaxCombo when the arms may
#' differ in frailty spread: its late-weighted components over-reject.
#'
#' @references
#' Lin RS, Lin J, Roychoudhury S, Anderson KM, Hu T, Huang B, et al. (2020).
#' Alternative analysis methods for time to event endpoints under
#' nonproportional hazards: a comparative analysis. *Statistics in
#' Biopharmaceutical Research*, 12(2), 187-198.
#' \doi{10.1080/19466315.2019.1697738}.
#'
#' Harrington DP, Fleming TR (1982). A class of rank test procedures for
#' censored survival data. *Biometrika*, 69, 553-566.
#'
#' Luo X, Huang CY (2011). *Statistics in Medicine*, 30, 301-311.
#' \doi{10.1002/sim.4074}.
#'
#' Genz A, Bretz F (2009). *Computation of Multivariate Normal and t
#' Probabilities*. Springer.
#'
#' @examples
#' dat <- data.frame(
#'   id = rep(1:6, each = 3), episode = rep(1:3, 6),
#'   gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1),
#'   status = rep(c(1, 1, 0), 6),
#'   arm = rep(c("A", "B"), each = 9)
#' )
#' wc_maxcombo_test(dat, group = "arm", episode = "episode", B = 99, seed = 1)
#' @export
wc_maxcombo_test <- function(data, group, id = "id", gap = "gap",
                             status = "status", episode = NULL,
                             weights = list(c(0, 0), c(0, 1), c(1, 0), c(1, 1)),
                             tau = Inf,
                             alternative = c("two.sided", "greater", "less"),
                             inference = c("permutation", "asymptotic", "jackknife_df"),
                             B = 999, seed = NULL) {
  inference <- match.arg(inference)
  alternative <- match.arg(alternative)
  rg <- if (is.list(weights)) do.call(rbind, weights) else as.matrix(weights)
  if (ncol(rg) != 2) stop("weights must be (rho, gamma) pairs")
  .wcc_check_rg(rg[, 1], rg[, 2])
  if (inference != "permutation" && !.wcc_has_mvtnorm()) {
    warning("Package 'mvtnorm' is not installed; using permutation inference")
    inference <- "permutation"
  }
  prep <- .wcc_prep(data, group, id, gap, status, episode, tau)
  .inference_size_check(prep$grp, inference)
  n <- prep$n
  zfun <- function(lab) matrix(as.numeric(lab == prep$lev[2]), ncol = 1)
  core <- .wcc_core(prep$R, prep$dN, zfun(prep$grp), rg)
  V <- .wcc_hc0(core$psi)
  keep <- diag(V) > 1e-14
  if (!any(keep)) stop("All component statistics have zero variance")
  rg <- rg[keep, , drop = FALSE]
  G <- core$G[keep]
  V <- V[keep, keep, drop = FALSE]
  maxstat <- function(z) {
    switch(alternative, two.sided = max(abs(z)), greater = max(z), less = max(-z))
  }
  nu <- Inf
  if (inference == "jackknife_df") {
    jk <- .wcc_jackknife(.wcc_core_jackknife(prep$R, prep$dN,
                                             zfun(prep$grp), rg), n)
    V <- jk$V
    nu <- jk$nu
    .inference_nu_check(nu, inference)
  }
  se <- sqrt(diag(V))
  z <- G / se
  Rm <- stats::cov2cor(V)
  M <- maxstat(z)
  null <- NULL
  if (inference == "permutation") {
    .wcc_check_B(B)
    if (!is.null(seed)) set.seed(seed)
    null <- vapply(seq_len(B), function(b) {
      cb <- .wcc_core(prep$R, prep$dN, zfun(.wcc_shuffle(prep$grp)), rg)
      s <- sqrt(colMeans(cb$psi^2) / n)
      if (any(s <= 0)) return(NA_real_)
      maxstat(cb$G / s)
    }, numeric(1))
    p <- .wcc_perm_p(M, null)
  } else {
    q <- length(z)
    lo <- if (alternative == "two.sided") rep(-M, q) else rep(-Inf, q)
    up <- rep(M, q)
    if (q == 1L) {
      cdf <- if (inference == "asymptotic") stats::pnorm else
        function(x) stats::pt(x, df = max(1L, as.integer(floor(nu))))
      pr <- cdf(up) - cdf(lo)
    } else if (inference == "asymptotic") {
      pr <- mvtnorm::pmvnorm(lower = lo, upper = up, corr = Rm)
    } else {
      pr <- mvtnorm::pmvt(lower = lo, upper = up, corr = Rm,
                          df = max(1L, as.integer(floor(nu))))
    }
    p <- min(1, max(0, 1 - as.numeric(pr)))
  }
  .wcc_new(list(
    method = "WRS MaxCombo test over Fleming-Harrington weights (recurrent gap times)",
    estimand = "Wang-Chang marginal recurrent gap-time survival (weighted hazard contrasts)",
    inference = inference, alternative = alternative,
    group0 = prep$lev[1], group1 = prep$lev[2], n_subjects = n,
    weights = data.frame(rho = rg[, 1], gamma = rg[, 2], G = G, se = se, z = z),
    corr = Rm, statistic = M, nu = nu, p.value = p,
    B = if (is.null(null)) NULL else B
  ))
}

#' Restricted mean gap-time (RMST) difference test for Wang-Chang curves
#'
#' Tests equality of restricted mean recurrent gap times
#' `mu_g(tau) = integral_0^tau S_g(u) du`, where `S_g` is the Wang-Chang curve
#' of group `g`, and reports the difference `mu_1 - mu_0` (second group minus
#' reference group).
#'
#' @inheritParams wc_fh_test
#' @param tau Positive, finite restriction time.
#' @param conf.level Confidence level for the reported interval (Wald,
#'   using the `t_nu` quantile for `"jackknife_df"` and the normal quantile
#'   otherwise).
#' @param inference `"permutation"` (default; studentized subject-label
#'   permutation of `(mu_1 - mu_0) / se`), `"jackknife_df"`, or
#'   `"asymptotic"`.
#'   Analytic references warn when the smallest group has fewer than 15
#'   subjects, and permutation warns above 2000 subjects; see the
#'   *Small-sample inference* section of [wc_logrank()].
#'
#' @return A `wc_compare_test` list with `rmst0`, `rmst1`, `estimate`
#'   (difference), `se`, `statistic`, `p.value`, `conf.int`, `nu`, and
#'   per-subject pseudo-values.
#'
#' @details
#' **The Wang-Chang restricted mean is a per-subject mean, not a per-event
#' mean.** When every subject has at least one completed gap the Wang-Chang
#' curve is the average of the subject empirical gap survival curves, so
#' `mu_g(tau)` equals the average over subjects of each subject's mean of
#' `min(gap, tau)` over completed gaps. A subject with 200 gaps and a subject
#' with 2 gaps count equally. The pooled per-event mean (each gap weighted
#' equally) is a different quantity and is dominated by subjects with many
#' events.
#'
#' **Variance.** The variance is the two-sample (Welch-type) jackknife
#' variance computed from delete-one-subject pseudo-values within each group;
#' this is the subject-level influence-function variance of the WC product
#' limit and, for complete-gap data, equals the variance of the subject
#' restricted means. `"jackknife_df"` uses a `t` reference with group-wise
#' effective degrees of freedom: the smaller of the normal-theory
#' Welch-Satterthwaite df and a moment-matched (kurtosis-sensitive) df
#' computed from the squared pseudo-value contributions. `tau` should lie
#' within the support of completed gaps of both groups.
#'
#' @section Calibration in package simulations:
#' Null rejection rates at the 5% level from 5,000 replicates of PSG-shaped
#' data (B = 999; `data-raw/wc-compare-validation/`). Exchangeable arms: equal
#' frailty spread in both arms. Unequal spread: frailty SD 0.9 in the small arm
#' and 0.3 in the large arm, with the same marginal gap distribution.
#'
#' | Reference | 7 vs 21 | 30 vs 90 | Unequal spread, 7 vs 21 | Unequal spread, 28 vs 84 |
#' |---|---|---|---|---|
#' | permutation | 5.0 | 5.0 | 9.3 | 5.5 |
#' | jackknife | 5.8 | 5.1 | 8.3 | 5.3 |
#' | asymptotic | 8.1 | 5.6 | 12.1 | 6.2 |
#'
#' The RMST difference was among the most robust tests in these designs.
#'
#' @references
#' Wang MC, Chang SH (1999). *Journal of the American Statistical
#' Association*, 94, 146-153.
#'
#' Royston P, Parmar MKB (2013). Restricted mean survival time: an alternative
#' to the hazard ratio for the design and analysis of randomized trials with a
#' time-to-event outcome. *BMC Medical Research Methodology*, 13, 152.
#' \doi{10.1186/1471-2288-13-152}.
#'
#' Royston P, Parmar MKB (2016). Augmenting the logrank test in the design of
#' clinical trials in which non-proportional hazards of the treatment effect
#' may be anticipated. *BMC Medical Research Methodology*, 16, 16.
#' \doi{10.1186/s12874-016-0110-x}.
#'
#' Andersen PK, Hansen MG, Klein JP (2004). Regression analysis of restricted
#' mean survival time based on pseudo-observations. *Lifetime Data Analysis*,
#' 10, 335-350.
#'
#' @seealso [recurrent_surv_rmst_ci()], [wc_tost()].
#' @examples
#' dat <- data.frame(
#'   id = rep(1:6, each = 3), episode = rep(1:3, 6),
#'   gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1),
#'   status = rep(c(1, 1, 0), 6),
#'   arm = rep(c("A", "B"), each = 9)
#' )
#' wc_rmst_test(dat, group = "arm", episode = "episode", tau = 4,
#'              inference = "jackknife_df")
#' @export
wc_rmst_test <- function(data, group, tau, id = "id", gap = "gap",
                         status = "status", episode = NULL,
                         inference = c("permutation", "jackknife_df", "asymptotic"),
                         conf.level = 0.95, B = 999, seed = NULL) {
  inference <- match.arg(inference)
  if (missing(tau) || !is.numeric(tau) || length(tau) != 1 || !is.finite(tau) ||
      tau <= 0) {
    stop("tau must be one positive finite number")
  }
  prep <- .wcc_prep(data, group, id, gap, status, episode, tau)
  .inference_size_check(prep$grp, inference)
  geom <- .wcc_geom(prep, tau)
  st <- .wcc_curve_stats(prep, prep$grp, geom$len, geom$dF, geom$t1, "rmst")
  est <- st$rmst
  se <- st$rmst_se
  zst <- if (se > 0) est / se else NA_real_
  nu <- Inf
  null <- NULL
  if (inference == "asymptotic") {
    p <- 2 * stats::pnorm(-abs(zst))
  } else if (inference == "jackknife_df") {
    nu <- .wcc_nu_two(st$rmst_pseudo$a0, st$rmst_pseudo$a1)
    .inference_nu_check(nu, inference)
    p <- 2 * stats::pt(abs(zst), nu, lower.tail = FALSE)
  } else {
    .wcc_check_B(B)
    if (!is.null(seed)) set.seed(seed)
    null <- vapply(seq_len(B), function(b) {
      sb <- .wcc_curve_stats(prep, .wcc_shuffle(prep$grp), geom$len, geom$dF,
                             geom$t1, "rmst")
      if (sb$rmst_se > 0) abs(sb$rmst / sb$rmst_se) else NA_real_
    }, numeric(1))
    p <- .wcc_perm_p(abs(zst), null)
  }
  q <- if (is.finite(nu)) stats::qt(1 - (1 - conf.level) / 2, nu) else
    stats::qnorm(1 - (1 - conf.level) / 2)
  if (any(prep$max_event_gap < tau)) {
    warning("tau exceeds the largest completed gap in at least one group; ",
            "the restricted mean there is extrapolated as flat")
  }
  .wcc_new(list(
    method = "Wang-Chang restricted mean gap-time difference test",
    estimand = "difference in per-subject restricted mean recurrent gap time up to tau (Wang-Chang)",
    tau = tau, inference = inference,
    group0 = prep$lev[1], group1 = prep$lev[2], n_subjects = prep$n,
    rmst0 = st$rmst0, rmst1 = st$rmst1, estimate = est, se = se,
    statistic = zst, nu = nu, p.value = p, conf.level = conf.level,
    conf.int = est + c(-1, 1) * q * se, B = if (is.null(null)) NULL else B,
    pseudo = data.frame(
      id = c(prep$ids[prep$grp == prep$lev[1]], prep$ids[prep$grp == prep$lev[2]]),
      group = rep(prep$lev, c(length(st$rmst_pseudo$a0), length(st$rmst_pseudo$a1))),
      rmst_pseudo = c(st$rmst_pseudo$a0, st$rmst_pseudo$a1)
    )
  ))
}

#' Integration geometry on the event grid
#' @keywords internal
#' @noRd
.wcc_geom <- function(prep, tau) {
  tt <- prep$times
  upper <- if (is.finite(tau)) tau else max(tt)
  len <- diff(c(tt, upper))
  Rt <- colSums(prep$R)
  dl <- ifelse(Rt > 0, colSums(prep$dN) / ifelse(Rt > 0, Rt, 1), 0)
  S <- cumprod(pmax(0, 1 - dl))
  dF <- -diff(c(1, S))
  list(len = len, dF = dF, t1 = tt[1], upper = upper, S_pooled = S)
}

#' Global and local functional tests of equal Wang-Chang curves
#'
#' Treats Wang-Chang gap-time survival curves as functional means of
#' subject-level curves and tests `H0: S_0(t) = S_1(t)` for all `t` on the
#' completed-gap grid up to `tau`. With `local = TRUE` it also returns a
#' simultaneous (max-t) band for `Delta(t) = S_1(t) - S_0(t)` and the gap-time
#' intervals in which the curves differ.
#'
#' @inheritParams wc_fh_test
#' @param statistic One of
#'   * `"ks"`: studentized supremum `max_t |Delta(t)| / se(t)`;
#'   * `"l2"`: `integral Delta(t)^2 dt` (Lebesgue measure on gap time);
#'   * `"cvm"`: Cramer-von Mises type `integral Delta(t)^2 dF(t)` with `F` the
#'     pooled Wang-Chang distribution;
#'   * `"integrated"`: Pepe-Fleming weighted integrated difference
#'     `integral w(t) Delta(t) dt`.
#' @param tau Upper limit of the gap-time domain. `Inf` uses the largest
#'   completed gap; a finite `tau` within the bulk of the data is recommended,
#'   because the far tail rests on few subjects. In package simulations the
#'   simultaneous band covered the true difference in 72-89% of datasets when
#'   one group's survival fell to about 1% before `tau`, and in 90-95% when
#'   only times with that survival at least 0.05 were counted
#'   (`data-raw/interval-band-check/`).
#' @param inference `"permutation"` (default; studentized subject-label
#'   permutation, see Details), `"asymptotic"` (Gaussian multiplier for
#'   `"ks"`, the Welch-Satterthwaite chi-square-mixture approximation for
#'   `"l2"` and `"cvm"`, normal for `"integrated"`), or `"jackknife_df"`
#'   (`"integrated"` only: `t` reference with effective df).
#'   Analytic references warn when the smallest group has fewer than 15
#'   subjects, and permutation warns above 2000 subjects; see the
#'   *Small-sample inference* section of [wc_logrank()].
#' @param local Logical; if `TRUE`, return a simultaneous max-t band for
#'   `Delta(t)` and the intervals where zero lies outside it.
#' @param conf.level Confidence level of the simultaneous band.
#'
#' @return A `wc_compare_test` list with the statistic, p-value, the curves
#'   (`curves`: time, `surv0`, `surv1`, `diff`, pointwise `se`), and, if
#'   `local = TRUE`, `band` (with `lower`, `upper`, `differs`), the band
#'   critical value `crit`, and `regions` (contiguous intervals where the band
#'   excludes zero).
#'
#' @details
#' **Functional view.** If every subject has at least one completed gap, the
#' Wang-Chang curve of a group is exactly the mean of the subject empirical
#' gap survival curves. The unit of inference is therefore the subject curve.
#' Subject curves are represented by delete-one-subject jackknife
#' pseudo-curves, which equal the subject empirical curves in that case and
#' give the subject-level linearisation otherwise (for example when some
#' subjects contribute only one censored gap). Each group's covariance is
#' estimated separately (Behrens-Fisher form), so no equal-covariance
#' assumption is made.
#'
#' **L2 / CvM.** The `"asymptotic"` option approximates the null distribution
#' of `T = sum_j v_j Delta_j^2` by `beta * chi^2_d` matching the first two
#' cumulants of the Gaussian quadratic form with covariance
#' `Sigma_1/n_1 + Sigma_0/n_0`, using bias-corrected trace estimators, as in
#' the L2-norm tests of Zhang (2013) and Zhang et al. (2020). The two-sample
#' unequal-covariance form is an adaptation to subject curves.
#'
#' **Studentized permutation.** Group labels are permuted across subjects and
#' the statistic is recomputed after studentization: pointwise for `"ks"`
#' (max-t), by the Welch-Satterthwaite p-value (prepivoting) for `"l2"` and
#' `"cvm"`, and by its pseudo-value standard error for `"integrated"`. The
#' permutation test is exact when the arms are exchangeable under the null.
#' Studentization makes the scalar `"integrated"` test asymptotically valid
#' under unequal censoring or frailty spread (Janssen 1997); for the
#' functional statistics it corrects the marginal scale only, so it is
#' approximate when the two groups' covariance functions differ in shape and
#' the group sizes are unbalanced.
#'
#' **Small samples.** The analytic references are large-sample
#' approximations. In the PSG-shaped smoke test the Gaussian-multiplier `"ks"`
#' reference rejected 13.5% (7 vs 21) and 10.5% (30 vs 90) of null data sets,
#' and the Welch-Satterthwaite `"l2"` reference 9.5% at 7 vs 21 (5.5% at 30 vs
#' 90); the permutation versions held 4-6%. Prefer `"permutation"` unless both
#' groups are large.
#'
#' **Local band.** The band is `Delta(t) +/- c se(t)`, with `c` the
#' `conf.level` quantile of the permutation (or multiplier) distribution of the
#' studentized supremum. A gap time is flagged when zero lies outside the band;
#' under the global null the probability of any flag is at most
#' `1 - conf.level` (single-step max-t; strong familywise control requires
#' subset pivotality, Westfall & Young 1993). The global `"ks"` test rejects at
#' level `1 - conf.level` exactly when some time is flagged. Global envelope
#' tests (Mrkvicka et al. 2020; \pkg{GET}) and interval-wise testing (Pini &
#' Vantini 2017) are related alternatives with different error-rate
#' guarantees; they are not implemented here.
#'
#' **Pepe-Fleming weight.** `w(t) = C_0 C_1 / (p_1 C_1 + p_0 C_0)` with
#' `C_g(t) = min(1, Rbar_g(t) / S_g(t-))` the weighted-risk-set analogue of the
#' censoring survival (`Rbar_g` is the mean subject WRS risk). For data in which
#' all used gaps are completed, `C_g = 1` and the statistic reduces to a
#' restricted mean gap-time difference up to `tau` (compare [wc_rmst_test()]).
#'
#' None of these statistics is a log-rank test; they contrast survival curves,
#' not hazards.
#'
#' @section Calibration in package simulations:
#' Null rejection rates at the 5% level from 5,000 replicates of PSG-shaped
#' data (B = 999; `data-raw/wc-compare-validation/`). Exchangeable arms: equal
#' frailty spread in both arms. Unequal spread: frailty SD 0.9 in the small arm
#' and 0.3 in the large arm, with the same marginal gap distribution.
#'
#' | Statistic, reference | 7 vs 21 | 30 vs 90 | Unequal spread, 7 vs 21 | Unequal spread, 28 vs 84 |
#' |---|---|---|---|---|
#' | CvM, permutation | 4.9 | 5.1 | 6.7 | 5.5 |
#' | L2, permutation | 5.0 | 4.9 | 9.0 | 5.8 |
#' | L2, Welch-Satterthwaite | 9.6 | 5.8 | 13.7 | 6.7 |
#' | integrated, permutation | 5.1 | 5.0 | 9.2 | 5.6 |
#' | KS, permutation | 5.4 | 4.7 | 56.0 | 20.7 |
#' | KS, multiplier | 12.1 | 8.8 | 58.9 | 22.7 |
#'
#' The default statistic is `"cvm"`: it was the best calibrated under
#' unequal frailty spread and had more power than KS against a proportional
#' change in gap scale (43.8% vs 34.2% at 30 vs 90). KS had more power
#' for a change confined to the upper tail (17.0% vs 4.7%), but it is not
#' robust to unequal frailty spread.
#'
#' @references
#' Wang MC, Chang SH (1999). *Journal of the American Statistical
#' Association*, 94, 146-153.
#'
#' Pepe MS, Fleming TR (1989). Weighted Kaplan-Meier statistics: a class of
#' distance tests for censored survival data. *Biometrics*, 45, 497-507.
#' \doi{10.2307/2531492}.
#'
#' Zhang JT (2013). *Analysis of Variance for Functional Data*. Chapman &
#' Hall/CRC, Boca Raton.
#'
#' Zhang JT, Guo J, Zhou B, Cheng MY (2020). A simple two-sample test in high
#' dimensions based on L2-norm. *Journal of the American Statistical
#' Association*, 115, 1011-1027. \doi{10.1080/01621459.2019.1604366}.
#'
#' Janssen A (1997). Studentized permutation tests for non-i.i.d. hypotheses
#' and the generalized Behrens-Fisher problem. *Statistics & Probability
#' Letters*, 36, 9-21.
#'
#' Westfall PH, Young SS (1993). *Resampling-Based Multiple Testing*. Wiley.
#'
#' Mrkvicka T, Myllymaki M, Jilek M, Hahn U (2020). A one-way ANOVA test for
#' functional data with graphical interpretation. *Kybernetika*, 56(3),
#' 432-458. \doi{10.14736/kyb-2020-3-0432}.
#'
#' Myllymaki M, Mrkvicka T (2024). GET: Global envelopes in R. *Journal of
#' Statistical Software*, 111(3), 1-40. \doi{10.18637/jss.v111.i03}.
#'
#' Pini A, Vantini S (2017). Interval-wise testing for functional data.
#' *Journal of Nonparametric Statistics*, 29(2), 407-424.
#' \doi{10.1080/10485252.2017.1306627}.
#'
#' Dobler D, Beyersmann J, Pauly M (2017). Non-strange weird resampling for
#' complex survival data. *Biometrika*, 104, 699-711.
#'
#' @examples
#' dat <- data.frame(
#'   id = rep(1:6, each = 3), episode = rep(1:3, 6),
#'   gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1),
#'   status = rep(c(1, 1, 0), 6),
#'   arm = rep(c("A", "B"), each = 9)
#' )
#' wc_curve_test(dat, group = "arm", episode = "episode", statistic = "l2",
#'               inference = "asymptotic")
#' @export
wc_curve_test <- function(data, group, id = "id", gap = "gap",
                          status = "status", episode = NULL,
                          statistic = c("cvm", "ks", "l2", "integrated"),
                          tau = Inf,
                          inference = c("permutation", "asymptotic", "jackknife_df"),
                          local = FALSE, conf.level = 0.95, B = 999, seed = NULL) {
  statistic <- match.arg(statistic)
  inference <- match.arg(inference)
  if (inference == "jackknife_df" && statistic != "integrated") {
    stop("inference = 'jackknife_df' is available only for statistic = 'integrated'")
  }
  prep <- .wcc_prep(data, group, id, gap, status, episode, tau,
                    min_per_group = 3L)
  .inference_size_check(prep$grp, inference)
  geom <- .wcc_geom(prep, tau)
  need <- unique(c(statistic, if (local) "ks"))
  st <- .wcc_curve_stats(prep, prep$grp, geom$len, geom$dF, geom$t1, need)
  # studentized scalar used for permutation ("large is extreme")
  stud <- function(s) {
    switch(statistic,
      ks = s$ks,
      l2 = if (is.finite(s$l2_ws$p.value)) -log(max(s$l2_ws$p.value, 1e-300)) else NA_real_,
      cvm = if (is.finite(s$cvm_ws$p.value)) -log(max(s$cvm_ws$p.value, 1e-300)) else NA_real_,
      integrated = if (s$integrated_se > 0) abs(s$integrated / s$integrated_se) else NA_real_
    )
  }
  raw <- switch(statistic, ks = st$ks, l2 = st$l2, cvm = st$cvm,
                integrated = st$integrated)
  obs <- stud(st)
  nu <- Inf
  null <- NULL
  null_ks <- NULL
  ws <- NULL
  if (inference == "permutation") {
    .wcc_check_B(B)
    if (!is.null(seed)) set.seed(seed)
    sims <- lapply(seq_len(B), function(b) {
      sb <- .wcc_curve_stats(prep, .wcc_shuffle(prep$grp), geom$len, geom$dF,
                             geom$t1, need)
      c(stud(sb), if (local) sb$ks else NA_real_)
    })
    sims <- do.call(rbind, sims)
    null <- sims[, 1]
    if (local) null_ks <- sims[, 2]
    p <- .wcc_perm_p(obs, null)
  } else {
    if (local || statistic == "ks") {
      if (!is.null(seed)) set.seed(seed)
      null_ks <- .wcc_multiplier_ks(st, B)
    }
    p <- switch(statistic,
      ks = .wcc_perm_p(st$ks, null_ks),
      l2 = {
        ws <- st$l2_ws
        ws$p.value
      },
      cvm = {
        ws <- st$cvm_ws
        ws$p.value
      },
      integrated = {
        if (inference == "jackknife_df") {
          nu <- .wcc_nu_two(st$integrated_pseudo$a0, st$integrated_pseudo$a1)
          .inference_nu_check(nu, inference)
          2 * stats::pt(obs, nu, lower.tail = FALSE)
        } else {
          2 * stats::pnorm(-obs)
        }
      }
    )
  }
  se <- sqrt(st$v)
  curves <- data.frame(time = prep$times, surv0 = st$S0, surv1 = st$S1,
                       diff = st$D, se = se)
  out <- list(
    method = paste0("Wang-Chang functional curve test (", statistic, ")"),
    estimand = "Wang-Chang marginal recurrent gap-time survival curves (difference S1 - S0)",
    statistic_type = statistic, inference = inference,
    group0 = prep$lev[1], group1 = prep$lev[2], n_subjects = prep$n,
    tau = geom$upper, statistic = raw, studentized = obs, nu = nu,
    p.value = p, ws = ws, curves = curves,
    B = if (inference == "permutation" || statistic == "ks" || local) B else NULL
  )
  if (statistic == "integrated") {
    out$estimate <- st$integrated
    out$se <- st$integrated_se
    out$curves$pf_weight <- st$integrated_weight
  }
  if (local) {
    crit <- unname(stats::quantile(null_ks[is.finite(null_ks)], conf.level,
                                   type = 1))
    ok <- st$ks_ok
    lower <- ifelse(ok, st$D - crit * se, NA_real_)
    upper <- ifelse(ok, st$D + crit * se, NA_real_)
    differs <- ok & (lower > 0 | upper < 0)
    out$crit <- crit
    out$conf.level <- conf.level
    out$band <- data.frame(time = prep$times, diff = st$D, se = se,
                           lower = lower, upper = upper, differs = differs)
    out$regions <- .wcc_regions(prep$times, differs, st$D, geom$upper)
  }
  .wcc_new(out)
}

#' Gaussian multiplier null distribution of the studentized supremum
#' @keywords internal
#' @noRd
.wcc_multiplier_ks <- function(st, B) {
  X0 <- sweep(st$p0$X, 2, colMeans(st$p0$X), "-") / st$p0$n
  X1 <- sweep(st$p1$X, 2, colMeans(st$p1$X), "-") / st$p1$n
  # rescale so that sum of squares matches the (n_g - 1) variance divisor
  X0 <- X0 * sqrt(st$p0$n / (st$p0$n - 1))
  X1 <- X1 * sqrt(st$p1$n / (st$p1$n - 1))
  ok <- st$ks_ok
  s <- sqrt(st$v[ok])
  vapply(seq_len(B), function(b) {
    xi0 <- stats::rnorm(nrow(X0))
    xi1 <- stats::rnorm(nrow(X1))
    D <- drop(crossprod(xi1, X1[, ok, drop = FALSE])) -
      drop(crossprod(xi0, X0[, ok, drop = FALSE]))
    max(abs(D) / s)
  }, numeric(1))
}

#' Contiguous intervals where a flag is TRUE
#' @keywords internal
#' @noRd
.wcc_regions <- function(times, flag, D, upper) {
  if (!any(flag)) {
    return(data.frame(start = numeric(), end = numeric(), direction = character()))
  }
  r <- rle(flag)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1
  nxt <- c(times[-1], upper)
  keep <- r$values
  data.frame(
    start = times[starts[keep]],
    end = nxt[ends[keep]],
    direction = ifelse(D[starts[keep]] > 0, "surv1 > surv0", "surv1 < surv0")
  )
}

#' Simultaneous max-t band for the difference of Wang-Chang curves
#'
#' Convenience wrapper for `wc_curve_test(..., statistic = "ks", local = TRUE)`
#' that reports where in gap time two Wang-Chang curves differ.
#'
#' @inheritParams wc_curve_test
#' @return As [wc_curve_test()] with `local = TRUE`.
#' @references
#' Westfall PH, Young SS (1993). *Resampling-Based Multiple Testing*. Wiley.
#'
#' Mrkvicka T, Myllymaki M, Jilek M, Hahn U (2020). *Kybernetika*, 56(3),
#' 432-458. \doi{10.14736/kyb-2020-3-0432}.
#'
#' Pini A, Vantini S (2017). *Journal of Nonparametric Statistics*, 29(2),
#' 407-424. \doi{10.1080/10485252.2017.1306627}.
#' @examples
#' dat <- data.frame(
#'   id = rep(1:6, each = 3), episode = rep(1:3, 6),
#'   gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1),
#'   status = rep(c(1, 1, 0), 6),
#'   arm = rep(c("A", "B"), each = 9)
#' )
#' wc_interval_test(dat, group = "arm", episode = "episode", B = 99, seed = 1)$band
#' @export
wc_interval_test <- function(data, group, id = "id", gap = "gap",
                             status = "status", episode = NULL, tau = Inf,
                             inference = c("permutation", "asymptotic"),
                             conf.level = 0.95, B = 999, seed = NULL) {
  inference <- match.arg(inference)
  wc_curve_test(data, group, id = id, gap = gap, status = status,
                episode = episode, statistic = "ks", tau = tau,
                inference = inference, local = TRUE, conf.level = conf.level,
                B = B, seed = seed)
}

#' K-group WRS rank test core with optional strata (shared by stratified and
#' trend tests)
#' @keywords internal
#' @noRd
.wcc_kgroup <- function(prep, zfun, rg, inference, B, seed, stratified) {
  n <- prep$n
  st <- if (stratified) prep$strata else NULL
  core <- .wcc_core(prep$R, prep$dN, zfun(prep$grp), rg, st)
  G <- core$G
  V <- .wcc_hc0(core$psi)
  nu <- Inf
  null <- NULL
  if (inference == "jackknife_df") {
    jk <- .wcc_jackknife(.wcc_core_jackknife(prep$R, prep$dN,
                                             zfun(prep$grp), rg, st), n)
    V <- jk$V
    nu <- jk$nu
    .inference_nu_check(nu, inference)
  }
  wd <- .wcc_wald(G, V, nu)
  p <- wd$p.value
  if (inference == "permutation") {
    .wcc_check_B(B)
    if (!is.null(seed)) set.seed(seed)
    null <- vapply(seq_len(B), function(b) {
      cb <- .wcc_core(prep$R, prep$dN, zfun(.wcc_shuffle(prep$grp, st)), rg, st)
      .wcc_wald(cb$G, .wcc_hc0(cb$psi))$chisq
    }, numeric(1))
    p <- .wcc_perm_p(wd$chisq, null)
  }
  list(G = G, V = V, nu = nu, wald = wd, p.value = p, core = core,
       B = if (is.null(null)) NULL else B)
}

#' Stratified K-group WRS rank test for recurrent gap times
#'
#' Stratified version of the K-group Luo-Huang weighted-risk-set rank test
#' ([wc_logrank_k()]) with Fleming-Harrington weights. Within each stratum
#' (for example site or night) the pooled WRS hazard, expected group
#' fractions and FH weights are computed from that stratum's subjects only;
#' the score vectors and subject influence vectors are then summed across
#' strata, and an omnibus Wald statistic with `K - 1` degrees of freedom is
#' formed.
#'
#' @inheritParams wc_fh_test
#' @param group Character scalar naming a subject-level grouping variable with
#'   `K >= 2` levels (reference = first factor level, or smallest value).
#' @param strata Character scalar naming a subject-level stratum variable.
#' @param inference `"permutation"` (default; group labels permuted within
#'   strata, Wald statistic recomputed), `"jackknife_df"` (jackknife covariance
#'   and Hotelling-type `F(q, nu_hat - q + 1)` reference), or `"asymptotic"`
#'   (HC0 chi-square).
#'   Analytic references warn when the smallest group has fewer than 15
#'   subjects, and permutation warns above 2000 subjects; see the
#'   *Small-sample inference* section of [wc_logrank()].
#'
#' @return A `wc_compare_test` list with score vector, covariance, chi-square,
#'   `df`, `F`/`df2` (for `"jackknife_df"`), `nu`, and `p.value`.
#'
#' @details With a single stratum and `gamma = 0`, `inference = "asymptotic"`
#' reproduces [wc_logrank_k()]. Stratification targets a common within-stratum
#' Wang-Chang curve contrast; it does not estimate a marginal curve across
#' strata.
#'
#' @references
#' Luo X, Huang CY (2011). *Statistics in Medicine*, 30, 301-311.
#' \doi{10.1002/sim.4074}.
#'
#' Harrington DP, Fleming TR (1982). *Biometrika*, 69, 553-566.
#'
#' Fleming TR, Harrington DP (1991). *Counting Processes and Survival
#' Analysis*. Wiley.
#'
#' @examples
#' dat <- data.frame(
#'   id = rep(1:8, each = 3), episode = rep(1:3, 8),
#'   gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1,
#'           2, 2, 3, 5, 1, 2),
#'   status = rep(c(1, 1, 0), 8),
#'   arm = rep(rep(c("A", "B"), each = 6), 2),
#'   site = rep(c("s1", "s2"), each = 12)
#' )
#' wc_stratified_test(dat, group = "arm", strata = "site", episode = "episode",
#'                    inference = "asymptotic")
#' @export
wc_stratified_test <- function(data, group, strata, id = "id", gap = "gap",
                               status = "status", episode = NULL, rho = 0,
                               gamma = 0, tau = Inf,
                               inference = c("permutation", "jackknife_df", "asymptotic"),
                               B = 999, seed = NULL) {
  inference <- match.arg(inference)
  .wcc_check_rg(rho, gamma)
  prep <- .wcc_prep(data, group, id, gap, status, episode, tau,
                    strata = strata, two_groups = FALSE, min_per_group = 1L)
  .inference_size_check(prep$grp, inference)
  lev <- prep$lev
  zfun <- function(lab) {
    matrix(vapply(lev[-1], function(g) as.numeric(lab == g), numeric(length(lab))),
           ncol = length(lev) - 1)
  }
  res <- .wcc_kgroup(prep, zfun, matrix(c(rho, gamma), 1), inference, B, seed,
                     stratified = TRUE)
  .wcc_new(list(
    method = "Stratified K-group FH-weighted WRS (Luo-Huang G_rho*-type) recurrent gap-time rank test",
    estimand = "Wang-Chang recurrent gap-time survival, within-stratum weighted hazard contrasts",
    rho = rho, gamma = gamma, inference = inference, groups = lev,
    strata = unique(prep$strata), n_subjects = prep$n,
    score = stats::setNames(res$G, lev[-1]), cov = res$V,
    statistic = res$wald$chisq, chisq = res$wald$chisq, df = res$wald$df,
    F = res$wald$F, df2 = res$wald$df2, nu = res$nu, p.value = res$p.value,
    B = res$B
  ))
}

#' Ordered-trend WRS rank test for recurrent gap times
#'
#' One-degree-of-freedom trend test across `K` ordered groups based on the
#' weighted-risk-set (Luo-Huang `G_rho*`-type) score with Fleming-Harrington
#' weights. The subject covariate is the numeric score of the subject's group,
#' which is equivalent to the contrast `c'U` of the `K - 1` group score vector
#' `U` with `c_k = s_k - s_1`.
#'
#' @inheritParams wc_stratified_test
#' @param scores Numeric group scores. Either named by group level, or
#'   unnamed and in the order of `levels(data[[group]])` for a factor (sorted
#'   unique values otherwise). Default `1, ..., K`.
#' @param strata Optional character scalar naming a stratum variable; if given,
#'   the score is summed over strata and permutation is within strata.
#'
#' @return A `wc_compare_test` list with the score `G`, `se`, `z`,
#'   `p.value`, `nu`, and the scores used. Positive `z` means groups with
#'   higher scores have shorter gaps (more completed gaps than expected).
#'
#' @details A 1-df trend test is typically better calibrated in small samples
#' than the `(K - 1)`-df omnibus test, because a scalar variance estimate is
#' less noisy than a covariance matrix. With two groups and scores `0, 1` in
#' first-appearance order it reproduces [wc_logrank()] (`gamma = 0`,
#' `inference = "asymptotic"`).
#'
#' @references
#' Luo X, Huang CY (2011). *Statistics in Medicine*, 30, 301-311.
#' \doi{10.1002/sim.4074}.
#'
#' Tarone RE (1975). Tests for trend in life table analysis. *Biometrika*,
#' 62, 679-682.
#'
#' Harrington DP, Fleming TR (1982). *Biometrika*, 69, 553-566.
#'
#' @examples
#' dat <- data.frame(
#'   id = rep(1:9, each = 3), episode = rep(1:3, 9),
#'   gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1,
#'           2, 2, 3, 5, 1, 2, 6, 4, 3),
#'   status = rep(c(1, 1, 0), 9),
#'   dose = rep(c("low", "mid", "high"), each = 9)
#' )
#' wc_trend_test(dat, group = "dose", episode = "episode",
#'               scores = c(low = 0, mid = 1, high = 2), inference = "asymptotic")
#' @export
wc_trend_test <- function(data, group, scores = NULL, strata = NULL, id = "id",
                          gap = "gap", status = "status", episode = NULL,
                          rho = 0, gamma = 0, tau = Inf,
                          inference = c("permutation", "jackknife_df", "asymptotic"),
                          B = 999, seed = NULL) {
  inference <- match.arg(inference)
  .wcc_check_rg(rho, gamma)
  prep <- .wcc_prep(data, group, id, gap, status, episode, tau,
                    strata = strata, two_groups = FALSE, min_per_group = 1L)
  .inference_size_check(prep$grp, inference)
  gcol <- data[[group]]
  ordlev <- if (is.factor(gcol)) levels(droplevels(gcol)) else as.character(sort(unique(gcol)))
  if (is.null(scores)) scores <- seq_along(ordlev)
  if (is.null(names(scores))) {
    if (length(scores) != length(ordlev)) {
      stop("scores must have one value per group level")
    }
    names(scores) <- ordlev
  }
  if (!all(prep$lev %in% names(scores))) {
    stop("scores are missing for groups: ",
         paste(setdiff(prep$lev, names(scores)), collapse = ", "))
  }
  if (!is.numeric(scores) || anyNA(scores)) stop("scores must be numeric")
  zfun <- function(lab) matrix(unname(scores[lab]), ncol = 1)
  res <- .wcc_kgroup(prep, zfun, matrix(c(rho, gamma), 1), inference, B, seed,
                     stratified = !is.null(strata))
  se <- sqrt(res$V[1, 1])
  z <- if (se > 0) res$G / se else NA_real_
  p <- if (inference == "permutation") res$p.value else if (is.finite(res$nu)) {
    2 * stats::pt(abs(z), res$nu, lower.tail = FALSE)
  } else {
    2 * stats::pnorm(-abs(z))
  }
  .wcc_new(list(
    method = "Ordered-trend FH-weighted WRS (Luo-Huang G_rho*-type) recurrent gap-time rank test",
    estimand = "Wang-Chang marginal recurrent gap-time survival (1-df trend in weighted hazard contrast)",
    rho = rho, gamma = gamma, inference = inference,
    scores = scores[prep$lev], n_subjects = prep$n, G = res$G, se = se,
    z = z, statistic = z, chisq = z^2, df = 1L, nu = res$nu, p.value = p,
    B = res$B
  ))
}

#' Equivalence (TOST) test for the Wang-Chang restricted mean gap-time
#' difference
#'
#' Two one-sided tests of `H0: Delta <= lower` or `Delta >= upper` against
#' `H1: lower < Delta < upper`, where `Delta = mu_1(tau) - mu_0(tau)` is the
#' difference in Wang-Chang restricted mean gap times (second group minus
#' reference). Equivalence is concluded at level `alpha` when both one-sided
#' tests reject, equivalently when the `1 - 2 alpha` confidence interval lies
#' inside `(lower, upper)`.
#'
#' @inheritParams wc_rmst_test
#' @param margins Numeric length-2 vector `c(lower, upper)` with
#'   `lower < upper`, in gap-time units. Margins must be pre-specified on
#'   substantive grounds.
#' @param alpha One-sided level of each test.
#' @param inference `"jackknife_df"` (default; `t` reference with group-wise
#'   effective df) or `"asymptotic"` (normal). Permutation is not offered,
#'   because the TOST null hypotheses are not exchangeability hypotheses.
#'   Analytic references warn when the smallest group has fewer than 15
#'   subjects, and permutation warns above 2000 subjects; see the
#'   *Small-sample inference* section of [wc_logrank()].
#'
#' @return A `wc_compare_test` list with the estimate, `se`, both one-sided
#'   p-values, the TOST `p.value` (their maximum), the `1 - 2 alpha` interval
#'   and a logical `equivalent`.
#'
#' @details The restricted mean is a per-subject mean; see [wc_rmst_test()].
#'
#' @references
#' Schuirmann DJ (1987). A comparison of the two one-sided tests procedure and
#' the power approach for assessing the equivalence of average
#' bioavailability. *Journal of Pharmacokinetics and Biopharmaceutics*, 15,
#' 657-680.
#'
#' Royston P, Parmar MKB (2013). *BMC Medical Research Methodology*, 13, 152.
#' \doi{10.1186/1471-2288-13-152}.
#'
#' @examples
#' dat <- data.frame(
#'   id = rep(1:6, each = 3), episode = rep(1:3, 6),
#'   gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4, 3, 5, 2, 4, 6, 1),
#'   status = rep(c(1, 1, 0), 6),
#'   arm = rep(c("A", "B"), each = 9)
#' )
#' wc_tost(dat, group = "arm", episode = "episode", tau = 4,
#'         margins = c(-1, 1))
#' @export
wc_tost <- function(data, group, tau, margins, id = "id", gap = "gap",
                    status = "status", episode = NULL, alpha = 0.05,
                    inference = c("jackknife_df", "asymptotic")) {
  inference <- match.arg(inference)
  if (missing(margins) || !is.numeric(margins) || length(margins) != 2 ||
      !(margins[1] < margins[2])) {
    stop("margins must be c(lower, upper) with lower < upper")
  }
  fit <- wc_rmst_test(data, group, tau = tau, id = id, gap = gap,
                      status = status, episode = episode,
                      inference = if (inference == "asymptotic") "asymptotic" else "jackknife_df",
                      conf.level = 1 - 2 * alpha)
  est <- fit$estimate
  se <- fit$se
  df <- fit$nu
  pfun <- function(x, lower.tail) {
    if (is.finite(df)) stats::pt(x, df, lower.tail = lower.tail) else
      stats::pnorm(x, lower.tail = lower.tail)
  }
  p_lower <- pfun((est - margins[1]) / se, lower.tail = FALSE)
  p_upper <- pfun((est - margins[2]) / se, lower.tail = TRUE)
  p <- max(p_lower, p_upper)
  .wcc_new(list(
    method = "TOST equivalence test for the Wang-Chang restricted mean gap-time difference",
    estimand = fit$estimand, tau = fit$tau, inference = inference,
    group0 = fit$group0, group1 = fit$group1, n_subjects = fit$n_subjects,
    margins = margins, alpha = alpha, estimate = est, se = se, nu = df,
    p.lower = p_lower, p.upper = p_upper, p.value = p,
    conf.level = 1 - 2 * alpha, conf.int = fit$conf.int,
    equivalent = p < alpha
  ))
}
