#' K-group Luo-Huang weighted-risk-set recurrent gap-time rank test
#'
#' Extends the two-group [wc_logrank()] score-vector construction to `K >= 2`
#' groups. It uses subject-level influence vectors and their empirical
#' covariance so repeated gaps remain clustered. For two groups it is an omnibus
#' version of [wc_logrank()] and gives the same statistic and p-value under
#' every `inference` option.
#'
#' @param data,group,id,gap,status,episode,rho,tau As for [wc_logrank()].
#' @param inference,B,seed Reference distribution for the Wald statistic; see
#'   [wc_logrank()] and the section *Small-sample inference* there.
#'
#' @section Calibration with more than two groups:
#' In package simulations with four groups of 20, 50 or 100 subjects
#' (exponential gaps, gamma frailty variance 0 or 0.5, `rho = 0`;
#' `data-raw/other-tests-validation/results-trend-2000-1000-199-summary.csv`),
#' the 3-df omnibus test rejected at the 5% level under the null:
#'
#' | Frailty | jackknife_df | asymptotic | permutation |
#' |---|---|---|---|
#' | none | 2.9-5.3 | 8.1-12.2 | 4.8-5.1 |
#' | variance 0.5 | 6.6-8.0 | 8.2-13.7 | 5.2-5.7 |
#'
#' The jackknife is conservative with 20 subjects per group and no frailty,
#' and anti-conservative with frailty, as for the two-group test with
#' `rho = 0` (see [wc_logrank()]). Prefer `inference = "permutation"` for the
#' omnibus test when frailty is likely and the groups can be assumed
#' exchangeable under the null. For ordered groups, [wc_trend_test()] held
#' 4.0-5.7% with the jackknife in the same simulations.
#'
#' @return A list with:
#'   * `score`: the `K - 1` score vector `G` (first group is the reference);
#'   * `cov`: the covariance of `G` used for the Wald statistic (HC0 for
#'     `"asymptotic"`, `"hc0_df"` and `"permutation"`; jackknife for
#'     `"jackknife_df"`), and `cov_hc0`, the HC0 covariance;
#'   * `chisq`: the Wald statistic `T^2 = G' V^- G`; `df` its numerical rank `q`;
#'   * `p.value`, `inference`, `nu_hat` (effective degrees of freedom of the
#'     covariance used), and, for the F references, `statistic_F`, `df1` and
#'     `df2`;
#'   * for `"permutation"`, `B` and `permutation_statistic`;
#'   * `subject_influence`, the `n x (K - 1)` matrix of subject contributions
#'     `psi_i`, and `detail`, the event-time table.
#'
#' @references
#' Luo X, Huang CY (2011). Analysis of recurrent gap time data using the weighted
#' risk-set method and the modified within-cluster resampling method.
#' *Statistics in Medicine*, 30, 301-311. \doi{10.1002/sim.4074}.
#'
#' See [wc_logrank()] for the references supporting the small-sample
#' `inference` options.
#'
#' @examples
#' dat <- data.frame(
#'   id = rep(1:9, each = 3), episode = rep(1:3, 9),
#'   gap = rep(c(1, 2, 4), 9) + rep(0:8, each = 3) / 10,
#'   status = rep(c(1, 1, 0), 9), arm = rep(c("A", "B", "C"), each = 9)
#' )
#' # Default: jackknife covariance with an effective-df F reference. With
#' # three subjects per group this warns that permutation is safer.
#' suppressWarnings(wc_logrank_k(dat, group = "arm", episode = "episode")$p.value)
#' wc_logrank_k(dat, group = "arm", episode = "episode",
#'   inference = "permutation", B = 199, seed = 1)$p.value
#' @export
wc_logrank_k <- function(data, group, id = "id", gap = "gap",
                         status = "status", episode = NULL, rho = 0, tau = Inf,
                         inference = c("jackknife_df", "asymptotic", "hc0_df",
                                       "permutation"),
                         B = 999, seed = NULL) {
  inference <- match.arg(inference)
  if (rho < 0) stop("rho must be >= 0")
  d <- .validate_gap_data(data, id, gap, status, episode)
  if (!group %in% names(d)) stop("Missing group column: ", group)
  recs <- .subject_records(d, id, gap, status, group = group)
  grp <- vapply(recs, function(x) as.character(x$group), "")
  lev <- .group_levels(d[[group]], grp)
  if (length(lev) < 2) stop("at least two groups required")
  .inference_size_check(grp, inference)
  tt <- .event_grid(recs, tau)
  if (!length(tt)) stop("No completed recurrent gaps within tau")

  cc <- .wrs_components(recs, tt)
  Z <- vapply(lev[-1], function(g) as.numeric(grp == g), numeric(length(grp)))
  Z <- matrix(Z, nrow = length(grp))
  inf <- .wrs_inference(cc, Z, rho, inference = inference, B = B, seed = seed)
  .inference_nu_check(inf$nu_hat, inference)

  out <- list(
    method = "K-group Luo-Huang WRS G_rho* omnibus test (score-vector extension)",
    rho = rho, groups = lev,
    score = stats::setNames(inf$G, lev[-1]),
    cov = inf$V, cov_hc0 = inf$V_hc0,
    chisq = inf$T2, df = inf$rank, p.value = inf$p.value,
    inference = inference, nu_hat = inf$nu_hat,
    statistic_F = inf$statistic_F, df1 = inf$df1, df2 = inf$df2
  )
  if (inference == "permutation") {
    out$B <- inf$B
    out$permutation_statistic <- inf$permutation_statistic
  }
  psi <- inf$psi
  colnames(psi) <- lev[-1]
  rownames(psi) <- vapply(recs, function(r) as.character(r$id), character(1))
  out$subject_influence <- psi
  out$detail <- data.frame(
    time = tt, risk = inf$setup$risk, dN = inf$setup$dN,
    weight = inf$setup$w
  )
  out
}

#' Pooled quantities of the WRS score that do not depend on group labels
#'
#' @param cc Output of `.wrs_components()`.
#' @param rho Rank-weight parameter.
#' @return A list of pooled risk, events, hazard increments, weights, and the
#'   weighted martingale increments `wdM` (`n x T`).
#' @keywords internal
#' @noRd
.wrs_setup <- function(cc, rho) {
  risk <- colSums(cc$R_i)
  dN <- colSums(cc$dN_i)
  dl <- ifelse(risk > 0, dN / risk, 0)
  surv_left <- c(1, utils::head(cumprod(pmax(0, 1 - dl)), -1))
  w <- surv_left^rho
  dM <- cc$dN_i - cc$R_i * rep(dl, each = nrow(cc$R_i))
  wdM <- dM * rep(w, each = nrow(dM))
  list(risk = risk, dN = dN, dl = dl, surv_left = surv_left, w = w,
       wdM = wdM, a = rowSums(wdM), n = nrow(cc$R_i))
}

#' Subject influence matrix of the WRS score for a label matrix
#'
#' `psi_ik = sum_j w_j dM_ij (Z_ik - e_jk)` with
#' `e_jk = sum_l R_lj Z_lk / R_j`. The pooled pieces are label-free, so this is
#' also the inner step of the label-permutation reference.
#'
#' @param cc,setup Output of `.wrs_components()` and `.wrs_setup()`.
#' @param Z `n x q` numeric 0/1 group-indicator matrix.
#' @return `n x q` matrix `psi`; its column means are the score `G`.
#' @keywords internal
#' @noRd
.wrs_psi <- function(cc, setup, Z) {
  e <- crossprod(cc$R_i, Z) / setup$risk
  e[!is.finite(e)] <- 0
  Z * setup$a - setup$wdM %*% e
}

#' Leave-one-subject-out jackknife replicates of the WRS score
#'
#' Recomputes the pooled risk set, hazard, left-continuous survival weight and
#' group fractions without subject `i`, which is exactly the score of the data
#' with subject `i` removed (the grid times at which only subject `i` had
#' events contribute zero).
#'
#' @param cc Output of `.wrs_components()`.
#' @param Z `n x q` group indicator matrix.
#' @param rho Rank-weight parameter.
#' @return `n x q` matrix whose row `i` is `G_(-i)`.
#' @keywords internal
#' @noRd
.wrs_jackknife <- function(cc, Z, rho) {
  n <- nrow(Z)
  q <- ncol(Z)
  R <- colSums(cc$R_i)
  D <- colSums(cc$dN_i)
  R1 <- crossprod(cc$R_i, Z)
  D1 <- crossprod(cc$dN_i, Z)
  out <- matrix(0, n, q)
  for (i in seq_len(n)) {
    Rm <- R - cc$R_i[i, ]
    Dm <- D - cc$dN_i[i, ]
    pos <- Rm > 0
    if (rho != 0) {
      dl <- numeric(length(Rm))
      dl[pos] <- Dm[pos] / Rm[pos]
      w <- c(1, utils::head(cumprod(pmax(0, 1 - dl)), -1))^rho
    } else {
      w <- rep(1, length(Rm))
    }
    for (k in seq_len(q)) {
      R1m <- R1[, k] - cc$R_i[i, ] * Z[i, k]
      D1m <- D1[, k] - cc$dN_i[i, ] * Z[i, k]
      e <- numeric(length(Rm))
      e[pos] <- R1m[pos] / Rm[pos]
      out[i, k] <- sum(w * (D1m - Dm * e)) / (n - 1)
    }
  }
  out
}

#' Effective degrees of freedom of a sum-of-outer-products covariance
#'
#' Moment-matches `V = sum_i c_i c_i'` to a scaled Wishart(`nu`, `Sigma / nu`):
#' `nu_hat = (tr(V^2) + tr(V)^2) / sum_i ||c_i c_i' - V / n||_F^2`.
#'
#' @param cmat `n x q` matrix with rows `c_i`.
#' @param V `q x q` matrix equal to `crossprod(cmat)`.
#' @return Scalar `nu_hat` (`Inf` when every `c_i c_i'` equals `V / n`).
#' @keywords internal
#' @noRd
.effective_df <- function(cmat, V) {
  n <- nrow(cmat)
  q <- ncol(cmat)
  dev <- 0
  for (a in seq_len(q)) {
    for (b in seq_len(q)) {
      dev <- dev + sum((cmat[, a] * cmat[, b] - V[a, b] / n)^2)
    }
  }
  num <- sum(V * t(V)) + sum(diag(V))^2
  if (dev <= 0) return(Inf)
  num / dev
}

#' Wald statistic with a generalized inverse
#' @keywords internal
#' @noRd
.wald_quadform <- function(G, V) {
  pin <- .pinv_rank(V)
  stat <- if (pin$rank) as.numeric(t(G) %*% pin$inv %*% G) else NA_real_
  list(stat = stat, rank = pin$rank)
}

#' Inference for the WRS `G_rho*` score vector
#'
#' Shared by [wc_logrank()] and [wc_logrank_k()] so the two-group versions agree
#' under every inference option.
#'
#' @param cc Output of `.wrs_components()`.
#' @param Z `n x q` group indicator matrix (reference group omitted).
#' @param rho Rank-weight parameter.
#' @param inference One of `"asymptotic"`, `"jackknife_df"`, `"hc0_df"`,
#'   `"permutation"`.
#' @param B,seed Permutation settings.
#' @return A list with the score, covariance, statistic, p-value and
#'   diagnostics.
#' @keywords internal
#' @noRd
.wrs_inference <- function(cc, Z, rho, inference = "asymptotic", B = 999,
                           seed = NULL) {
  setup <- .wrs_setup(cc, rho)
  n <- setup$n
  psi <- .wrs_psi(cc, setup, Z)
  G <- colMeans(psi)
  V_hc0 <- crossprod(psi) / n^2

  if (inference == "jackknife_df") {
    Gj <- .wrs_jackknife(cc, Z, rho)
    cmat <- sqrt((n - 1) / n) * sweep(Gj, 2, colMeans(Gj))
    V <- crossprod(cmat)
  } else {
    cmat <- psi / n
    V <- V_hc0
  }
  nu_hat <- .effective_df(cmat, V)
  wq <- .wald_quadform(G, V)
  T2 <- wq$stat
  q <- wq$rank

  out <- list(G = G, psi = psi, V = V, V_hc0 = V_hc0, T2 = T2, rank = q,
              nu_hat = nu_hat, statistic_F = NA_real_, df1 = NA_real_,
              df2 = NA_real_, p.value = NA_real_, setup = setup)
  if (is.na(T2)) return(out)

  if (inference == "asymptotic") {
    out$p.value <- stats::pchisq(T2, q, lower.tail = FALSE)
  } else if (inference %in% c("jackknife_df", "hc0_df")) {
    # Hotelling-type reference: T2 (nu - q + 1) / (nu q) ~ F(q, nu - q + 1).
    # nu is floored at q + 0.5 so the denominator df is at least 1.5.
    nu <- max(nu_hat, q + 0.5)
    out$statistic_F <- T2 * (nu - q + 1) / (nu * q)
    out$df1 <- q
    out$df2 <- nu - q + 1
    out$p.value <- stats::pf(out$statistic_F, q, nu - q + 1,
                             lower.tail = FALSE)
  } else if (inference == "permutation") {
    if (length(B) != 1 || is.na(B) || B < 1 || B != as.integer(B)) {
      stop("B must be a positive integer")
    }
    if (!is.null(seed)) set.seed(seed)
    # psi = Z * a - wdM diag(1 / risk) R' Z, and only Z changes under
    # permutation, so precompute the n x n matrix once: each permutation then
    # costs O(n^2 q) instead of O(n T q).
    inv_risk <- ifelse(setup$risk > 0, 1 / setup$risk, 0)
    M <- tcrossprod(setup$wdM * rep(inv_risk, each = n), cc$R_i)
    perm_stat <- numeric(B)
    for (b in seq_len(B)) {
      Zb <- Z[sample.int(n), , drop = FALSE]
      psib <- Zb * setup$a - M %*% Zb
      perm_stat[b] <- .wald_quadform(colMeans(psib), crossprod(psib) / n^2)$stat
    }
    # A small relative tolerance treats floating-point ties as ties.
    tol <- 1e-10 * max(1, abs(T2))
    out$p.value <- (1 + sum(perm_stat >= T2 - tol, na.rm = TRUE)) / (B + 1)
    out$B <- as.integer(B)
    out$permutation_statistic <- perm_stat
  }
  out
}
