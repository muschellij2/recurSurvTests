#' Averaged-residual model checks for the Wang-Chang-weighted Cox model
#'
#' Checks the functional form of covariates, the link function, or the model
#' as a whole for a [wc_coxph()] fit, using the averaged martingale-like
#' residual processes of Huang, Luo and Follmann (2011). Proportional hazards
#' is checked by [wc_ph_test()], whose default `"score_process"` method is the
#' pseudo-score process test of the same paper.
#'
#' @section Averaged residuals:
#' For subject \eqn{i}, let \eqn{N_i^*(t)} and \eqn{R_i^*(t)} be the averaged
#' counting and at-risk processes over the \eqn{m_i^*} used gaps, each gap
#' weighted \eqn{1/m_i^*}. The averaged martingale-like residual is
#' \deqn{\hat M_i^*(t) = N_i^*(t) - \int_0^t \exp(Z_i^\top \hat\beta)
#'   R_i^*(u)\, d\hat\Lambda_0^*(u).}
#' It is the observed minus the expected proportion of the subject's used gaps
#' that end in an event by gap time \eqn{t}. It is not a martingale.
#'
#' @section Processes:
#' All checks are special cases of
#' \deqn{W^*(t, z) = \sum_i I(V_i \le z)\, \hat M_i^*(t),}
#' for an index \eqn{V_i}:
#' - `"functional_form"`: \eqn{V_i = Z_{ik}} at \eqn{t = \tau} (the
#'   partial-mean process), one test per covariate. A systematic trend
#'   suggests that the covariate needs a transformation.
#' - `"link"`: \eqn{V_i = Z_i^\top\hat\beta} at \eqn{t = \tau}.
#' - `"global"`: \eqn{I(Z_i \le z)} componentwise, over gap time \eqn{t} and
#'   the observed covariate vectors \eqn{z}. This omnibus check is sketched in
#'   the discussion of Huang, Luo and Follmann (2011).
#'
#' The null distribution is approximated, as in Huang, Luo and Follmann (2011)
#' and Spiekerman and Lin (1996), by
#' \eqn{\sum_i \xi_i \hat\Psi_i(t, z)} with i.i.d. subject multipliers
#' \eqn{\xi_i}. Here \eqn{\hat\Psi_i} is the influence function of
#' \eqn{W^*}, which corrects for estimating \eqn{\beta} and
#' \eqn{\Lambda_0}. The statistic is \eqn{\sup |W^*|}, and p-values are
#' \eqn{(1 + \#\{T^*_b \ge T\})/(B + 1)}.
#'
#' With `standardize = TRUE`, each point of \eqn{W^*} and of the simulated
#' processes is divided by its estimated standard deviation
#' \eqn{\{\sum_i \hat\Psi_i(t, z)^2\}^{1/2}} before the supremum is taken,
#' as in the standardized tests of Choi et al. (2024). Points with a
#' negligible standard deviation (for example the largest \eqn{z}, where
#' \eqn{W^*} is identically zero) are excluded. Standardization gives
#' points in the tails of the covariate distribution more weight; Choi et al.
#' found it more powerful in the AFT setting.
#'
#' @section Assumptions and calibration:
#' - Covariates must be subject-level (constant across a subject's used
#'   gaps).
#' - The method assumes that gap times are exchangeable within a subject (for
#'   example, a renewal process given a frailty). Huang, Luo and Follmann
#'   suggest comparing with a Lin-Wei-Ying check on first gaps only. A
#'   disagreement points to a trend across episodes.
#' - Like [wc_ph_test()], the multiplier keeps \eqn{\hat\Psi_i} fixed and
#'   inherits first-order (HC0-type) calibration. See
#'   `data-raw/wc-cox-check-hlf/` for a replication of the published
#'   simulations.
#'
#' @param fit A [wc_coxph()] object.
#' @param type `"functional_form"` (default), `"link"` or `"global"`.
#' @param covariate For `"functional_form"`, covariate names or column
#'   indices to check. Defaults to all.
#' @param B Number of multiplier replicates.
#' @param seed Optional integer seed for the multipliers.
#' @param multiplier `"gaussian"` or `"rademacher"` subject multipliers.
#' @param n_paths Number of simulated processes to keep for plotting.
#' @param standardize Logical; divide the processes pointwise by their
#'   estimated standard deviation before taking the supremum. Default
#'   `FALSE`, the unstandardized test of Huang, Luo and Follmann (2011).
#' @param max_grid For `"global"`, the largest number of gap-time and
#'   covariate grid points used for the supremum (each is thinned to at most
#'   this many quantile points).
#'
#' @return An object of class `wc_cox_check`, with:
#' - `table`: a data frame of statistics and p-values;
#' - `type`, `B`, `multiplier` and `n_subjects`;
#' - for `"functional_form"` and `"link"`, `processes`: a list with one
#'   element per test, each holding `z`, `observed` and `paths`;
#' - `sup_null`: the simulated suprema.
#'
#' Methods: `print()`, `plot()` and `broom::tidy()`.
#'
#' @references
#' Huang CY, Luo X, Follmann DA (2011). A model checking method for the
#' proportional hazards model with recurrent gap time data. *Biostatistics*,
#' 12, 535-547. \doi{10.1093/biostatistics/kxq071}.
#'
#' Lin DY, Wei LJ, Ying Z (1993). Checking the Cox model with cumulative sums
#' of martingale-based residuals. *Biometrika*, 80, 557-572.
#' \doi{10.1093/biomet/80.3.557}.
#'
#' Choi D, Bae W, Yan J, Kang S (2024). A general model-checking procedure for
#' semiparametric accelerated failure time models. *Statistics and
#' Computing*, 34, 117. \doi{10.1007/s11222-024-10431-7}.
#'
#' Spiekerman CF, Lin DY (1996). Checking the marginal Cox model for
#' correlated failure time data. *Biometrika*, 83, 143-156.
#' \doi{10.1093/biomet/83.1.143}.
#'
#' Huang Y, Chen YQ (2003). Marginal regression of gaps between recurrent
#' events. *Lifetime Data Analysis*, 9, 293-303.
#' \doi{10.1023/A:1025892922453}.
#'
#' @seealso [wc_coxph()], [wc_ph_test()].
#'
#' @examples
#' set.seed(1)
#' dat <- do.call(rbind, lapply(1:40, function(i) {
#'   z <- runif(1, 0, 3)
#'   ev <- cumsum(rexp(20, rate = exp(0.5 * z)))
#'   ev <- ev[ev < 2]
#'   g <- diff(c(0, ev, 2))
#'   data.frame(id = i, gap = g, status = c(rep(1, length(ev)), 0), z = z)
#' }))
#' fit <- wc_coxph(~ z, dat)
#' ff <- wc_cox_check(fit, B = 200, seed = 1)
#' ff
#' plot(ff)
#' wc_cox_check(fit, type = "link", B = 200, seed = 1)
#'
#' @export
wc_cox_check <- function(fit, type = c("functional_form", "link", "global"),
                         covariate = NULL, B = 1000, seed = NULL,
                         multiplier = c("gaussian", "rademacher"),
                         n_paths = 20, standardize = FALSE,
                         max_grid = 50) {
  if (!inherits(fit, "wc_coxph")) stop("fit must be a wc_coxph object")
  type <- match.arg(type)
  multiplier <- match.arg(multiplier)
  B <- as.integer(B)
  if (B < 1L) stop("B must be a positive integer")

  eng <- .wc_cox_engine(fit)
  n <- eng$n
  p <- eng$p
  term <- eng$term

  ## Subject-level covariates
  X <- fit$x
  if (is.null(dim(X))) X <- matrix(X, ncol = 1L, dimnames = list(NULL, term))
  sid <- factor(fit$used_data$.wc_id, levels = eng$subject_id)
  first <- !duplicated(sid)
  Xs <- X[first, , drop = FALSE][order(as.integer(sid[first])), , drop = FALSE]
  varies <- vapply(seq_len(p), function(a) {
    any(tapply(X[, a], sid, function(v) diff(range(v))) > 0)
  }, logical(1))
  if (any(varies)) {
    stop(
      "wc_cox_check() needs subject-level covariates; these vary across ",
      "used gaps: ", paste(term[varies], collapse = ", ")
    )
  }

  dM <- eng$dM
  R0 <- eng$R0
  dL <- eng$dL
  S0 <- colSums(R0)
  psi_end <- matrix(vapply(eng$dpsi, rowSums, numeric(n)), n, p)
  I_inv <- solve(matrix(apply(eng$dI, c(2, 3), sum), p, p))
  ## Gamma^{-1} psi_i(inf), n x p
  psiI <- psi_end %*% I_inv
  EdL <- sweep(eng$Ebar, 1, dL, "*") # T x p

  ## Influence matrix Psi (n x nz) at t = tau for indicator matrix Iz (n x nz)
  infl_tau <- function(Iz) {
    Mi <- rowSums(dM)
    what <- crossprod(R0, Iz) / S0 # T x nz
    term1 <- Iz * Mi - dM %*% what
    RdL <- drop(R0 %*% dL)
    REdL <- R0 %*% EdL # n x p
    H <- crossprod(Iz, Xs * RdL - REdL) # nz x p
    term1 - psiI %*% t(H)
  }

  if (!is.null(seed)) set.seed(seed)
  draw <- function(bb) {
    if (multiplier == "gaussian") {
      matrix(stats::rnorm(n * bb), n, bb)
    } else {
      matrix(sample(c(-1, 1), n * bb, replace = TRUE), n, bb)
    }
  }
  pval <- function(null, obs) (1 + sum(null >= obs)) / (B + 1)
  ## Pointwise scale: 1 (unstandardized) or the influence-function SD, with
  ## negligible-SD points dropped (weight 0)
  scale_of <- function(Psi) {
    if (!standardize) return(rep(1, ncol(Psi)))
    sdv <- sqrt(colSums(Psi^2))
    ok <- sdv > 1e-8 * max(sdv, 1e-300)
    ifelse(ok, 1 / sdv, 0)
  }

  if (type %in% c("functional_form", "link")) {
    if (type == "functional_form") {
      idx <- if (is.null(covariate)) {
        seq_len(p)
      } else if (is.character(covariate)) {
        m <- match(covariate, term)
        if (anyNA(m)) stop("Unknown covariate: ", covariate[is.na(m)][1])
        m
      } else {
        as.integer(covariate)
      }
      V <- Xs[, idx, drop = FALSE]
      labs <- term[idx]
    } else {
      V <- matrix(drop(Xs %*% fit$coefficients), ncol = 1L)
      labs <- "linear predictor"
    }
    Mi <- rowSums(dM)
    n_paths <- min(as.integer(n_paths), B)
    procs <- vector("list", ncol(V))
    sup_null <- matrix(NA_real_, B, ncol(V), dimnames = list(NULL, labs))
    T_obs <- numeric(ncol(V))
    Xi <- draw(B)
    for (a in seq_len(ncol(V))) {
      zg <- sort(unique(V[, a]))
      Iz <- outer(V[, a], zg, "<=") * 1
      Psi <- infl_tau(Iz) # n x nz
      sc <- scale_of(Psi)
      obs <- drop(crossprod(Iz, Mi)) * sc
      T_obs[a] <- max(abs(obs))
      sims <- crossprod(Psi, Xi) * sc # nz x B
      sup_null[, a] <- apply(abs(sims), 2, max)
      procs[[a]] <- list(
        z = zg, observed = obs,
        paths = sims[, seq_len(n_paths), drop = FALSE]
      )
    }
    names(procs) <- labs
    tab <- data.frame(
      term = labs, statistic = T_obs,
      p.value = vapply(seq_along(T_obs), function(a) {
        pval(sup_null[, a], T_obs[a])
      }, numeric(1)),
      stringsAsFactors = FALSE
    )
    return(structure(
      list(
        type = type, table = tab, processes = procs, sup_null = sup_null,
        B = B, multiplier = multiplier, n_subjects = n,
        standardize = standardize
      ),
      class = "wc_cox_check"
    ))
  }

  ## Global: sup over (t, z), z over observed covariate vectors
  thin <- function(k, m) {
    if (k <= m) seq_len(k) else unique(round(seq(1, k, length.out = m)))
  }
  zrows <- which(!duplicated(Xs))
  zrows <- zrows[thin(length(zrows), max_grid)]
  Iz <- matrix(1, n, length(zrows))
  for (a in seq_len(p)) {
    Iz <- Iz * outer(Xs[, a], Xs[zrows, a], "<=")
  }
  nt <- length(eng$times)
  tgrid <- thin(nt, max_grid)
  what <- crossprod(R0, Iz) / S0 # T x nz
  Xi <- draw(B)
  sup_null <- rep(0, B)
  T_obs <- 0
  cum_dM <- t(apply(dM, 1, cumsum))
  if (nt == 1L) cum_dM <- dM
  cum_dMw <- matrix(0, n, ncol(Iz))
  cum_RdL <- numeric(n)
  cum_REdL <- matrix(0, n, p)
  k0 <- 0L
  for (tk in tgrid) {
    ks <- (k0 + 1L):tk
    cum_dMw <- cum_dMw + dM[, ks, drop = FALSE] %*% what[ks, , drop = FALSE]
    cum_RdL <- cum_RdL + drop(R0[, ks, drop = FALSE] %*% dL[ks])
    cum_REdL <- cum_REdL + R0[, ks, drop = FALSE] %*% EdL[ks, , drop = FALSE]
    k0 <- tk
    Mt <- cum_dM[, tk]
    H <- crossprod(Iz, Xs * cum_RdL - cum_REdL)
    Psi <- Iz * Mt - cum_dMw - psiI %*% t(H)
    sc <- scale_of(Psi)
    T_obs <- max(T_obs, max(abs(drop(crossprod(Iz, Mt)) * sc)))
    sup_null <- pmax(sup_null, apply(abs(crossprod(Psi, Xi) * sc), 2, max))
  }
  tab <- data.frame(
    term = "GLOBAL", statistic = T_obs, p.value = pval(sup_null, T_obs),
    stringsAsFactors = FALSE
  )
  structure(
    list(
      type = type, table = tab, sup_null = matrix(sup_null, ncol = 1L),
      B = B, multiplier = multiplier, n_subjects = n,
      standardize = standardize, grid = c(times = length(tgrid), z = length(zrows))
    ),
    class = "wc_cox_check"
  )
}

#' @export
print.wc_cox_check <- function(x, digits = max(3L, getOption("digits") - 3L),
                               ...) {
  lab <- switch(x$type,
    functional_form = "functional form (partial-mean process)",
    link = "link function",
    global = "global (time x covariate)"
  )
  cat("Averaged-residual check of the WC-weighted marginal gap-time Cox model:",
      lab, "\n")
  cat(sprintf(
    "%s supremum test, %s subject multipliers, B = %d, subjects = %d\n\n",
    if (isTRUE(x$standardize)) "Standardized" else "Unstandardized",
    x$multiplier, x$B, x$n_subjects
  ))
  print(.fmt_p_cols(x$table, digits), digits = digits, row.names = FALSE)
  invisible(x)
}

#' @exportS3Method broom::tidy
tidy.wc_cox_check <- function(x, ...) {
  x$table
}

#' Plot an averaged-residual model check
#'
#' Draws the observed cumulative residual process (black) against the
#' covariate or linear predictor, with simulated null processes (grey).
#'
#' @param x A `wc_cox_check` object of type `"functional_form"` or `"link"`.
#' @param which Process indices or names to plot. Defaults to all.
#' @param ... Further graphical arguments passed to [graphics::plot()].
#'
#' @return `x`, invisibly.
#' @export
plot.wc_cox_check <- function(x, which = NULL, ...) {
  if (x$type == "global") {
    stop("No plot for the global check; see the functional-form or link checks")
  }
  labs <- names(x$processes)
  if (is.null(which)) which <- seq_along(labs)
  if (is.character(which)) which <- match(which, labs)
  for (a in which) {
    pr <- x$processes[[a]]
    yl <- range(c(pr$paths, pr$observed), na.rm = TRUE)
    graphics::plot(
      pr$z, pr$observed,
      type = "n", ylim = yl, xlab = labs[a],
      ylab = if (isTRUE(x$standardize)) {
        "Standardized cumulative averaged residual"
      } else {
        "Cumulative averaged residual"
      },
      main = paste0(labs[a], ": sup p = ", signif(x$table$p.value[a], 3)),
      ...
    )
    for (b in seq_len(ncol(pr$paths))) {
      graphics::lines(pr$z, pr$paths[, b], type = "s", col = "grey75")
    }
    graphics::lines(pr$z, pr$observed, type = "s", lwd = 2)
    graphics::abline(h = 0, lty = 3)
  }
  invisible(x)
}
