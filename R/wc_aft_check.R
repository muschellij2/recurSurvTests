#' Averaged-residual model checks for the Wang-Chang-weighted AFT model
#'
#' Checks the functional form of covariates, the link function, or the model
#' as a whole for a [wc_aft()] fit. It uses the averaged residual that Huang,
#' Luo and Follmann (2011, Section 6) define for the accelerated failure time
#' model, cumulated over covariates and residual time as in Choi et al. (2024).
#'
#' @section Averaged residuals:
#' Under \eqn{\log T_{ij} = Z_i^\top\beta + \epsilon_{ij}}, the residual times
#' \eqn{r_{ij} = Y_{ij}\exp(-Z_i^\top\hat\beta)} share one distribution. With
#' the averaged processes
#' \eqn{N_i^*(t) = \sum_j w_{ij}\delta_{ij} I(r_{ij} \le t)} and
#' \eqn{R_i^*(t) = \sum_j w_{ij} I(r_{ij} \ge t)}, \eqn{w_{ij} = 1/m_i^*}, and
#' the weighted Nelson-Aalen estimate \eqn{\hat\Lambda_0} of the residual
#' cumulative hazard, the averaged residual is
#' \eqn{\hat M_i^*(t) = N_i^*(t) - \int_0^t R_i^*(u)\,d\hat\Lambda_0(u)}.
#'
#' @section Processes:
#' As in [wc_cox_check()], the checks are special cases of
#' \eqn{W^*(t, z) = \sum_i I(V_i \le z)\hat M_i^*(t)}:
#' - `"functional_form"`: \eqn{V_i = Z_{ik}} at \eqn{t = \infty}, one test
#'   per covariate;
#' - `"link"`: \eqn{V_i = Z_i^\top\hat\beta} at \eqn{t = \infty};
#' - `"global"` (omnibus): \eqn{I(Z_i \le z)} componentwise, over residual
#'   time \eqn{t} and the observed covariate vectors \eqn{z}.
#' Several types can be requested at once; they share the resampling.
#'
#' @section Null distribution:
#' The Gehan estimating function is not differentiable, and the influence of
#' \eqn{\hat\beta} on \eqn{W^*} involves the error density. Following the
#' resampling idea of Jin, Ying and Wei (2001) and the perturbed processes of
#' Choi et al. (2024, Theorem 2), each replicate draws i.i.d. Exp(1) subject
#' weights \eqn{\phi_i}, refits \eqn{\beta}, \eqn{\Lambda_0} and the residuals
#' with gap weights \eqn{\phi_i/m_i^*}, and recomputes \eqn{W^*}. The
#' replicate minus the observed process approximates the null fluctuation of
#' \eqn{W^*}. This avoids kernel density estimates, at the cost of one refit
#' per replicate. The covariate index of the link check is held at
#' \eqn{\hat\beta}.
#'
#' The statistic is \eqn{\sup|W^*|}, and p-values are
#' \eqn{(1 + \#\{T^*_b \ge T\})/(B + 1)}. With `standardize = TRUE`, each
#' point is divided by the resampling standard deviation of \eqn{W^*} there,
#' as in the standardized tests of Choi et al. (2024). The standardized
#' global check is very conservative: in simulations its null rejection rate
#' was below 1% at the 5% level, as Choi et al. also found for their
#' standardized omnibus test. Resampled paths that are non-zero at only a few
#' grid points get large standardized values there. The standardized
#' functional-form check does not have this problem. See
#' `data-raw/wc-aft-check/`.
#'
#' @section Assumptions:
#' - Covariates must be subject-level.
#' - Gap times are assumed exchangeable within a subject. Huang, Luo and
#'   Follmann suggest comparing with the same check on first gaps only, which
#'   is the check of Choi et al. (2024).
#' - The time axis of the global check is residual time
#'   \eqn{Y\exp(-Z^\top\hat\beta)}, not gap time.
#'
#' @param fit A [wc_aft()] object.
#' @param type One or more of `"functional_form"` (default), `"link"` and
#'   `"global"`.
#' @param covariate For `"functional_form"`, covariate names or column
#'   indices to check. Defaults to all.
#' @param B Number of resampling replicates (refits).
#' @param seed Optional integer seed.
#' @param n_paths Number of resampled processes to keep for plotting.
#' @param standardize Logical; divide the processes pointwise by their
#'   resampling standard deviation before taking the supremum.
#' @param max_grid For `"global"`, the largest number of residual-time and
#'   covariate grid points.
#'
#' @return An object of class `c("wc_aft_check", "wc_cox_check")`, with
#'   `table` (type, term, statistic, p.value), `processes` (for the
#'   functional-form and link checks), `sup_null`, `B` and `n_subjects`.
#'   Methods: `print()`, `plot()` and `broom::tidy()`.
#'
#' @references
#' Huang CY, Luo X, Follmann DA (2011). A model checking method for the
#' proportional hazards model with recurrent gap time data. *Biostatistics*,
#' 12, 535-547. \doi{10.1093/biostatistics/kxq071}.
#'
#' Choi D, Bae W, Yan J, Kang S (2024). A general model-checking procedure for
#' semiparametric accelerated failure time models. *Statistics and
#' Computing*, 34, 117. \doi{10.1007/s11222-024-10431-7}.
#'
#' Jin Z, Ying Z, Wei LJ (2001). A simple resampling method by perturbing the
#' minimand. *Biometrika*, 88, 381-390. \doi{10.1093/biomet/88.2.381}.
#'
#' Lin DY, Wei LJ, Ying Z (1993). Checking the Cox model with cumulative sums
#' of martingale-based residuals. *Biometrika*, 80, 557-572.
#' \doi{10.1093/biomet/80.3.557}.
#'
#' @seealso [wc_aft()], [wc_cox_check()].
#'
#' @examples
#' set.seed(1)
#' dat <- do.call(rbind, lapply(1:40, function(i) {
#'   z <- runif(1, 0, 2)
#'   ev <- cumsum(exp(0.5 * z + rnorm(20, sd = 0.7)))
#'   ev <- ev[ev < 8]
#'   g <- diff(c(0, ev, 8))
#'   data.frame(id = i, gap = g, status = c(rep(1, length(ev)), 0), z = z)
#' }))
#' fit <- wc_aft(~ z, dat, se = "none")
#' chk <- wc_aft_check(fit, type = c("functional_form", "global"), B = 100,
#'                     seed = 1)
#' chk
#' plot(chk)
#'
#' @export
wc_aft_check <- function(fit, type = "functional_form", covariate = NULL,
                         B = 500, seed = NULL, n_paths = 20,
                         standardize = FALSE, max_grid = 50) {
  if (!inherits(fit, "wc_aft")) stop("fit must be a wc_aft object")
  type <- unique(match.arg(type, c("functional_form", "link", "global"),
                           several.ok = TRUE))
  B <- as.integer(B)
  if (B < 2L) stop("B must be at least 2")
  core <- .wc_aft_check_core(fit, type, covariate, B, seed, max_grid)
  .wc_aft_check_summarise(core, standardize, n_paths)
}

#' Observed and resampled averaged-residual processes for a wc_aft fit
#'
#' @return A list with `obs` (named list of observed process vectors),
#'   `paths` (matching list of point x B matrices of replicate minus
#'   observed), `z` (grid values for plotting), `kind`, `label`, and
#'   metadata.
#' @keywords internal
#' @noRd
.wc_aft_check_core <- function(fit, type, covariate = NULL, B = 500,
                               seed = NULL, max_grid = 50) {
  ud <- fit$used_data
  X <- fit$x
  term <- fit$term
  p <- ncol(X)
  logY <- log(ud$.wc_gap)
  gapY <- ud$.wc_gap
  delta <- ud$.wc_status
  w <- ud$.wc_w
  sf <- factor(ud$.wc_id, levels = unique(ud$.wc_id))
  sidx <- as.integer(sf)
  n <- nlevels(sf)
  first <- !duplicated(sidx)
  Xs <- X[first, , drop = FALSE][order(sidx[first]), , drop = FALSE]
  beta_hat <- fit$coefficients

  ## Index sets for the processes, fixed across replicates
  specs <- list()
  if ("functional_form" %in% type) {
    idx <- if (is.null(covariate)) {
      seq_len(p)
    } else if (is.character(covariate)) {
      m <- match(covariate, term)
      if (anyNA(m)) stop("Unknown covariate: ", covariate[is.na(m)][1])
      m
    } else {
      as.integer(covariate)
    }
    for (a in idx) {
      specs[[length(specs) + 1L]] <- list(
        kind = "functional_form", label = term[a], V = Xs[, a]
      )
    }
  }
  if ("link" %in% type) {
    specs[[length(specs) + 1L]] <- list(
      kind = "link", label = "linear predictor",
      V = drop(Xs %*% beta_hat)
    )
  }
  for (s in seq_along(specs)) {
    V <- specs[[s]]$V
    zg <- sort(unique(V))
    specs[[s]]$z <- zg
    specs[[s]]$Iz <- outer(V, zg, "<=") * 1 # n x nz
  }
  thin <- function(k, m) {
    if (k <= m) seq_len(k) else unique(round(seq(1, k, length.out = m)))
  }
  if ("global" %in% type) {
    zrows <- which(!duplicated(Xs))
    zrows <- zrows[thin(length(zrows), max_grid)]
    Izg <- matrix(1, n, length(zrows))
    for (a in seq_len(p)) Izg <- Izg * outer(Xs[, a], Xs[zrows, a], "<=")
    r0 <- gapY * exp(-drop(X %*% beta_hat))
    tev <- sort(unique(r0[delta == 1]))
    tgrid <- tev[thin(length(tev), max_grid)]
  }

  ## Residual processes for coefficient b and gap weights ww
  procs <- function(b, ww) {
    r <- gapY * exp(-drop(X %*% b))
    ev <- delta == 1
    ut <- sort(unique(r[ev]))
    dN <- as.numeric(rowsum(ww[ev], r[ev], reorder = TRUE))
    rs <- sort(r)
    ws_sorted <- ww[order(r)]
    below <- c(0, cumsum(ws_sorted))[findInterval(ut, rs, left.open = TRUE) + 1L]
    Ysum <- sum(ww) - below
    L <- cumsum(dN / Ysum)
    Lr <- c(0, L)[findInterval(r, ut) + 1L]
    Mi <- as.numeric(rowsum(ww * (delta - Lr), sidx, reorder = TRUE))
    out <- lapply(specs, function(s) drop(crossprod(s$Iz, Mi)))
    if ("global" %in% type) {
      Lt <- c(0, L)[findInterval(tgrid, ut) + 1L]
      ## Gap contributions at every grid time (N x nt), then subject sums
      Cg <- ww * (delta * outer(r, tgrid, "<=") -
                    pmin(matrix(Lr, length(r), length(tgrid)),
                         matrix(Lt, length(r), length(tgrid), byrow = TRUE)))
      Mt <- rowsum(Cg, sidx, reorder = TRUE)
      out[[length(out) + 1L]] <- as.vector(crossprod(Izg, Mt))
    }
    out
  }

  obs <- procs(beta_hat, w)
  if (!is.null(seed)) set.seed(seed)
  paths <- lapply(obs, function(o) matrix(NA_real_, length(o), B))
  boot_beta <- matrix(NA_real_, B, p, dimnames = list(NULL, term))
  bracket <- NULL
  for (b in seq_len(B)) {
    phi <- stats::rexp(n)
    ww <- w * phi[sidx]
    if (p == 1L && b == 21L) {
      sdb <- stats::sd(boot_beta[1:20, 1])
      if (is.finite(sdb) && sdb > 0) bracket <- 10 * sdb
    }
    bb <- .wc_gehan_fit(logY, X, delta, ww, start = beta_hat,
                        bracket = bracket)
    boot_beta[b, ] <- bb
    pb <- procs(bb, ww)
    for (k in seq_along(pb)) paths[[k]][, b] <- pb[[k]] - obs[[k]]
  }

  kind <- c(vapply(specs, `[[`, "", "kind"),
            if ("global" %in% type) "global")
  label <- c(vapply(specs, `[[`, "", "label"),
             if ("global" %in% type) "GLOBAL")
  z <- c(lapply(specs, `[[`, "z"), if ("global" %in% type) list(NULL))
  list(
    obs = obs, paths = paths, kind = kind, label = label, z = z,
    B = B, n_subjects = n, boot_beta = boot_beta,
    grid = if ("global" %in% type) {
      c(times = length(tgrid), z = ncol(Izg))
    }
  )
}

#' Supremum statistics and p-values from .wc_aft_check_core()
#' @keywords internal
#' @noRd
.wc_aft_check_summarise <- function(core, standardize = FALSE, n_paths = 20) {
  B <- core$B
  n_paths <- min(as.integer(n_paths), B)
  K <- length(core$obs)
  stat <- pv <- numeric(K)
  sup_null <- matrix(NA_real_, B, K, dimnames = list(NULL, core$label))
  processes <- list()
  for (k in seq_len(K)) {
    P <- core$paths[[k]]
    o <- core$obs[[k]]
    sc <- rep(1, length(o))
    if (standardize) {
      sdv <- sqrt(rowMeans(P^2))
      ok <- sdv > 1e-8 * max(sdv, 1e-300)
      sc <- ifelse(ok, 1 / sdv, 0)
    }
    stat[k] <- max(abs(o * sc))
    sup_null[, k] <- apply(abs(P * sc), 2, max)
    pv[k] <- (1 + sum(sup_null[, k] >= stat[k])) / (B + 1)
    if (core$kind[k] != "global") {
      processes[[core$label[k]]] <- list(
        z = core$z[[k]], observed = o * sc,
        paths = (P * sc)[, seq_len(n_paths), drop = FALSE]
      )
    }
  }
  tab <- data.frame(
    type = core$kind, term = core$label, statistic = stat, p.value = pv,
    stringsAsFactors = FALSE
  )
  structure(
    list(
      type = if (length(unique(core$kind)) == 1L) core$kind[1] else "several",
      table = tab, processes = processes, sup_null = sup_null, B = B,
      multiplier = "Exp(1) subject-weight refits",
      n_subjects = core$n_subjects, standardize = standardize,
      grid = core$grid
    ),
    class = c("wc_aft_check", "wc_cox_check")
  )
}

#' @export
print.wc_aft_check <- function(x, digits = max(3L, getOption("digits") - 3L),
                               ...) {
  cat("Averaged-residual check of the WC-weighted marginal gap-time AFT model\n")
  cat(sprintf(
    "%s supremum test, %s\nB = %d, subjects = %d\n\n",
    if (isTRUE(x$standardize)) "Standardized" else "Unstandardized",
    x$multiplier, x$B, x$n_subjects
  ))
  print(.fmt_p_cols(x$table, digits), digits = digits, row.names = FALSE)
  invisible(x)
}
