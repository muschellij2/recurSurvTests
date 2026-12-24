#' Wang-Chang-weighted censored quantile regression for recurrent gap times
#'
#' Fits a censored quantile regression for recurrent gap times by applying the
#' Peng and Huang (2008) estimator to the Wang-Chang weighted risk set: each
#' subject contributes its used gaps (all completed gaps; a subject with no
#' completed gap contributes its single censored gap) with case weight `1/m*`,
#' where `m*` is that subject's number of used gaps. Every subject therefore
#' carries total weight one, as in [wc_surv()] and [wc_coxph()]. Standard errors
#' and confidence intervals come from a subject-level bootstrap.
#'
#' @param formula One-sided formula of subject-level covariates, for example
#'   `~ arm + age`. The response is built from `gap` and `status`.
#' @param data A data frame in long recurrent gap-time format.
#' @param taus Quantile levels at which to report coefficients.
#' @param id,gap,status,episode Column names as in [wc_surv()].
#' @param log_gap Logical; model `log(gap)` (the default, an accelerated
#'   failure time-type quantile model) instead of `gap`.
#' @param B Number of subject-bootstrap resamples; `0` skips inference.
#' @param conf.level Confidence level for the percentile intervals.
#' @param grid Grid of quantile levels for the Peng-Huang recursion; it must
#'   extend at least one point beyond `max(taus)` because [quantreg::crq()]
#'   reports the Peng-Huang solution only up to its second-to-last point. The default is
#'   `seq(0.01, max(taus), by = 0.01)` plus `max(taus)`, `max(taus) + 0.01`
#'   and `max(taus) + 0.02`.
#'   The same grid is used for the fit and for every bootstrap refit.
#' @param seed Optional random-number seed for the bootstrap.
#'
#' @return An object of class `"wc_quantreg"`: a list with `coefficients` (a
#'   `p x length(taus)` matrix), `std.error`, `conf.low`, `conf.high` (matrices
#'   of the same shape, `NULL` when `B = 0`), the bootstrap draws `boot` (an
#'   array `B x p x length(taus)`), the number of failed refits `B_failed`, the
#'   `crq` fit, `taus`, `n_subjects` and `n_gaps`.
#'
#' @details
#' **Model.** For subject-level covariates `x`, the model is
#' `Q_tau(log T | x) = x' beta(tau)` for the marginal gap-time distribution
#' that [wc_surv()] estimates, so `beta(tau)` compares quantiles of the
#' Wang-Chang curves of covariate groups. With an intercept-only formula the
#' fitted quantiles are those of the Wang-Chang weighted risk set. This is the
#' weighted risk-set (WRS) estimator of Luo, Huang and Wang (2013). Their
#' estimating equation (their Equations 3-4) is the Peng-Huang (2008) equation
#' with case weight `1/m*` on each used gap (the terminal censored gap is
#' dropped for subjects with at least one completed gap), and their Section 5
#' computes it with [quantreg::crq()] on that working data set with the weight
#' vector `1/m*`, as here. With `log_gap = TRUE` the model is their
#' `Q_tau(T | Z) = exp(Z' beta(tau))`. Like their bootstrap, ours resamples
#' whole subjects. Their assumptions are that gaps are i.i.d. given a subject
#' frailty and the covariates (a conditional renewal process) and that the
#' observation window is independent of the frailty and the gaps given the
#' covariates.
#'
#' **Why the weights.** Unweighted censored quantile regression on all gaps
#' gives subjects with many short gaps more influence, so under frailty it
#' estimates the gap-weighted (pooled) distribution rather than the
#' subject-level one. The `1/m*` weights remove that dependence on cluster
#' size.
#'
#' **Inference.** Whole subjects are resampled with replacement and the model
#' is refitted on each resample with the same quantile grid. The reported
#' standard error is the bootstrap standard deviation and the interval is the
#' percentile interval. Refits that fail or give non-finite coefficients at a
#' requested `tau` are dropped and counted in `B_failed`. Quantiles near the
#' upper end of the identifiable range (where the weighted Kaplan-Meier curve
#' stops) are estimated poorly; keep `taus` well below one minus the smallest
#' survival probability reached.
#'
#' Covariates that vary across a subject's used gaps are allowed but trigger a
#' warning: the coefficients then no longer compare Wang-Chang curves for
#' fixed covariate profiles.
#'
#' @references
#' Peng L, Huang Y (2008). Survival analysis with quantile regression models.
#' *Journal of the American Statistical Association*, 103(482), 637-649.
#' \doi{10.1198/016214508000000355}.
#'
#' Luo X, Huang CY (2011). Analysis of recurrent gap time data using the
#' weighted risk-set method and the modified within-cluster resampling method.
#' *Statistics in Medicine*, 30, 301-311. \doi{10.1002/sim.4074}.
#'
#' Luo X, Huang CY, Wang L (2013). Quantile regression for recurrent gap time
#' data. *Biometrics*, 69(2), 375-385. \doi{10.1111/biom.12010}.
#'
#' Koenker R (2008). Censored quantile regression redux. *Journal of
#' Statistical Software*, 27(6), 1-25. \doi{10.18637/jss.v027.i06}.
#'
#' @seealso [wc_coxph()], [wc_surv()], [recurrent_surv_quantile_ci()]
#'
#' @examples
#' if (requireNamespace("quantreg", quietly = TRUE)) {
#'   set.seed(1)
#'   sim <- do.call(rbind, lapply(1:40, function(i) {
#'     x <- i %% 2
#'     g <- rexp(30, rate = exp(-0.5 * x) * rlnorm(1, 0, 0.5))
#'     k <- sum(cumsum(g) < 8) + 1
#'     g <- g[seq_len(k)]
#'     g[k] <- 8 - sum(g[-k])
#'     data.frame(id = i, x = x, gap = g, status = c(rep(1, k - 1), 0))
#'   }))
#'   fit <- wc_quantreg(~ x, sim, taus = c(0.25, 0.5), B = 50, seed = 2)
#'   fit
#' }
#'
#' @export
wc_quantreg <- function(formula, data, taus = c(0.25, 0.5, 0.75), id = "id",
                        gap = "gap", status = "status", episode = NULL,
                        log_gap = TRUE, B = 200, conf.level = 0.95,
                        grid = NULL, seed = NULL) {
  if (!requireNamespace("quantreg", quietly = TRUE)) {
    stop("Package 'quantreg' is required for wc_quantreg()")
  }
  if (!inherits(formula, "formula") || length(formula) != 2L) {
    stop("formula must be one-sided (for example ~ x); the response is built ",
         "from the `gap` and `status` columns")
  }
  if (!is.numeric(taus) || !length(taus) || any(taus <= 0 | taus >= 1)) {
    stop("taus must be in (0, 1)")
  }
  taus <- sort(unique(taus))
  if (length(B) != 1 || is.na(B) || B < 0 || B != as.integer(B)) {
    stop("B must be a non-negative integer")
  }
  if (is.null(grid)) {
    # crq(method = "PengHuang") reports the solution only up to the
    # second-to-last grid point, so the grid runs past max(taus).
    grid <- sort(unique(round(c(seq(0.01, max(taus), by = 0.01), max(taus),
                                max(taus) + c(0.01, 0.02)), 12)))
  }
  grid <- sort(grid)
  if (length(grid) < 2 || max(taus) > grid[length(grid) - 1] + 1e-12) {
    stop("grid must extend at least one point beyond max(taus)")
  }

  vars <- all.vars(formula)
  miss <- setdiff(vars, names(data))
  if (length(miss)) {
    stop("Missing covariate columns: ", paste(miss, collapse = ", "))
  }
  d <- .validate_gap_data(data, id, gap, status, episode)

  ud0 <- .wcq_used(d, id, gap, status, log_gap)
  if (length(vars) && anyNA(ud0[, vars, drop = FALSE])) {
    stop("Missing covariate values among used gaps are not supported")
  }
  gap_level <- vars[vapply(vars, function(v) {
    any(tapply(ud0[[v]], ud0$.wc_id, function(z) length(unique(z))) > 1)
  }, logical(1))]
  if (length(gap_level)) {
    warning("Covariate(s) vary across a subject's used gaps: ",
            paste(gap_level, collapse = ", "), ". The coefficients then no ",
            "longer compare Wang-Chang curves for fixed covariate profiles.",
            call. = FALSE)
  }

  fml <- stats::as.formula(
    call("~", quote(survival::Surv(.wc_y, .wc_status)), formula[[2]]),
    env = environment(formula)
  )
  fit_one <- function(ud) {
    f <- quantreg::crq(fml, data = ud, weights = .wc_w, method = "PengHuang",
                       grid = grid)
    list(fit = f, coef = .wcq_coef(f$sol, taus))
  }
  main <- fit_one(ud0)
  cf <- main$coef
  colnames(cf) <- paste0("tau=", format(taus))
  if (anyNA(cf)) {
    warning("Some coefficients are not estimable at the requested taus ",
            "(often a tau beyond the identifiable range)", call. = FALSE)
  }

  se <- lo <- hi <- boot <- NULL
  B_failed <- 0L
  if (B > 0) {
    if (!is.null(seed)) set.seed(seed)
    boot <- array(NA_real_, dim = c(B, nrow(cf), ncol(cf)),
                  dimnames = list(NULL, rownames(cf), colnames(cf)))
    for (b in seq_len(B)) {
      db <- .cluster_bootstrap_df(d, id)
      res <- tryCatch(fit_one(.wcq_used(db, id, gap, status, log_gap))$coef,
                      error = function(e) NULL)
      if (is.null(res) || !identical(dim(res), dim(cf)) || any(!is.finite(res))) {
        B_failed <- B_failed + 1L
        next
      }
      boot[b, , ] <- res
    }
    ok <- stats::complete.cases(matrix(boot, nrow = B))
    if (sum(ok) < 2) stop("Fewer than two bootstrap refits succeeded")
    bt <- boot[ok, , , drop = FALSE]
    a <- (1 - conf.level) / 2
    se <- apply(bt, c(2, 3), stats::sd)
    lo <- apply(bt, c(2, 3), stats::quantile, probs = a, names = FALSE)
    hi <- apply(bt, c(2, 3), stats::quantile, probs = 1 - a, names = FALSE)
    if (B_failed > 0) {
      warning(B_failed, " of ", B, " bootstrap refits failed and were dropped",
              call. = FALSE)
    }
  }

  structure(
    list(
      call = match.call(), formula = formula, taus = taus,
      coefficients = cf, std.error = se, conf.low = lo, conf.high = hi,
      conf.level = conf.level, boot = boot, B = B, B_failed = B_failed,
      log_gap = log_gap, grid = grid, fit = main$fit,
      n_subjects = length(unique(ud0$.wc_id)), n_gaps = nrow(ud0)
    ),
    class = "wc_quantreg"
  )
}

#' Coefficients at `taus` from a Peng-Huang `crq` solution matrix
#'
#' Reads `sol` directly instead of calling `coef.crq()`. In quantreg 5.99.1
#' and 6.1, `coef.crq()` treats a tau equal to the first or last solved tau as
#' out of range, and for right-censored fits it pads out-of-range taus with
#' `NA` on the right while labelling columns in sorted order, so a tau below
#' the solved range shifts every later column one place left under the wrong
#' label. Here each requested tau is linearly interpolated between solved taus
#' (exact at solved taus); taus outside the solved range, and non-finite
#' solutions, give `NA`.
#' @keywords internal
#' @noRd
.wcq_coef <- function(sol, taus) {
  st <- sol[1, ]
  B <- sol[-c(1, nrow(sol)), , drop = FALSE]
  out <- vapply(taus, function(tt) {
    if (tt < min(st) - 1e-12 || tt > max(st) + 1e-12) {
      return(rep(NA_real_, nrow(B)))
    }
    k <- which(abs(st - tt) < 1e-10)
    if (length(k)) return(B[, k[1]])
    j <- findInterval(tt, st)
    w <- (tt - st[j]) / (st[j + 1] - st[j])
    (1 - w) * B[, j] + w * B[, j + 1]
  }, numeric(nrow(B)))
  out <- matrix(out, nrow = nrow(B))
  # A quantile that is not identified in some covariate group can give
  # non-finite solutions; report those as not estimable.
  out[!is.finite(out)] <- NA_real_
  rownames(out) <- rownames(B)
  out
}

#' Build the weighted used-gap data for wc_quantreg()
#' @keywords internal
#' @noRd
.wcq_used <- function(d, id, gap, status, log_gap) {
  recs <- .subject_records(d, id, gap, status)
  ud <- .wc_used_gap_data(d, recs, id, gap, status)
  if (log_gap) {
    if (any(ud$.wc_gap <= 0)) {
      stop("log_gap = TRUE needs positive used gaps; a subject with no ",
           "completed gap has a zero-length censored gap")
    }
    ud$.wc_y <- log(ud$.wc_gap)
  } else {
    ud$.wc_y <- ud$.wc_gap
  }
  ud
}

#' @export
coef.wc_quantreg <- function(object, ...) object$coefficients

#' @export
print.wc_quantreg <- function(x, digits = max(3L, getOption("digits") - 3L),
                              ...) {
  cat("Wang-Chang-weighted censored quantile regression (Peng-Huang, 1/m* ",
      "weights)\n", sep = "")
  cat("Response:", if (x$log_gap) "log(gap)" else "gap", "  Subjects:",
      x$n_subjects, "  Used gaps:", x$n_gaps, "\n")
  tab <- .fmt_p_cols(tidy.wc_quantreg(x), digits)
  print(tab, digits = digits, row.names = FALSE)
  if (!is.null(x$std.error)) {
    cat("Subject bootstrap: B =", x$B, if (x$B_failed) {
      paste0("(", x$B_failed, " failed)")
    }, "; percentile ", format(100 * x$conf.level), "% intervals\n", sep = " ")
  }
  invisible(x)
}

#' Tidy a `wc_quantreg` fit
#'
#' @param x A `wc_quantreg` object.
#' @param ... Unused.
#' @return A data frame with one row per term and quantile level: `term`,
#'   `tau`, `estimate`, `std.error`, `conf.low`, `conf.high`.
#' @exportS3Method broom::tidy
tidy.wc_quantreg <- function(x, ...) {
  cf <- x$coefficients
  g <- expand.grid(term = rownames(cf), k = seq_along(x$taus),
                   stringsAsFactors = FALSE)
  pick <- function(m) if (is.null(m)) NA_real_ else m[cbind(match(g$term, rownames(cf)), g$k)]
  data.frame(
    term = g$term, tau = x$taus[g$k],
    estimate = cf[cbind(match(g$term, rownames(cf)), g$k)],
    std.error = pick(x$std.error), conf.low = pick(x$conf.low),
    conf.high = pick(x$conf.high), stringsAsFactors = FALSE
  )
}
