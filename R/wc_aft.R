## Wang-Chang-weighted (1/m*) rank-based accelerated failure time model for
## recurrent gap times, and the averaged-residual check of that model.
##
## Estimand reminder (see AGENTS.md and docs/chat-context.md): the model is for
## the Wang-Chang-type *marginal recurrent gap-time* distribution, with every
## subject carrying total weight one, as in wc_coxph().  It is not a calendar-
## time or frailty model.

#' Wang-Chang-weighted accelerated failure time model for recurrent gap times
#'
#' Fits the semiparametric accelerated failure time (AFT) model
#' \deqn{\log T_{ij} = Z_i^\top \beta + \epsilon_{ij}}
#' for the Wang-Chang-type marginal gap-time distribution, with the
#' \eqn{\epsilon_{ij}} sharing an unspecified common distribution. The
#' estimate solves the Gehan rank estimating equation, with each used gap
#' weighted \eqn{1/m_i^*} as in [wc_coxph()].
#'
#' @section Estimator:
#' Let \eqn{e_{ij}(\beta) = \log Y_{ij} - Z_i^\top\beta} be the residuals of
#' the used gaps and \eqn{w_{ij} = 1/m_i^*}. The estimate minimizes the
#' convex Gehan loss
#' \deqn{L(\beta) = \sum_{(i,j)} \sum_{(k,l)} w_{ij} w_{kl} \delta_{ij}
#'   \{e_{kl}(\beta) - e_{ij}(\beta)\}^+,}
#' whose subgradient is the weighted Gehan estimating function
#' \eqn{\sum w_{ij} w_{kl} \delta_{ij} (Z_i - Z_k) I(e_{kl} \ge e_{ij})}.
#' With one gap per subject this is the usual Gehan estimator (Jin et al.
#' 2003). The loss and its subgradient are computed in
#' \eqn{O(N \log N)} time for \eqn{N} used gaps. One covariate uses
#' [stats::optimize()]; several use BFGS followed by Nelder-Mead.
#'
#' The used-gap rule is the one in [wc_coxph()] and [wc_surv()]: the
#' terminal censored gap is dropped unless it is the subject's only gap. This
#' is the AFT model whose averaged residual Huang, Luo and Follmann (2011,
#' Section 6) define. Chang (2004) studies rank estimation of AFT models for
#' serial gap times.
#'
#' @section Variance:
#' Standard errors come from the subject-weighted bootstrap of Jin, Ying and
#' Wei (2001): each replicate draws i.i.d. Exp(1) subject weights, multiplies
#' them into the gap weights and refits. This needs no density estimate. Use
#' `se = "none"` to skip it.
#'
#' Positive \eqn{\beta} means longer gaps: \eqn{\exp(\beta_k)} is the
#' multiplicative effect on gap time (time ratio) of a unit increase in
#' \eqn{Z_k}. The model has no intercept; the location of the error
#' distribution is not identified by rank estimation.
#'
#' Covariates must be subject-level (constant across a subject's used gaps).
#'
#' @inheritParams wc_coxph
#' @param se `"bootstrap"` (default) or `"none"`.
#' @param B Number of bootstrap replicates for the standard errors.
#' @param seed Optional integer seed for the bootstrap weights.
#'
#' @return An object of class `wc_aft`, a list with:
#' - `coefficients`, `var`: the estimates and their bootstrap variance
#'   (`NULL` when `se = "none"`);
#' - `boot`: the bootstrap coefficient matrix;
#' - `used_data`: the used gaps, with weights;
#' - `x`: the gap-level model matrix (no intercept);
#' - counts of subjects, used gaps and events.
#'
#' Methods: `print()`, `coef()`, `vcov()` and `broom::tidy()`. Check the
#' model with [wc_aft_check()].
#'
#' @references
#' Huang CY, Luo X, Follmann DA (2011). A model checking method for the
#' proportional hazards model with recurrent gap time data. *Biostatistics*,
#' 12, 535-547. \doi{10.1093/biostatistics/kxq071}.
#'
#' Jin Z, Lin DY, Wei LJ, Ying Z (2003). Rank-based inference for the
#' accelerated failure time model. *Biometrika*, 90, 341-353.
#' \doi{10.1093/biomet/90.2.341}.
#'
#' Jin Z, Ying Z, Wei LJ (2001). A simple resampling method by perturbing the
#' minimand. *Biometrika*, 88, 381-390. \doi{10.1093/biomet/88.2.381}.
#'
#' Chang SH (2004). Estimating marginal effects in accelerated failure time
#' models for serial sojourn times among repeated events. *Lifetime Data
#' Analysis*, 10, 175-190.
#'
#' Huang Y, Chen YQ (2003). Marginal regression of gaps between recurrent
#' events. *Lifetime Data Analysis*, 9, 293-303.
#' \doi{10.1023/A:1025892922453}.
#'
#' @seealso [wc_aft_check()], [wc_coxph()], [wc_quantreg()].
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
#' fit <- wc_aft(~ z, dat, B = 100, seed = 1)
#' fit
#'
#' @export
wc_aft <- function(formula, data, id = "id", gap = "gap", status = "status",
                   episode = NULL, gaps = c("all", "first"),
                   se = c("bootstrap", "none"), B = 200, seed = NULL) {
  se <- match.arg(se)
  gaps <- match.arg(gaps)
  if (!inherits(formula, "formula") || length(formula) != 2L) {
    stop("formula must be a one-sided formula, for example ~ x")
  }
  vars <- all.vars(formula)
  miss <- setdiff(vars, names(data))
  if (length(miss)) {
    stop("Missing covariate columns: ", paste(miss, collapse = ", "))
  }
  d <- .validate_gap_data(data, id, gap, status, episode)
  recs <- .subject_records(d, id, gap, status)
  ud <- .wc_used_gap_data(d, recs, id, gap, status, gaps)
  if (length(vars) && anyNA(ud[, vars, drop = FALSE])) {
    stop("Missing covariate values among used gaps are not supported")
  }
  if (any(ud$.wc_gap <= 0)) stop("wc_aft() needs positive gap times")

  X <- stats::model.matrix(formula, ud)
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  if (ncol(X) == 0L) stop("wc_aft() needs at least one covariate")
  term <- colnames(X)
  sid <- ud$.wc_id
  varies <- vapply(seq_len(ncol(X)), function(a) {
    any(tapply(X[, a], sid, function(v) diff(range(v))) > 0)
  }, logical(1))
  if (any(varies)) {
    stop(
      "wc_aft() needs subject-level covariates; these vary across used ",
      "gaps: ", paste(term[varies], collapse = ", ")
    )
  }
  if (qr(X)$rank < ncol(X)) {
    stop("Some coefficients are not estimable (collinear covariates)")
  }

  logY <- log(ud$.wc_gap)
  delta <- ud$.wc_status
  w <- ud$.wc_w
  beta <- .wc_gehan_fit(logY, X, delta, w)
  names(beta) <- term

  boot <- NULL
  V <- NULL
  if (se == "bootstrap") {
    B <- as.integer(B)
    if (B < 2L) stop("B must be at least 2")
    if (!is.null(seed)) set.seed(seed)
    sf <- factor(sid, levels = unique(sid))
    n <- nlevels(sf)
    boot <- matrix(NA_real_, B, length(beta), dimnames = list(NULL, term))
    for (b in seq_len(B)) {
      phi <- stats::rexp(n)[as.integer(sf)]
      boot[b, ] <- .wc_gehan_fit(logY, X, delta, w * phi, start = beta)
    }
    V <- stats::cov(boot)
    dimnames(V) <- list(term, term)
  }

  structure(
    list(
      call = match.call(), formula = formula, coefficients = beta, var = V,
      boot = boot, used_data = ud, x = X, term = term,
      n_subjects = length(recs), n_gaps_used = nrow(ud),
      n_events = sum(delta), B = if (se == "bootstrap") B else 0L,
      gaps = gaps, id = id, gap = gap, status = status
    ),
    class = "wc_aft"
  )
}

#' Weighted Gehan loss and subgradient in O(N log N)
#'
#' @param beta Coefficients.
#' @param logY,X,delta,w Log gap times, model matrix, event indicators and
#'   gap weights.
#' @return A list with `loss` and `grad`.
#' @keywords internal
#' @noRd
.wc_gehan_lg <- function(beta, logY, X, delta, w) {
  e <- logY - drop(X %*% beta)
  o <- order(e, decreasing = TRUE)
  es <- e[o]
  ws <- w[o]
  Xs <- X[o, , drop = FALSE]
  ## Sums over gaps with strictly larger residuals: cumulative sums up to the
  ## position before each tie group (decreasing order)
  first <- match(es, es)
  prev <- first - 1L
  cw <- c(0, cumsum(ws))[prev + 1L]
  cwe <- c(0, cumsum(ws * es))[prev + 1L]
  cwX <- rbind(0, apply(ws * Xs, 2, cumsum))[prev + 1L, , drop = FALSE]
  ca <- (w * delta)[o]
  list(
    loss = sum(ca * (cwe - es * cw)),
    grad = colSums(ca * (Xs * cw - cwX))
  )
}

#' Minimize the weighted Gehan loss
#'
#' @inheritParams .wc_gehan_lg
#' @param start Optional starting value.
#' @param bracket Optional half-width of the initial search interval (one
#'   covariate), for example a few bootstrap standard errors.
#' @param tol Relative tolerance (one covariate), as a fraction of the
#'   interval half-width.
#' @return The coefficient vector.
#' @keywords internal
#' @noRd
.wc_gehan_fit <- function(logY, X, delta, w, start = NULL, bracket = NULL,
                          tol = 1e-9) {
  p <- ncol(X)
  if (is.null(start)) {
    ev <- delta == 1
    if (sum(ev) > p) {
      start <- tryCatch(
        unname(stats::lm.wfit(cbind(1, X[ev, , drop = FALSE]), logY[ev],
                              w[ev])$coefficients[-1]),
        error = function(e) rep(0, p)
      )
      start[!is.finite(start)] <- 0
    } else {
      start <- rep(0, p)
    }
  }
  fn <- function(b) .wc_gehan_lg(b, logY, X, delta, w)$loss
  if (p == 1L) {
    x1 <- X[, 1]
    cw_ev <- w * delta
    fn <- function(b) {
      ## One-covariate loss without matrix overhead (ties in residuals have
      ## zero contribution, so the strict/non-strict choice does not matter)
      e <- logY - b * x1
      o <- order(e, decreasing = TRUE)
      es <- e[o]
      ws <- w[o]
      cw <- cumsum(ws) - ws
      cwe <- cumsum(ws * es) - ws * es
      sum(cw_ev[o] * (cwe - es * cw))
    }
    sx <- stats::sd(x1)
    if (!is.finite(sx) || sx == 0) sx <- 1
    width <- if (!is.null(bracket)) bracket else 10 * max(stats::sd(logY), 1) / sx
    lo <- start - width
    hi <- start + width
    ## Widen until the minimum is interior (the loss is convex)
    for (k in 1:20) {
      opt <- stats::optimize(fn, c(lo, hi), tol = tol * width)
      edge <- min(opt$minimum - lo, hi - opt$minimum)
      if (edge > 1e-6 * width) break
      lo <- lo - width
      hi <- hi + width
      width <- 2 * width
    }
    return(opt$minimum)
  }
  gr <- function(b) .wc_gehan_lg(b, logY, X, delta, w)$grad
  o1 <- stats::optim(start, fn, gr, method = "BFGS",
                     control = list(maxit = 500, reltol = 1e-12))
  o2 <- stats::optim(o1$par, fn, method = "Nelder-Mead",
                     control = list(maxit = 2000, reltol = 1e-14))
  if (o2$value <= o1$value) o2$par else o1$par
}

#' @export
coef.wc_aft <- function(object, ...) object$coefficients

#' @export
vcov.wc_aft <- function(object, ...) object$var

.wc_aft_table <- function(x, conf.level = 0.95) {
  b <- x$coefficients
  if (is.null(x$var)) {
    return(data.frame(
      term = names(b), estimate = unname(b), time.ratio = exp(unname(b)),
      stringsAsFactors = FALSE
    ))
  }
  s <- sqrt(diag(x$var))
  z <- b / s
  q <- stats::qnorm(1 - (1 - conf.level) / 2)
  data.frame(
    term = names(b), estimate = unname(b), std.error = unname(s),
    statistic = unname(z), p.value = 2 * stats::pnorm(-abs(unname(z))),
    time.ratio = exp(unname(b)),
    conf.low = unname(b - q * s), conf.high = unname(b + q * s),
    stringsAsFactors = FALSE
  )
}

#' @export
print.wc_aft <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Wang-Chang-weighted (1/m*) Gehan AFT model for recurrent gap times\n")
  if (identical(x$gaps, "first")) cat("Fitted to first gaps only\n")
  cat(sprintf(
    "Subjects: %d, used gaps: %d, events: %d\n",
    x$n_subjects, x$n_gaps_used, x$n_events
  ))
  if (x$B > 0) {
    cat(sprintf("Standard errors: subject-weighted bootstrap, B = %d\n", x$B))
  }
  cat("Positive coefficients mean longer gaps (time ratio = exp(coef)).\n\n")
  print(.fmt_p_cols(.wc_aft_table(x), digits), digits = digits, row.names = FALSE)
  invisible(x)
}

#' @exportS3Method broom::tidy
tidy.wc_aft <- function(x, conf.int = FALSE, conf.level = 0.95, ...) {
  tab <- .wc_aft_table(x, conf.level)
  if (!conf.int) tab$conf.low <- tab$conf.high <- NULL
  tab
}
