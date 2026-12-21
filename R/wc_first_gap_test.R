## Test of equal all-gap and first-gap regression coefficients.
##
## Estimand reminder (AGENTS.md, docs/chat-context.md): both fits target the
## Wang-Chang-type marginal recurrent gap-time distribution. The all-gap fit
## weights each used gap 1/m*; the first-gap fit uses each subject's first gap
## with weight 1. When a subject's gaps are exchangeable, the two target the
## same distribution, so the same coefficients.

#' Test whether all-gap and first-gap coefficients agree
#'
#' Fits the same Wang-Chang-weighted regression model twice, to all used gaps
#' (each weighted \eqn{1/m_i^*}) and to each subject's first gap only
#' (`gaps = "first"`), and tests whether the two coefficient vectors are
#' equal. The covariance of the difference comes from refitting both models
#' on the same perturbed subject sets, so the dependence between the two fits
#' is kept.
#'
#' @section Null hypothesis:
#' If each subject's gaps are exchangeable (for example i.i.d. given a
#' subject frailty), the 1/m*-weighted used gaps and the first gaps have the
#' same marginal distribution given the covariates, even when the number of
#' gaps depends on the covariates. Both fits then estimate the same
#' coefficients, including the same working-model projection when the model
#' is misspecified. Huang, Luo and Follmann (2011) compared the two fits
#' informally to detect non-exchangeable gaps. A difference points to gaps
#' whose distribution changes with episode number (a trend, a distinct first
#' gap) together with gap counts that depend on the covariates; the 1/m*
#' weighting is then not a contrast of a single gap distribution. A
#' non-significant result does not establish exchangeability: a trend that
#' does not interact with the covariates leaves both coefficients the same.
#'
#' @section Variance:
#' Let \eqn{D = \hat\beta_{all} - \hat\beta_{first}} with \eqn{p} components.
#' - `variance = "jackknife"` (default) refits both models with each subject
#'   left out once. The covariance of \eqn{D} is \eqn{(n-1)/n} times the sum
#'   of squared deviations of the \eqn{n} delete-one differences, and
#'   \eqn{W = D^\top V^{-1} D} is referred to \eqn{p(n-1)/(n-p)} times an
#'   \eqn{F(p, n-p)} variable (\eqn{t_{n-1}^2} for one coefficient).
#' - `variance = "multiplier"` refits both models with the same i.i.d.
#'   Exp(1) subject weights multiplied into the gap weights (Jin, Ying and
#'   Wei 2001), `B` times, and refers \eqn{W} to a chi-square with \eqn{p}
#'   degrees of freedom.
#'
#' Refits reuse the used-gap data and weights of the full fits; leaving a
#' subject out does not change any other subject's \eqn{1/m^*} weight.
#'
#' @section Calibration:
#' In 2,000 null data sets per cell (exchangeable gaps, gap counts that grow
#' with the covariate, 50-200 subjects, with and without frailty;
#' `data-raw/wc-first-gap-test/`), the default jackknife rejected 3.7-5.5% at
#' the 5% level for the AFT model and 2.4-4.4% for the Cox model. The
#' multiplier bootstrap with its chi-square reference rejected 5.2-6.9% (AFT)
#' and 6.2-8.2% (Cox). Power against an episode trend was higher for the AFT
#' model, especially with frailty. Use the jackknife; prefer `model = "aft"`
#' to detect non-exchangeable gaps.
#'
#' @inheritParams wc_coxph
#' @param model `"coxph"` for [wc_coxph()] or `"aft"` for [wc_aft()].
#' @param variance `"jackknife"` (default) or `"multiplier"`.
#' @param B Number of multiplier refits (ignored by the jackknife).
#' @param seed Optional integer seed for the multiplier weights.
#' @param ... Passed to [wc_coxph()] (for example `ties`).
#' @return An object of class `wc_first_gap_test`, a list with
#'   `coefficients` (a matrix with columns `all`, `first` and `difference`),
#'   `var` (covariance of the difference), `statistic` (the Wald statistic
#'   \eqn{W}), `df`, `df2` (jackknife only), `p.value`, `p.value.chisq`,
#'   `variance`, `model`, `n_subjects`, `replicates` (the refit differences),
#'   and the two fits `fit_all` and `fit_first`.
#' @references
#' Huang CY, Luo X, Follmann DA (2011). A model checking method for the
#' proportional hazards model with recurrent gap time data. *Biostatistics*,
#' 12, 535-547. \doi{10.1093/biostatistics/kxq071}.
#' Jin Z, Ying Z, Wei LJ (2001). A simple resampling method by perturbing the
#' minimand. *Biometrika*, 88, 381-390. \doi{10.1093/biomet/88.2.381}.
#' Huang Y, Chen YQ (2003). Marginal regression of gaps between recurrent
#' events. *Lifetime Data Analysis*, 9, 293-303.
#' \doi{10.1023/A:1025892922453}.
#' @seealso [wc_coxph()], [wc_aft()], [wc_cox_check()], [wc_aft_check()].
#' @examples
#' set.seed(1)
#' dat <- do.call(rbind, lapply(1:60, function(i) {
#'   z <- rnorm(1)
#'   ev <- cumsum(exp(0.5 * z + rnorm(20, sd = 0.7)))
#'   ev <- ev[ev < 6]
#'   g <- diff(c(0, ev, 6))
#'   data.frame(id = i, gap = g, status = c(rep(1, length(ev)), 0), z = z)
#' }))
#' wc_first_gap_test(~ z, dat)
#' wc_first_gap_test(~ z, dat, model = "aft")
#' @export
wc_first_gap_test <- function(formula, data, id = "id", gap = "gap",
                              status = "status", episode = NULL,
                              model = c("coxph", "aft"),
                              variance = c("jackknife", "multiplier"),
                              B = 200, seed = NULL, ...) {
  model <- match.arg(model)
  variance <- match.arg(variance)

  if (model == "coxph") {
    fit_all <- wc_coxph(formula, data, id = id, gap = gap, status = status,
                        episode = episode, gaps = "all", ...)
    fit_first <- suppressWarnings(
      wc_coxph(formula, data, id = id, gap = gap, status = status,
               episode = episode, gaps = "first", ...)
    )
  } else {
    if (length(list(...))) {
      stop("Arguments in ... are passed to wc_coxph() only")
    }
    fit_all <- wc_aft(formula, data, id = id, gap = gap, status = status,
                      episode = episode, gaps = "all", se = "none")
    fit_first <- wc_aft(formula, data, id = id, gap = gap, status = status,
                        episode = episode, gaps = "first", se = "none")
  }
  b_all <- fit_all$coefficients
  b_first <- fit_first$coefficients
  term <- names(b_all)
  p <- length(b_all)
  D <- b_all - b_first

  refit_all <- .wc_refitter(fit_all, model)
  refit_first <- .wc_refitter(fit_first, model)
  ids_all <- fit_all$used_data$.wc_id
  ids_first <- fit_first$used_data$.wc_id
  subjects <- unique(ids_first)
  n <- length(subjects)
  if (!setequal(subjects, unique(ids_all))) {
    stop("The all-gap and first-gap fits use different subjects")
  }

  if (variance == "jackknife") {
    reps <- matrix(NA_real_, n, p, dimnames = list(NULL, term))
    for (i in seq_len(n)) {
      ka <- ids_all != subjects[i]
      kf <- ids_first != subjects[i]
      reps[i, ] <- refit_all(ka, 1) - refit_first(kf, 1)
    }
    if (anyNA(reps)) {
      stop("A delete-one-subject refit failed; try variance = \"multiplier\"")
    }
    ctr <- sweep(reps, 2, colMeans(reps), "-")
    V <- (n - 1) / n * crossprod(ctr)
  } else {
    B <- as.integer(B)
    if (B < 20L) stop("B must be at least 20")
    if (!is.null(seed)) set.seed(seed)
    fa <- match(ids_all, subjects)
    ff <- match(ids_first, subjects)
    reps <- matrix(NA_real_, B, p, dimnames = list(NULL, term))
    for (b in seq_len(B)) {
      phi <- stats::rexp(n)
      reps[b, ] <- refit_all(TRUE, phi[fa]) - refit_first(TRUE, phi[ff])
    }
    ok <- stats::complete.cases(reps)
    if (sum(ok) < max(20L, p + 5L)) stop("Too few successful multiplier refits")
    reps <- reps[ok, , drop = FALSE]
    V <- stats::cov(reps)
  }
  dimnames(V) <- list(term, term)

  ev <- eigen(V, symmetric = TRUE)
  keep <- ev$values > max(ev$values) * 1e-10
  r <- sum(keep)
  W <- NA_real_
  pchi <- NA_real_
  pF <- NA_real_
  df2 <- NA_real_
  if (r > 0) {
    Vinv <- ev$vectors[, keep, drop = FALSE] %*%
      (t(ev$vectors[, keep, drop = FALSE]) / ev$values[keep])
    W <- drop(crossprod(D, Vinv %*% D))
    pchi <- stats::pchisq(W, r, lower.tail = FALSE)
    if (variance == "jackknife" && n - r > 0) {
      df2 <- n - r
      pF <- stats::pf(W * df2 / (r * (n - 1)), r, df2, lower.tail = FALSE)
    }
  }

  structure(
    list(
      call = match.call(), formula = formula, model = model,
      variance = variance,
      coefficients = cbind(all = b_all, first = b_first, difference = D),
      var = V, statistic = W, df = r, df2 = df2,
      p.value = if (variance == "jackknife") pF else pchi,
      p.value.chisq = pchi,
      n_subjects = n, B = if (variance == "multiplier") nrow(reps) else NA_integer_,
      replicates = reps, fit_all = fit_all, fit_first = fit_first
    ),
    class = "wc_first_gap_test"
  )
}

#' Refit a WC regression on a subset of its used gaps with extra weights
#'
#' @param fit A `wc_coxph` or `wc_aft` fit.
#' @param model `"coxph"` or `"aft"`.
#' @return A function `(keep, phi)` returning the coefficient vector for the
#'   used gaps selected by the logical `keep` (recycled), with gap weights
#'   multiplied by `phi` (recycled to the kept rows); `NA` on failure.
#' @keywords internal
#' @noRd
.wc_refitter <- function(fit, model) {
  ud <- fit$used_data
  beta <- fit$coefficients
  w0 <- ud$.wc_w
  if (model == "aft") {
    logY <- log(ud$.wc_gap)
    X <- fit$x
    delta <- ud$.wc_status
    return(function(keep, phi) {
      keep <- rep_len(keep, nrow(ud))
      w <- w0[keep] * rep_len(phi, sum(keep))
      out <- tryCatch(
        .wc_gehan_fit(logY[keep], X[keep, , drop = FALSE], delta[keep], w,
                      start = beta),
        error = function(e) rep(NA_real_, length(beta))
      )
      unname(out)
    })
  }
  X <- fit$x
  y <- survival::Surv(ud$.wc_gap, ud$.wc_status)
  ctrl <- survival::coxph.control(timefix = fit$timefix)
  method <- fit$ties
  function(keep, phi) {
    keep <- rep_len(keep, nrow(ud))
    w <- w0[keep] * rep_len(phi, sum(keep))
    out <- tryCatch({
      f <- survival::coxph.fit(
        X[keep, , drop = FALSE], y[keep], strata = NULL, offset = NULL,
        init = beta, control = ctrl, weights = w, method = method,
        rownames = NULL, resid = FALSE
      )
      f$coefficients
    }, error = function(e) rep(NA_real_, length(beta)))
    if (anyNA(out)) rep(NA_real_, length(beta)) else unname(out)
  }
}

#' @export
print.wc_first_gap_test <- function(x, digits = max(3L, getOption("digits") - 3L),
                                    ...) {
  cat("All-gap versus first-gap coefficients (",
      if (x$model == "coxph") "Cox, wc_coxph()" else "AFT, wc_aft()", ")\n",
      sep = "")
  cat("Variance: subject ", x$variance,
      if (x$variance == "multiplier") sprintf(" (B = %d)", x$B), "; subjects = ",
      x$n_subjects, "\n\n", sep = "")
  cf <- x$coefficients
  se <- sqrt(pmax(diag(x$var), 0))
  tab <- cbind(cf, se = se)
  print(round(tab, digits))
  ref <- if (x$variance == "jackknife") {
    sprintf("F(%d, %g)", x$df, x$df2)
  } else {
    sprintf("chi-square(%d)", x$df)
  }
  cat(sprintf("\nWald = %s, reference %s, p-value = %s\n",
              format(signif(x$statistic, digits)), ref,
              format.pval(x$p.value, digits = digits)))
  invisible(x)
}
