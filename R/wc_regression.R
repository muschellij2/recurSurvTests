## Wang-Chang-weighted marginal Cox regression for recurrent gap times and
## proportional-hazards checks for that estimand.
##
## Estimand reminder (see AGENTS.md and docs/chat-context.md): the model below
## targets the Wang-Chang-type *marginal recurrent gap-time* hazard, in which
## every subject carries total weight one.  It is not a calendar-time mean
## function model (Andersen-Gill / Lin-Wei-Yang-Ying), not a conditional
## (frailty) model, and not a recurrent cumulative-incidence model.

utils::globalVariables(c(".wc_gap", ".wc_status", ".wc_w", ".wc_id"))

#' Wang-Chang-weighted marginal Cox model for recurrent gap times
#'
#' Fits a proportional-hazards model for the Wang-Chang-type marginal recurrent
#' gap-time distribution. Each subject's used gaps receive case weight
#' `1 / m*`, so every subject contributes total weight one. Inference uses the
#' subject-level (cluster) robust sandwich variance.
#'
#' @section Estimand:
#' Let \eqn{S_x(t)} be the marginal gap-time survival function for covariate
#' value \eqn{x}. It is the subject-population average, with equal subject
#' weights, of within-subject gap survival. This is the curve that
#' [wc_surv()] estimates without covariates. The model is
#' \deqn{\lambda_x(t) = \lambda_0(t)\exp(\beta^\top x), \qquad
#'   \lambda_x(t) = -\frac{d}{dt}\log S_x(t),}
#' so `exp(beta)` is the hazard ratio of the **Wang-Chang-type marginal gap
#' hazard**. It is not:
#' - a **conditional (frailty) hazard ratio**. Conditional proportional
#'   hazards given a gamma or log-normal frailty does *not* imply marginal
#'   proportional hazards. Positive-stable frailty is the classical exception:
#'   there the marginal hazard ratio is the conditional one raised to the
#'   power \eqn{\alpha}.
#' - a **calendar-time effect**. Andersen-Gill, Prentice-Williams-Peterson,
#'   Wei-Lin-Weissfeld and Lin-Wei-Yang-Ying models target calendar-time
#'   intensities, mean functions or order-specific hazards. They are useful
#'   complements, but their hazard ratios estimate different quantities. They
#'   do not validate, or get validated by, this model.
#' - the **unweighted gap-level marginal model**
#'   `coxph(Surv(gap, status) ~ x + cluster(id))`. That model gives each
#'   subject weight proportional to its number of gaps. It also includes the
#'   terminal censored gap, which is length-biased when gaps are serially
#'   associated. When the gap count is informative (for example through a
#'   frailty), it estimates a different hazard ratio.
#'
#' @section Used gaps and weights:
#' The used-gap rule is the one in [wc_surv()] and [wc_logrank()]. A subject
#' with \eqn{m \ge 2} observed gaps contributes its first \eqn{m^* = m-1}
#' completed gaps, and the terminal censored gap is dropped. A subject with a
#' single (censored) gap contributes that gap, with \eqn{m^* = 1}. Each used
#' gap has case weight \eqn{1/m^*}. This is the estimator of Huang and Chen
#' (2003): their estimating function (their Equation 1) averages over a
#' subject's \eqn{S_i = \max(M_i - 1, 1)} used gaps and then over subjects,
#' which is exactly these weights, and their baseline-hazard estimator reduces
#' to the Wang-Chang estimator without covariates. Luo and Huang (2011) give the
#' same estimator in weighted risk-set form, and Darlington and Dixon (2013)
#' call the same weighting "event-weighted analysis". The subject-level robust variance
#' corresponds to Huang and Chen's model-free variance. With weights that are
#' not frequency weights, the model-based (`naive`) variance is invalid. Only
#' the robust variance is reported.
#'
#' @section Relation to `wc_logrank()`:
#' Take a single binary subject-level covariate, Breslow ties and
#' `timefix = FALSE`. Then the weighted Cox score at `beta = 0` is exactly
#' `n * G`, where `G` is the [wc_logrank()] statistic with `rho = 0`; the sign
#' depends on which group is coded 1. The subject-aggregated score residuals
#' equal the [wc_logrank()] `psi` contributions. The robust score test of
#' `coxph` (`robust_score_test`) therefore equals the `wc_logrank()` chi-square
#' exactly. The only differences arise from:
#' - tie handling: `timefix = TRUE`, the `survival` default, merges
#'   floating-point near-ties, while [wc_logrank()] uses exact equality;
#' - Efron ties;
#' - `tau` truncation, which `wc_logrank()` supports and this function does
#'   not.
#' The robust **Wald** test at `beta_hat` is a different, asymptotically
#' equivalent statistic.
#'
#' @section Covariates:
#' Covariates may be subject-level, or gap-level but constant within a gap.
#' A covariate that varies across a subject's used gaps triggers a warning.
#' The 1/m* weighting then defines a marginal hazard ratio averaged over the
#' subject's own covariate path. That is no longer a contrast of two
#' Wang-Chang curves for fixed covariate profiles. Covariates that vary
#' within a gap (counting-process `(start, stop]` data) are not supported.
#'
#' @param formula One-sided formula giving the covariates, for example
#'   `~ arm + age`. The survival response is built from `gap` and `status`.
#'   Specials such as `strata()`, `cluster()`, `frailty()` and `tt()` are not
#'   allowed.
#' @param data A data frame in long recurrent gap-time format, with one row
#'   per gap and the terminal censored gap last within subject.
#' @param id,gap,status Character column names for the subject identifier,
#'   gap duration and event indicator.
#' @param episode Optional character name of an episode-order column.
#' @param gaps `"all"` (default) fits the WC-weighted model to every used
#'   gap with weights \eqn{1/m_i^*}. `"first"` fits the same model to each
#'   subject's first gap only (one unweighted gap per subject, censored if the
#'   subject had no event). The first-gap fit needs no exchangeability across
#'   episodes; Huang, Luo and Follmann (2011) suggest comparing the two fits,
#'   and the model checks applied to either fit.
#' @param ties Tie handling passed to [survival::coxph()]: `"breslow"`
#'   (default, needed for the exact [wc_logrank()] correspondence) or
#'   `"efron"`.
#' @param timefix Logical, passed to [survival::coxph.control()]. Default
#'   `FALSE` treats gap times as tied only when exactly equal, as the rest of
#'   the package does.
#' @param ... Further arguments passed to [survival::coxph()], for example
#'   `init`.
#'
#' @return An object of class `wc_coxph`, a list with:
#' - `coefficients`, `var`: the estimates and the robust (subject-cluster)
#'   variance;
#' - `naive_var`: the model-based variance, which is not valid here;
#' - `robust_score_test`, `robust_wald_test`;
#' - `fit`: the underlying [survival::coxph()] object;
#' - `used_data`: the used gaps, with weights;
#' - `x`: the model matrix;
#' - counts of subjects, used gaps and events;
#' - `gap_level_covariates`: the names of any covariates that vary within
#'   subject.
#'
#' Methods: `print()`, `summary()`, `coef()`, `vcov()` and `broom::tidy()`.
#' Check proportional hazards with [wc_ph_test()].
#'
#' @references
#' Huang Y, Chen YQ (2003). Marginal regression of gaps between recurrent
#' events. *Lifetime Data Analysis*, 9, 293-303.
#' \doi{10.1023/A:1025892922453}.
#'
#' Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent survival
#' function. *Journal of the American Statistical Association*, 94, 146-153.
#' \doi{10.1080/01621459.1999.10473831}.
#'
#' Darlington GA, Dixon SN (2013). Event-weighted proportional hazards
#' modelling for recurrent gap time data. *Statistics in Medicine*, 32,
#' 124-130. \doi{10.1002/sim.5522}.
#'
#' Luo X, Huang CY (2011). Analysis of recurrent gap time data using the
#' weighted risk-set method and the modified within-cluster resampling method.
#' *Statistics in Medicine*, 30, 301-311. \doi{10.1002/sim.4074}.
#'
#' Lin DY, Wei LJ (1989). The robust inference for the Cox proportional
#' hazards model. *Journal of the American Statistical Association*, 84,
#' 1074-1078. \doi{10.1080/01621459.1989.10478874}.
#'
#' Hougaard P (1986). Survival models for heterogeneous populations derived
#' from stable distributions. *Biometrika*, 73, 387-396.
#' \doi{10.1093/biomet/73.2.387}.
#'
#' @seealso [wc_ph_test()], [wc_cox_check()], [wc_logrank()], [wc_surv()].
#'
#' @examples
#' set.seed(1)
#' dat <- do.call(rbind, lapply(1:30, function(i) {
#'   x <- i %% 2
#'   ev <- cumsum(rexp(20, rate = exp(0.5 * x)))
#'   ev <- ev[ev < 4]
#'   g <- diff(c(0, ev, 4))
#'   data.frame(id = i, gap = g, status = c(rep(1, length(ev)), 0), x = x)
#' }))
#' fit <- wc_coxph(~ x, dat)
#' fit
#' summary(fit)
#'
#' @export
wc_coxph <- function(formula, data, id = "id", gap = "gap", status = "status",
                     episode = NULL, gaps = c("all", "first"),
                     ties = "breslow", timefix = FALSE, ...) {
  ties <- match.arg(ties, c("breslow", "efron"))
  gaps <- match.arg(gaps)
  if (!inherits(formula, "formula")) {
    stop("formula must be a one-sided formula, for example ~ x")
  }
  if (length(formula) != 2L) {
    stop(
      "formula must be one-sided (for example ~ x); the response is built ",
      "from the `gap` and `status` columns"
    )
  }
  rhs_txt <- paste(deparse(formula[[2]]), collapse = " ")
  if (grepl("\\b(strata|cluster|frailty|tt|ridge|pspline)\\s*\\(", rhs_txt)) {
    stop("Specials (strata, cluster, frailty, tt, ...) are not supported")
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

  gap_level <- character(0)
  for (v in vars) {
    nv <- tapply(ud[[v]], ud$.wc_id, function(z) length(unique(z)))
    if (any(nv > 1)) gap_level <- c(gap_level, v)
  }
  if (length(gap_level)) {
    warning(
      "Covariate(s) vary across a subject's used gaps: ",
      paste(gap_level, collapse = ", "), ". With gap-level covariates the ",
      "1/m* weighting defines a hazard ratio averaged over each subject's ",
      "own covariate path; it is no longer a contrast of Wang-Chang curves ",
      "for fixed covariate profiles. Interpret with care.",
      call. = FALSE
    )
  }

  fml <- stats::as.formula(
    call("~", quote(survival::Surv(.wc_gap, .wc_status)), formula[[2]]),
    env = environment(formula)
  )
  fit <- survival::coxph(
    fml,
    data = ud, weights = .wc_w, cluster = .wc_id, ties = ties,
    robust = TRUE, x = TRUE,
    control = survival::coxph.control(timefix = timefix), ...
  )

  beta <- stats::coef(fit)
  if (anyNA(beta)) {
    stop("Some coefficients are not estimable (collinear covariates)")
  }
  V <- fit$var
  dimnames(V) <- list(names(beta), names(beta))
  p <- length(beta)

  wald <- drop(crossprod(beta, solve(V, beta)))
  rscore <- if (!is.null(fit$rscore)) unname(fit$rscore) else NA_real_

  structure(
    list(
      call = match.call(),
      formula = formula,
      coefficients = beta,
      var = V,
      naive_var = fit$naive.var,
      robust_score_test = c(
        statistic = rscore, df = p,
        p.value = stats::pchisq(rscore, p, lower.tail = FALSE)
      ),
      robust_wald_test = c(
        statistic = wald, df = p,
        p.value = stats::pchisq(wald, p, lower.tail = FALSE)
      ),
      fit = fit,
      used_data = ud,
      x = fit$x,
      ties = ties,
      timefix = timefix,
      n_subjects = length(recs),
      n_gaps_used = nrow(ud),
      n_events = sum(ud$.wc_status),
      gap_level_covariates = gap_level,
      gaps = gaps,
      id = id, gap = gap, status = status
    ),
    class = "wc_coxph"
  )
}

#' Build the Wang-Chang used-gap data with 1/m* weights
#'
#' @param d Validated data from `.validate_gap_data()`.
#' @param recs Subject records from `.subject_records()` built on `d`.
#' @param id,gap,status Column names.
#' @param gaps `"all"` (the used gaps, weights 1/m*) or `"first"` (each
#'   subject's first gap only, weight 1).
#' @return `d` restricted to used gaps, with columns `.wc_id`, `.wc_gap`,
#'   `.wc_status`, `.wc_w`, `.wc_mstar`.
#' @keywords internal
#' @noRd
.wc_used_gap_data <- function(d, recs, id, gap, status, gaps = "all") {
  row_index <- split(seq_len(nrow(d)), d[[id]], drop = TRUE)
  stopifnot(identical(names(row_index), names(recs)))
  if (identical(gaps, "first")) {
    used <- vapply(row_index, function(ii) ii[1L], integer(1),
                   USE.NAMES = FALSE)
    mstar <- rep(1L, length(used))
  } else {
    used <- unlist(
      Map(function(ii, r) ii[seq_len(r$mstar)], row_index, recs),
      use.names = FALSE
    )
    mstar <- unlist(
      lapply(recs, function(r) rep(r$mstar, r$mstar)),
      use.names = FALSE
    )
  }
  ud <- d[used, , drop = FALSE]
  ud$.wc_id <- as.character(ud[[id]])
  ud$.wc_gap <- as.numeric(ud[[gap]])
  ud$.wc_status <- as.integer(ud[[status]])
  ud$.wc_mstar <- mstar
  ud$.wc_w <- 1 / mstar
  rownames(ud) <- NULL
  ud
}

#' @export
coef.wc_coxph <- function(object, ...) object$coefficients

#' @export
vcov.wc_coxph <- function(object, ...) object$var

#' @export
print.wc_coxph <- function(x, digits = max(3L, getOption("digits") - 3L),
                           ...) {
  cat("Wang-Chang-weighted marginal Cox model for recurrent gap times\n")
  if (identical(x$gaps, "first")) cat("Fitted to first gaps only\n")
  cat(
    "Estimand: hazard ratio of the WC-type marginal gap hazard",
    "(not conditional/frailty, not calendar time)\n"
  )
  cat(sprintf(
    "Subjects: %d   used gaps: %d   events: %d   ties: %s\n\n",
    x$n_subjects, x$n_gaps_used, x$n_events, x$ties
  ))
  tab <- .wc_coef_table(x)
  print(.fmt_p_cols(tab[, c("estimate", "hazard_ratio", "robust_se", "z", "p.value")],
                    digits),
    digits = digits
  )
  cat(sprintf(
    "\nRobust score test = %.4g on %d df, p = %s\n",
    x$robust_score_test[["statistic"]], as.integer(x$robust_score_test[["df"]]),
    .fmt_p(x$robust_score_test[["p.value"]], 4)
  ))
  invisible(x)
}

.wc_coef_table <- function(x, conf.level = 0.95) {
  b <- x$coefficients
  se <- sqrt(diag(x$var))
  z <- b / se
  q <- stats::qnorm(1 - (1 - conf.level) / 2)
  data.frame(
    estimate = b,
    hazard_ratio = exp(b),
    robust_se = se,
    z = z,
    p.value = 2 * stats::pnorm(-abs(z)),
    hr_lower = exp(b - q * se),
    hr_upper = exp(b + q * se),
    row.names = names(b)
  )
}

#' @export
summary.wc_coxph <- function(object, conf.level = 0.95, ...) {
  structure(
    list(
      object = object,
      coefficients = .wc_coef_table(object, conf.level),
      conf.level = conf.level
    ),
    class = "summary.wc_coxph"
  )
}

#' @export
print.summary.wc_coxph <- function(x, digits = max(3L, getOption("digits") - 3L),
                                   ...) {
  o <- x$object
  cat("Wang-Chang-weighted marginal Cox model for recurrent gap times\n")
  if (identical(o$gaps, "first")) cat("Fitted to first gaps only\n")
  cat("Call: ", paste(deparse(o$call), collapse = "\n"), "\n", sep = "")
  cat(sprintf(
    "Subjects: %d   used gaps: %d   events: %d   ties: %s\n",
    o$n_subjects, o$n_gaps_used, o$n_events, o$ties
  ))
  cat("Weights 1/m* per used gap; variance: subject-cluster robust sandwich\n")
  cat(
    "Estimand: hazard ratio of the WC-type marginal gap hazard; not a",
    "conditional (frailty)\nor calendar-time (Andersen-Gill) effect.\n\n"
  )
  print(.fmt_p_cols(x$coefficients, digits), digits = digits)
  cat(sprintf(
    "(hazard-ratio interval: %g%%)\n\n", 100 * x$conf.level
  ))
  cat(sprintf(
    "Robust score test = %.4g on %d df, p = %s\n",
    o$robust_score_test[["statistic"]], as.integer(o$robust_score_test[["df"]]),
    .fmt_p(o$robust_score_test[["p.value"]], 4)
  ))
  cat(sprintf(
    "Robust Wald test  = %.4g on %d df, p = %s\n",
    o$robust_wald_test[["statistic"]], as.integer(o$robust_wald_test[["df"]]),
    .fmt_p(o$robust_wald_test[["p.value"]], 4)
  ))
  if (length(o$gap_level_covariates)) {
    cat(
      "Note: gap-level covariates present:",
      paste(o$gap_level_covariates, collapse = ", "), "\n"
    )
  }
  invisible(x)
}

#' Tidy a Wang-Chang-weighted Cox model
#'
#' Returns one row per coefficient with the robust standard error. Follows the
#' `broom::tidy()` convention and is registered for use with `broom::tidy()`.
#'
#' @param x A `wc_coxph` object.
#' @param exponentiate Logical; report hazard ratios instead of log hazard
#'   ratios.
#' @param conf.int Logical; include confidence limits.
#' @param conf.level Confidence level.
#' @param ... Unused.
#'
#' @return A data frame with columns `term`, `estimate`, `std.error`,
#'   `robust.se`, `statistic`, `p.value`, and optionally `conf.low` and
#'   `conf.high`.
#' @exportS3Method broom::tidy
tidy.wc_coxph <- function(x, exponentiate = FALSE, conf.int = FALSE,
                          conf.level = 0.95, ...) {
  b <- x$coefficients
  se <- sqrt(diag(x$var))
  out <- data.frame(
    term = names(b),
    estimate = unname(b),
    std.error = unname(se),
    robust.se = unname(se),
    statistic = unname(b / se),
    p.value = unname(2 * stats::pnorm(-abs(b / se))),
    stringsAsFactors = FALSE
  )
  if (conf.int) {
    q <- stats::qnorm(1 - (1 - conf.level) / 2)
    out$conf.low <- unname(b - q * se)
    out$conf.high <- unname(b + q * se)
  }
  if (exponentiate) {
    out$estimate <- exp(out$estimate)
    if (conf.int) {
      out$conf.low <- exp(out$conf.low)
      out$conf.high <- exp(out$conf.high)
    }
  }
  out
}

## ---------------------------------------------------------------------------
## Process engine
## ---------------------------------------------------------------------------

#' Reverse cumulative sum along columns of a matrix
#' @keywords internal
#' @noRd
.rev_cumsum_cols <- function(M) {
  nt <- ncol(M)
  if (nt > 1L) {
    for (k in (nt - 1L):1L) M[, k] <- M[, k] + M[, k + 1L]
  }
  M
}

#' Accumulate values into an n x T matrix at (row, column) positions
#' @keywords internal
#' @noRd
.accum_matrix <- function(val, row, col, n, nt) {
  M <- matrix(0, n, nt)
  ok <- col > 0L
  if (any(ok)) {
    idx <- (col[ok] - 1L) * n + row[ok]
    agg <- rowsum(val[ok], idx, reorder = FALSE)
    M[as.integer(rownames(agg))] <- agg[, 1]
  }
  M
}

#' Weighted Cox score processes at a given beta
#'
#' Computes, on the grid of distinct event gap times, the Breslow-type
#' weighted quantities needed for the PH checks:
#' - subject-level score-residual increments `dpsi[[k]]` (n x T);
#' - information increments `dI` (T x p x p);
#' - the weighted Schoenfeld residuals.
#'
#' @keywords internal
#' @noRd
.wc_cox_engine <- function(obj, beta = obj$coefficients) {
  ud <- obj$used_data
  X <- obj$x
  if (is.null(dim(X))) X <- matrix(X, ncol = 1L)
  p <- ncol(X)
  Y <- ud$.wc_gap
  if (isTRUE(obj$timefix)) {
    Y <- as.numeric(survival::aeqSurv(survival::Surv(Y, ud$.wc_status))[, 1])
  }
  delta <- ud$.wc_status
  w <- ud$.wc_w
  subj_f <- factor(ud$.wc_id, levels = unique(ud$.wc_id))
  s <- as.integer(subj_f)
  n <- nlevels(subj_f)

  eta <- drop(X %*% beta)
  rk <- exp(eta - max(eta))
  wr <- w * rk

  tm <- sort(unique(Y[delta == 1]))
  nt <- length(tm)
  if (!nt) stop("No completed recurrent gaps")
  K <- findInterval(Y, tm)

  colrev <- function(v) {
    A <- matrix(0, nt, 1)
    ok <- K > 0L
    agg <- rowsum(v[ok], K[ok])
    A[as.integer(rownames(agg)), 1] <- agg[, 1]
    rev(cumsum(rev(A[, 1])))
  }
  S0 <- colrev(wr)
  S1 <- vapply(seq_len(p), function(a) colrev(wr * X[, a]), numeric(nt))
  S1 <- matrix(S1, nt, p)
  Ebar <- S1 / S0

  ev <- delta == 1
  D <- numeric(nt)
  aggD <- rowsum(w[ev], K[ev])
  D[as.integer(rownames(aggD))] <- aggD[, 1]
  dL <- D / S0

  dI <- array(0, c(nt, p, p))
  for (a in seq_len(p)) {
    for (b in a:p) {
      S2ab <- colrev(wr * X[, a] * X[, b])
      v <- D * (S2ab / S0 - Ebar[, a] * Ebar[, b])
      dI[, a, b] <- v
      dI[, b, a] <- v
    }
  }

  R0 <- .rev_cumsum_cols(.accum_matrix(wr, s, K, n, nt))
  dpsi <- vector("list", p)
  schoen <- matrix(NA_real_, sum(ev), p)
  for (a in seq_len(p)) {
    res_ev <- X[ev, a] - Ebar[K[ev], a]
    schoen[, a] <- res_ev
    Nmat <- .accum_matrix(w[ev] * res_ev, s[ev], K[ev], n, nt)
    R1 <- .rev_cumsum_cols(.accum_matrix(wr * X[, a], s, K, n, nt))
    comp <- sweep(R1 - sweep(R0, 2, Ebar[, a], "*"), 2, dL, "*")
    dpsi[[a]] <- Nmat - comp
  }
  colnames(schoen) <- colnames(X)

  ## Averaged martingale-like residual increments (Huang, Luo and Follmann
  ## 2011): dM_i(u) = dN_i*(u) - exp(eta_i) R_i*(u) dLambda_0(u), n x T.
  dN <- .accum_matrix(w[ev], s[ev], K[ev], n, nt)
  dM <- dN - sweep(R0, 2, dL, "*")

  list(
    times = tm, n = n, p = p, D = D, S0_unexp = colrev(w), dL = dL,
    Ebar = Ebar, dI = dI, dpsi = dpsi, dM = dM, R0 = R0,
    subject_id = levels(subj_f),
    schoenfeld = data.frame(
      id = ud$.wc_id[ev], time = Y[ev], weight = w[ev], schoen,
      check.names = FALSE
    ),
    term = colnames(X)
  )
}

## ---------------------------------------------------------------------------
## PH tests
## ---------------------------------------------------------------------------

#' Proportional-hazards checks for the Wang-Chang-weighted Cox model
#'
#' Tests the proportional-hazards assumption of a [wc_coxph()] fit, that is,
#' PH for the **Wang-Chang-type marginal gap hazard**. Two methods are
#' available, and both keep the subject as the resampling or clustering unit.
#'
#' @section Cumulative score process (`method = "score_process"`):
#' This is the pseudo-score process test of Huang, Luo and Follmann (2011),
#' who adapted the cumulative-residual checks of Lin, Wei and Ying (1993) and
#' Spiekerman and Lin (1996) to the Huang-Chen estimator. The observed
#' process is the weighted score process in gap time:
#' \deqn{U_k(\hat\beta, t) = \sum_i \sum_{j \le m_i^*} m_i^{*-1}
#'   \int_0^t \{X_{ijk} - \bar X_k(\hat\beta, s)\}\, dN_{ij}(s),}
#' which is the cumulative sum of weighted Schoenfeld residuals. Let
#' \eqn{\psi_i(t)} be subject \eqn{i}'s aggregated martingale-residual score
#' contribution up to \eqn{t}, and \eqn{I(\hat\beta,t)} the cumulative
#' weighted information. The null distribution of \eqn{U} is approximated by
#' the multiplier process (Huang, Luo and Follmann's \eqn{\hat\Psi_i} with
#' \eqn{f(Z) = Z} and \eqn{z = \infty})
#' \deqn{\tilde U(t) = \sum_i \xi_i \psi_i(t) - I(\hat\beta,t)
#'   I(\hat\beta,\infty)^{-1} \sum_i \xi_i \psi_i(\infty),}
#' with i.i.d. subject-level multipliers \eqn{\xi_i}, either standard
#' Gaussian or Rademacher. Because every multiplier applies to a whole
#' subject, within-subject dependence among gaps is preserved. Each process
#' is standardized by the robust score standard deviation
#' \eqn{\{\sum_i \psi_{ik}(\infty)^2\}^{1/2}}. That constant does not change
#' the p-values. The statistic for covariate \eqn{k} is
#' \eqn{\sup_t |W_k(t)|}. The global statistic is the maximum over
#' covariates; Huang, Luo and Follmann instead take the supremum of the sum of
#' the standardized processes, and the two coincide for one covariate.
#' Rademacher multipliers are an addition. P-values are \eqn{(1 + \#\{T^*_b \ge T\})/(B + 1)}.
#'
#' @section Weighted Schoenfeld test (`method = "schoenfeld"`):
#' A score test of \eqn{\theta = 0} in \eqn{\beta(t) = \beta + \theta g(t)},
#' in the manner of Grambsch and Therneau (1994), but with 1/m* weights and a
#' subject-level robust variance. It is not in Huang, Luo and Follmann
#' (2011). The score for \eqn{\theta} is
#' \eqn{\sum g(t)\, m^{*-1} \times} (Schoenfeld residual) over event gaps.
#' The subject influence term is
#' \eqn{\phi_i = \psi^g_i - I_{g\beta} I^{-1}\psi_i(\infty)}, which adjusts
#' for the estimation of \eqn{\beta}. The test uses
#' \eqn{U_\theta^\top (\sum_i \phi_i\phi_i^\top)^{-1} U_\theta}, with
#' 1 df per covariate and p df for the global test. `transform` chooses
#' \eqn{g}:
#' - `"km"`: \eqn{1 - \hat S_{WC}(t-)}, from the Wang-Chang weighted
#'   product-limit;
#' - `"identity"`: \eqn{t};
#' - `"log"`: \eqn{\log t};
#' - `"rank"`: the rank of the distinct event time.
#'
#' Note that `survival::cox.zph()` applied to the `fit` component uses the
#' model-based, not cluster-robust, variance.
#'
#' @section Calibration:
#' Both tests use first-order (HC0-type) subject-level variability.
#' - The multiplier bootstrap keeps \eqn{\psi_i} fixed. It therefore inherits
#'   the finite-sample behaviour of the sandwich. With few subjects, or a
#'   heavy-tailed distribution of subject contributions (strong frailty, very
#'   unequal \eqn{m}), it can be anti-conservative, as the Luo-Huang Wald
#'   tests are.
#' - See `data-raw/wc-regression-validation/` for a simulation of size and
#'   power.
#'
#' @section Scope:
#' Functional-form, link-function and global checks of the same model are in
#' [wc_cox_check()].
#'
#' Andersen-Gill, PWP, WLW or Lin-Wei-Yang-Ying diagnostics, such as
#' `mets::gof.phreg()`, `goftte` and `reReg`, check models for other
#' estimands (calendar-time intensities or mean functions). They are
#' complements, not substitutes.
#'
#' @param fit A [wc_coxph()] object.
#' @param method `"score_process"` (default) or `"schoenfeld"`.
#' @param B Number of multiplier replicates (score process only).
#' @param seed Optional integer seed for the multipliers.
#' @param multiplier `"gaussian"` or `"rademacher"` subject multipliers.
#' @param n_paths Number of simulated processes to keep for plotting.
#' @param transform Time transform for the Schoenfeld test: `"km"`,
#'   `"identity"`, `"log"` or `"rank"`.
#'
#' @return An object of class `wc_ph_test`, with:
#' - `table`: a data frame of per-covariate and `GLOBAL` statistics and
#'   p-values.
#' - For `"score_process"`, also:
#'   - `times`;
#'   - `observed`, the standardized observed processes (T x p);
#'   - `paths`, a T x p x `n_paths` array of simulated processes;
#'   - `sup_null`, the B x p simulated suprema.
#' - For `"schoenfeld"`, also `schoenfeld`, the weighted Schoenfeld
#'   residuals.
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
#' Spiekerman CF, Lin DY (1996). Checking the marginal Cox model for
#' correlated failure time data. *Biometrika*, 83, 143-156.
#' \doi{10.1093/biomet/83.1.143}.
#'
#' Grambsch PM, Therneau TM (1994). Proportional hazards tests and
#' diagnostics based on weighted residuals. *Biometrika*, 81, 515-526.
#' \doi{10.1093/biomet/81.3.515}.
#'
#' Huang Y, Chen YQ (2003). Marginal regression of gaps between recurrent
#' events. *Lifetime Data Analysis*, 9, 293-303.
#' \doi{10.1023/A:1025892922453}.
#'
#' @seealso [wc_coxph()], [wc_cox_check()].
#'
#' @examples
#' set.seed(1)
#' dat <- do.call(rbind, lapply(1:30, function(i) {
#'   x <- i %% 2
#'   ev <- cumsum(rexp(20, rate = exp(0.5 * x)))
#'   ev <- ev[ev < 4]
#'   g <- diff(c(0, ev, 4))
#'   data.frame(id = i, gap = g, status = c(rep(1, length(ev)), 0), x = x)
#' }))
#' fit <- wc_coxph(~ x, dat)
#' ph <- wc_ph_test(fit, B = 200, seed = 1)
#' ph
#' plot(ph)
#' wc_ph_test(fit, method = "schoenfeld")
#'
#' @export
wc_ph_test <- function(fit, method = c("score_process", "schoenfeld"),
                       B = 1000, seed = NULL,
                       multiplier = c("gaussian", "rademacher"),
                       n_paths = 50, transform = c("km", "identity", "log", "rank")) {
  if (!inherits(fit, "wc_coxph")) stop("fit must be a wc_coxph object")
  method <- match.arg(method)
  multiplier <- match.arg(multiplier)
  transform <- match.arg(transform)

  eng <- .wc_cox_engine(fit)
  p <- eng$p
  n <- eng$n
  nt <- length(eng$times)
  term <- eng$term

  psi_end <- vapply(eng$dpsi, rowSums, numeric(n))
  psi_end <- matrix(psi_end, n, p)
  I_inf <- matrix(apply(eng$dI, c(2, 3), sum), p, p)
  I_inv <- solve(I_inf)

  if (method == "schoenfeld") {
    g <- .wc_time_transform(eng, transform)
    psig <- matrix(vapply(eng$dpsi, function(M) drop(M %*% g), numeric(n)), n, p)
    I_gb <- matrix(apply(eng$dI * g, c(2, 3), sum), p, p)
    phi <- psig - psi_end %*% I_inv %*% t(I_gb)
    U <- colSums(phi)
    V <- crossprod(phi)
    chisq_k <- U^2 / diag(V)
    glob <- drop(crossprod(U, .pinv_rank(V)$inv %*% U))
    rk <- .pinv_rank(V)$rank
    tab <- data.frame(
      term = c(term, "GLOBAL"),
      statistic = c(chisq_k, glob),
      df = c(rep(1L, p), rk),
      p.value = c(
        stats::pchisq(chisq_k, 1, lower.tail = FALSE),
        stats::pchisq(glob, rk, lower.tail = FALSE)
      ),
      stringsAsFactors = FALSE
    )
    return(structure(
      list(
        method = "schoenfeld", transform = transform, table = tab,
        schoenfeld = eng$schoenfeld, g = data.frame(time = eng$times, g = g),
        n_subjects = n
      ),
      class = "wc_ph_test"
    ))
  }

  ## Score-process test
  Psi <- lapply(eng$dpsi, function(M) t(apply(M, 1, cumsum)))
  if (nt == 1L) Psi <- lapply(eng$dpsi, function(M) M)
  It <- array(apply(eng$dI, c(2, 3), cumsum), c(nt, p, p))
  sd_k <- sqrt(colSums(psi_end^2))
  sd_k[sd_k <= 0] <- 1

  obs <- matrix(vapply(Psi, colSums, numeric(nt)), nt, p)
  obs <- sweep(obs, 2, sd_k, "/")
  colnames(obs) <- term
  T_obs <- apply(abs(obs), 2, max)

  if (!is.null(seed)) set.seed(seed)
  B <- as.integer(B)
  chunk <- 200L
  sup_null <- matrix(NA_real_, B, p, dimnames = list(NULL, term))
  n_paths <- min(as.integer(n_paths), B)
  paths <- array(NA_real_, c(nt, p, n_paths))
  done <- 0L
  while (done < B) {
    bb <- min(chunk, B - done)
    Xi <- if (multiplier == "gaussian") {
      matrix(stats::rnorm(n * bb), n, bb)
    } else {
      matrix(sample(c(-1, 1), n * bb, replace = TRUE), n, bb)
    }
    cc <- I_inv %*% crossprod(psi_end, Xi) # p x bb
    for (a in seq_len(p)) {
      Ut <- crossprod(Psi[[a]], Xi) - matrix(It[, a, ], nt, p) %*% cc
      Ut <- Ut / sd_k[a]
      sup_null[done + seq_len(bb), a] <- apply(abs(Ut), 2, max)
      keep <- which(done + seq_len(bb) <= n_paths)
      if (length(keep)) paths[, a, done + keep] <- Ut[, keep]
    }
    done <- done + bb
  }

  pv <- (1 + colSums(sweep(sup_null, 2, T_obs, ">="))) / (B + 1)
  glob_null <- apply(sup_null, 1, max)
  glob_obs <- max(T_obs)
  tab <- data.frame(
    term = c(term, "GLOBAL"),
    statistic = c(T_obs, glob_obs),
    p.value = c(pv, (1 + sum(glob_null >= glob_obs)) / (B + 1)),
    stringsAsFactors = FALSE
  )
  structure(
    list(
      method = "score_process", multiplier = multiplier, B = B,
      table = tab, times = eng$times, observed = obs, paths = paths,
      sup_null = sup_null, n_subjects = n
    ),
    class = "wc_ph_test"
  )
}

#' Time transform g(t) on the event grid
#' @keywords internal
#' @noRd
.wc_time_transform <- function(eng, transform) {
  tm <- eng$times
  switch(transform,
    identity = tm,
    log = {
      if (any(tm <= 0)) stop("log transform needs positive event times")
      log(tm)
    },
    rank = seq_along(tm),
    km = {
      haz <- ifelse(eng$S0_unexp > 0, eng$D / eng$S0_unexp, 0)
      s_left <- c(1, cumprod(pmax(0, 1 - haz)))[seq_along(tm)]
      1 - s_left
    }
  )
}

#' @export
print.wc_ph_test <- function(x, digits = max(3L, getOption("digits") - 3L),
                             ...) {
  if (x$method == "score_process") {
    cat(
      "PH check for the WC-weighted marginal gap-time Cox model:",
      "cumulative score process\n"
    )
    cat(sprintf(
      "Supremum test, %s subject multipliers, B = %d, subjects = %d\n\n",
      x$multiplier, x$B, x$n_subjects
    ))
  } else {
    cat(
      "PH check for the WC-weighted marginal gap-time Cox model:",
      "weighted Schoenfeld test\n"
    )
    cat(sprintf(
      "g(t) = %s; subject-cluster robust variance; subjects = %d\n\n",
      x$transform, x$n_subjects
    ))
  }
  print(.fmt_p_cols(x$table, digits), digits = digits, row.names = FALSE)
  invisible(x)
}

#' @exportS3Method broom::tidy
tidy.wc_ph_test <- function(x, ...) {
  x$table
}

#' Plot a Wang-Chang PH check
#'
#' For the score-process test, draws the standardized observed cumulative
#' score process (black) over gap time with simulated null processes (grey).
#' For the Schoenfeld test, plots weighted Schoenfeld residuals against gap
#' time with a lowess smooth.
#'
#' @param x A `wc_ph_test` object.
#' @param which Covariate indices or names to plot. Defaults to all.
#' @param ... Further graphical arguments passed to [graphics::plot()].
#'
#' @return `x`, invisibly.
#' @export
plot.wc_ph_test <- function(x, which = NULL, ...) {
  term <- if (x$method == "score_process") {
    colnames(x$observed)
  } else {
    setdiff(names(x$schoenfeld), c("id", "time", "weight"))
  }
  if (is.null(which)) which <- seq_along(term)
  if (is.character(which)) which <- match(which, term)
  for (a in which) {
    if (x$method == "score_process") {
      sims <- matrix(x$paths[, a, ], nrow = length(x$times))
      yl <- range(c(sims, x$observed[, a]), na.rm = TRUE)
      graphics::plot(
        x$times, x$observed[, a],
        type = "n", ylim = yl, xlab = "Gap time",
        ylab = "Standardized score process",
        main = paste0(term[a], ": sup p = ", signif(x$table$p.value[a], 3)),
        ...
      )
      for (b in seq_len(ncol(sims))) {
        graphics::lines(x$times, sims[, b], type = "s", col = "grey75")
      }
      graphics::lines(x$times, x$observed[, a], type = "s", lwd = 2)
      graphics::abline(h = 0, lty = 3)
    } else {
      s <- x$schoenfeld
      graphics::plot(
        s$time, s[[term[a]]],
        xlab = "Gap time", ylab = "Schoenfeld residual",
        main = paste0(term[a], ": p = ", signif(x$table$p.value[a], 3)),
        col = "grey40", ...
      )
      if (length(unique(s$time)) > 3) {
        graphics::lines(stats::lowess(s$time, s[[term[a]]]), lwd = 2)
      }
      graphics::abline(h = 0, lty = 3)
    }
  }
  invisible(x)
}
