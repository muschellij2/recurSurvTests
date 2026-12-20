#' Equal-cause test for recurrent cumulative-incidence functions
#'
#' Constructs integrated cause-specific RCIF contrasts and estimates their
#' covariance at the subject level, by a delete-one-subject jackknife (the
#' default) or by resampling subjects with replacement. The resulting quadratic
#' form is a transparent Wald reconstruction of the equal-cause test described
#' by Sivadasan and Sankaran.
#'
#' @param data A data frame in long recurrent gap-time format.
#' @param id Character scalar naming the subject identifier column.
#' @param gap Character scalar naming the gap-duration column.
#' @param status Character scalar naming the event indicator column.
#' @param cause Character scalar naming the recurrent-event cause column.
#' @param episode Optional character scalar naming the within-subject episode
#'   order column.
#' @param subject_weight Passed to [ss_rcif()].
#' @param cause_weighting Passed to [ss_rcif()].
#' @param survival_side Passed to [ss_rcif()].
#' @param cif_method Passed to [ss_rcif()].
#' @param tau Optional upper truncation time.
#' @param weight Either `NULL` for unit weights, a function of the fitted RCIF
#'   curve returning one weight per event time, or a numeric vector with one
#'   value per event time. A function is recommended for bootstrap analyses
#'   because bootstrap event-time grids can vary.
#' @param variance How to estimate the covariance of the contrasts.
#'   `"jackknife"` (default) refits with each subject left out once and refers
#'   the Wald statistic to an F distribution (Hotelling form); `"bootstrap"`
#'   resamples subjects `B` times. The bootstrap underestimated the variance
#'   by about 20% in simulation (size about 7.7% at the 5% level); the
#'   jackknife reduced the size to about 6% (see Details).
#' @param B Number of subject-level bootstrap replicates for
#'   `variance = "bootstrap"`. At least 20 are required; 999 or more are
#'   recommended for analysis. Ignored by the jackknife.
#' @param seed Optional random-number seed (bootstrap only).
#'
#' @return A list containing the observed integrated contrasts, Helmert contrast
#'   vector, Wald chi-square statistic, its rank `df`, the reported `p.value`
#'   (jackknife F or bootstrap-calibrated, according to `variance`), the
#'   chi-square p-value, the other p-value fields (`NA` when not computed),
#'   resampling diagnostics, covariance matrix, and the fitted RCIF object.
#'
#' @details
#' The null hypothesis is that the cause-specific recurrent cumulative-incidence
#' functions are equal, equivalently `F_l(t) = F(t) / k` for every cause under
#' the formulation used here.
#'
#' This implementation should be treated as a **reconstruction**, not as an
#' exact reproduction of unpublished author software. The published appendix
#' motivates integrated contrasts of `F_l - F/k`, while the covariance here is
#' estimated transparently at the subject level.
#'
#' With unit weights and `tau = Inf` the integrated contrast for cause `l` is
#' `F_l(t_max) - F(t_max)/k`, a comparison at the last event time. Cause curves
#' that cross can meet there, so set `tau` in advance to target a window of
#' interest.
#'
#' With `variance = "jackknife"` the covariance of the `k` contrasts is
#' `(n - 1)/n` times the sum of squared deviations of the `n` delete-one
#' estimates. For r Helmert contrasts (r is `k - 1` or the numerical rank)
#' the statistic W is referred to r(n - 1)/(n - r) times an
#' `F(r, n - r)` variable, which is `t(n - 1)^2` for two causes. In a simulation
#' with two causes and 50 to 200 subjects (`data-raw/ss-rcif-causes/`), the
#' subject bootstrap gave sizes of 7.3-8.3% at the 5% level and the jackknife
#' 5.0-8.0% (mean 6.2%). Every delete-one fit must contain all causes; when a
#' cause occurs in only one subject, use the bootstrap.
#'
#' @references
#' Sisuma MS, Sankaran PG (2022). Non-parametric test of recurrent cumulative
#' incidence functions for competing risks models. *METRON*, 80(3), 331-342.
#' \doi{10.1007/s40300-022-00228-x}. (The first author, Sisuma Mandakathingal
#' Sivadasan, is indexed as "Sisuma" for this paper and "Sivadasan" for the
#' 2023 *Statistica* paper.)
#'
#' Sivadasan SM, Sankaran PG (2023). Nonparametric estimation of cumulative
#' incidence functions of recurrent events. *Statistica*, 83(1), 3-25.
#'
#' @examples
#' \donttest{
#' dat <- data.frame(
#'   id = rep(1:4, each = 3),
#'   episode = rep(1:3, 4),
#'   gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4),
#'   status = rep(c(1, 1, 0), 4),
#'   cause = c("A", "B", NA, "A", "A", NA, "B", "A", NA, "B", "B", NA)
#' )
#' ss_rcif_equal_causes_test(dat, episode = "episode")
#' ss_rcif_equal_causes_test(dat, episode = "episode", variance = "bootstrap",
#'                           B = 999, seed = 1)
#' }
#'
#' @export
ss_rcif_equal_causes_test <- function(
    data,
    id = "id",
    gap = "gap",
    status = "status",
    cause = "cause",
    episode = NULL,
    subject_weight = c("one", "followup"),
    cause_weighting = c("shared", "literal_eq15"),
    survival_side = c("right", "left"),
    tau = Inf,
    weight = NULL,
    variance = c("jackknife", "bootstrap"),
    B = 999,
    seed = NULL,
    cif_method = c("paper", "exponential_decrement")) {
  variance <- match.arg(variance)
  if (variance == "bootstrap" && B < 20) {
    stop("Use B >= 20; B=999 or more is recommended")
  }

  cause_weighting <- match.arg(cause_weighting)
  survival_side <- match.arg(survival_side)
  cif_method <- match.arg(cif_method)

  d <- .validate_gap_data(data, id, gap, status, episode)
  if (!cause %in% names(d)) {
    stop("Missing cause column: ", cause)
  }

  fit_one <- function(dd) {
    ss_rcif(
      dd,
      id = id,
      gap = gap,
      status = status,
      cause = cause,
      episode = episode,
      subject_weight = subject_weight,
      cause_weighting = cause_weighting,
      survival_side = survival_side,
      tau = tau,
      cif_method = cif_method
    )
  }
  fit <- fit_one(d)

  v <- .integrated_rcif_contrast(fit, weight)
  levels <- fit$causes
  k <- length(levels)
  C <- .helmert_rows(k)
  q <- as.vector(C %*% v)

  # Contrasts of a refit, aligned to the observed cause levels.
  contrast_of <- function(dd) {
    fb <- fit_one(dd)
    if (!setequal(as.character(fb$causes), as.character(levels))) {
      stop("cause absent")
    }
    if (!is.null(weight) && !is.function(weight) &&
        length(weight) != nrow(fb$curve)) {
      stop("numeric weight incompatible with the refit grid; use callable weight")
    }
    vb0 <- .integrated_rcif_contrast(fb, weight)
    names(vb0) <- as.character(fb$causes)
    as.numeric(vb0[as.character(levels)])
  }

  ids <- unique(d[[id]])
  n <- length(ids)
  failures <- 0L
  if (variance == "jackknife") {
    jk_v <- matrix(NA_real_, n, k)
    for (i in seq_len(n)) {
      ans <- try(contrast_of(d[d[[id]] != ids[i], , drop = FALSE]),
                 silent = TRUE)
      if (inherits(ans, "try-error")) {
        stop("A delete-one-subject refit failed (", conditionMessage(
          attr(ans, "condition")), "), for example because a cause occurs ",
          "in only one subject; use variance = \"bootstrap\"")
      }
      jk_v[i, ] <- ans
    }
    center <- sweep(jk_v, 2, colMeans(jk_v), "-")
    Sigma_v <- (n - 1) / n * crossprod(center)
    n_success <- n
  } else {
    if (!is.null(seed)) {
      set.seed(seed)
    }
    boot_v <- matrix(NA_real_, B, k)
    for (b in seq_len(B)) {
      ans <- try(contrast_of(.cluster_bootstrap_df(d, id)), silent = TRUE)
      if (inherits(ans, "try-error")) {
        failures <- failures + 1L
      } else {
        boot_v[b, ] <- ans
      }
    }
    good <- apply(boot_v, 1, function(x) all(is.finite(x)))
    boot_v <- boot_v[good, , drop = FALSE]
    if (nrow(boot_v) < max(20, k + 5)) {
      stop("Too few successful bootstrap replicates")
    }
    Sigma_v <- stats::cov(boot_v)
    n_success <- nrow(boot_v)
  }

  Sigma_q <- C %*% Sigma_v %*% t(C)
  pi <- .pinv_rank(Sigma_q)

  stat <- NA_real_
  pchi <- NA_real_
  pboot <- NA_real_
  pF <- NA_real_
  df2 <- NA_real_
  if (pi$rank) {
    r <- pi$rank
    stat <- as.numeric(t(q) %*% pi$inv %*% q)
    pchi <- stats::pchisq(stat, df = r, lower.tail = FALSE)
    if (variance == "jackknife") {
      df2 <- n - r
      if (df2 > 0) {
        pF <- stats::pf(stat * df2 / (r * (n - 1)), r, df2, lower.tail = FALSE)
      }
    } else {
      center <- sweep(boot_v, 2, colMeans(boot_v), "-")
      qb <- center %*% t(C)
      bstat <- rowSums((qb %*% pi$inv) * qb)
      pboot <- (1 + sum(bstat >= stat)) / (length(bstat) + 1)
    }
  }

  list(
    method = paste0(
      "Sivadasan/Sankaran METRON RCIF equal-causes test",
      " (Wald reconstruction, subject ", variance, " covariance)"
    ),
    null = "F_1(t)=...=F_k(t)=F(t)/k",
    logrank_analogue = FALSE,
    variance = variance,
    v = stats::setNames(v, as.character(levels)),
    contrast = q,
    chisq = stat,
    df = pi$rank,
    df2 = df2,
    p.value = if (variance == "jackknife") pF else pboot,
    p.value.jackknife.F = pF,
    p.value.chisq = pchi,
    p.value.bootstrap.wald = pboot,
    n_subjects = n,
    bootstrap_success = if (variance == "bootstrap") n_success else NA_integer_,
    bootstrap_failures = if (variance == "bootstrap") failures else NA_integer_,
    cov_v = Sigma_v,
    fit = fit
  )
}
