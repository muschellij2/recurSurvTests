#' Validate recurrent gap-time input data
#'
#' Internal validator for the long-form gap-time data convention used throughout
#' the package.
#'
#' @param data A data frame with one row per observed gap.
#' @param id Character scalar naming the subject identifier column.
#' @param gap Character scalar naming the gap-duration column.
#' @param status Character scalar naming the event indicator column. Completed
#'   recurrent gaps are coded `1`; the terminal censored gap is coded `0`.
#' @param episode Optional character scalar naming a within-subject episode-order
#'   column.
#'
#' @return A reordered validated data frame.
#' @keywords internal
#' @noRd
.validate_gap_data <- function(data, id, gap, status, episode = NULL) {
  req <- c(id, gap, status)
  miss <- setdiff(req, names(data))
  if (length(miss)) {
    stop("Missing columns: ", paste(miss, collapse = ", "))
  }

  d <- as.data.frame(data)
  d$.row_order_internal <- seq_len(nrow(d))
  if (!is.null(episode)) {
    if (!episode %in% names(d)) {
      stop("Missing episode column: ", episode)
    }
    d <- d[order(d[[id]], d[[episode]], d$.row_order_internal), , drop = FALSE]
  } else {
    d <- d[order(d[[id]], d$.row_order_internal), , drop = FALSE]
  }
  d$.row_order_internal <- NULL

  if (anyNA(d[[gap]]) || any(d[[gap]] < 0)) {
    stop("gap must be non-missing and >= 0")
  }
  if (!all(d[[status]] %in% c(0, 1))) {
    stop("status must be 0/1")
  }

  spl <- split(seq_len(nrow(d)), d[[id]], drop = TRUE)
  for (ii in spl) {
    s <- d[[status]][ii]
    sid <- d[[id]][ii[1]]
    if (utils::tail(s, 1) != 0) {
      stop("Subject ", sid, ": final row must have status=0")
    }
    if (length(s) > 1 && any(utils::head(s, -1) != 1)) {
      stop(
        "Subject ", sid,
        ": all rows before final censored gap must have status=1"
      )
    }
  }

  d
}

#' Order of group levels used by the two- and K-group tests
#'
#' Factor levels (unused levels dropped) for a factor, otherwise the sorted
#' unique values; restricted to labels present among the analysed subjects.
#' The first level is the reference group, so the direction of scores and
#' contrasts does not depend on row or id order.
#' @param x The group column of the data.
#' @param present Character labels of the analysed subjects.
#' @keywords internal
#' @noRd
.group_levels <- function(x, present) {
  lev <- if (is.factor(x)) levels(droplevels(x)) else as.character(sort(unique(x)))
  lev[lev %in% unique(as.character(present))]
}

#' Convert long-form gap data to subject records
#'
#' Internal helper that creates one list element per subject and computes the
#' Wang-Chang `m_i*` quantity used by the reference implementations.
#'
#' @param d A validated data frame returned by `.validate_gap_data()`.
#' @param id,gap,status Column names.
#' @param group Optional grouping column name.
#' @param cause Optional recurrent-event cause column name.
#'
#' @return A list of subject-level records.
#' @keywords internal
#' @noRd
.subject_records <- function(d, id, gap, status, group = NULL, cause = NULL) {
  # `d` is already ordered by id.  Splitting row indices once avoids scanning
  # the full data frame again for every subject, which is quadratic in the
  # number of subjects for large Monte-Carlo reference populations.
  row_index <- split(seq_len(nrow(d)), d[[id]], drop = TRUE)

  lapply(row_index, function(ii) {
    g <- d[ii, , drop = FALSE]
    sid <- d[[id]][ii[1]]
    gaps <- as.numeric(g[[gap]])
    stat <- as.integer(g[[status]])
    m <- length(gaps)
    mstar <- if (m == 1) 1L else m - 1L

    z <- list(
      id = sid,
      m = m,
      mstar = mstar,
      gaps = gaps,
      status = stat,
      used_gaps = gaps[seq_len(mstar)],
      used_status = stat[seq_len(mstar)],
      followup = sum(gaps)
    )

    if (!is.null(group)) {
      vals <- unique(g[[group]])
      if (length(vals) != 1) {
        stop("group must be constant within subject ", sid)
      }
      z$group <- vals[[1]]
    }

    if (!is.null(cause)) {
      ca <- g[[cause]]
      z$causes <- ca
      z$used_causes <- ca[seq_len(mstar)]
    }

    z
  })
}

#' Construct the recurrent gap event-time grid
#'
#' @param recs Subject-level records.
#' @param tau Upper truncation time.
#'
#' @return Sorted unique completed recurrent gap times no greater than `tau`.
#' @keywords internal
#' @noRd
.event_grid <- function(recs, tau = Inf) {
  z <- unlist(
    lapply(recs, function(r) r$used_gaps[r$used_status == 1]),
    use.names = FALSE
  )
  z <- sort(unique(as.numeric(z)))
  z[z <= tau]
}

#' Compute weighted-risk-set components
#'
#' Computes subject-level weighted risk-set and event increments under the
#' Wang-Chang / Luo-Huang weighted-risk-set representation.
#'
#' Each used gap of subject `i` carries weight `1 / m_i*`. The subject's
#' weighted risk set at grid time `t_j` is `R_i(t_j) = sum_k w_i I(Y_ik >= t_j)`
#' and the weighted event increment is
#' `dN_i(t_j) = sum_k w_i I(Y_ik = t_j, delta_ik = 1)`.
#'
#' This sort-based implementation locates each used gap on the sorted grid with
#' [findInterval()], counts gaps per subject and grid position with
#' [tabulate()], and forms the "at risk" counts by a reverse cumulative sum
#' within subject. The counts are integers, so the result is bitwise identical
#' to the reference triple loop in `.wrs_components_reference()` after the same
#' multiplication by `1 / m_i*`. The cost is `O(N log T + n T)` for `N` used
#' gaps, `n` subjects and `T` grid times; the `O(n T)` part is the size of the
#' returned dense matrices.
#'
#' @param recs Subject-level records.
#' @param times Event-time grid (sorted, unique).
#'
#' @return A list with `n x T` matrices `R_i` and `dN_i`.
#' @keywords internal
#' @noRd
.wrs_components <- function(recs, times) {
  n <- length(recs)
  nt <- length(times)

  if (!nt || !n) {
    return(list(R_i = matrix(0, n, nt), dN_i = matrix(0, n, nt)))
  }
  times <- as.numeric(times)
  if (is.unsorted(times, strictly = TRUE)) {
    return(.wrs_components_reference(recs, times))
  }
  if ((as.numeric(nt) + 1) * n > .Machine$integer.max) {
    stop("The subject-by-event-time layout (", n, " subjects x ", nt,
         " distinct event times) is too large. Round gap times to the ",
         "recording resolution or set `tau` to reduce the number of distinct ",
         "event times.", call. = FALSE)
  }

  n_used <- vapply(recs, function(r) length(r$used_gaps), integer(1))
  wt <- vapply(recs, function(r) 1 / r$mstar, numeric(1))
  sid <- rep.int(seq_len(n), n_used)
  g <- as.numeric(unlist(lapply(recs, `[[`, "used_gaps"), use.names = FALSE))
  st <- unlist(lapply(recs, `[[`, "used_status"), use.names = FALSE)

  # k = number of grid times <= gap, so the gap is at risk at grid positions
  # 1..k.  Count gaps by (k, subject) in a (nt + 1) x n layout so that each
  # subject's counts are contiguous, then reverse-cumsum within subject.
  k <- findInterval(g, times)
  cnt <- tabulate(k + 1L + (nt + 1L) * (sid - 1L), nbins = (nt + 1L) * n)
  rev_idx <- as.vector(outer((nt + 1L):1L, (nt + 1L) * (0:(n - 1L)), `+`))
  cs <- cumsum(as.numeric(cnt[rev_idx]))
  offset <- c(0, cs[(nt + 1L) * seq_len(n - 1L)])
  cs <- cs - rep(offset, each = nt + 1L)
  # cs in reversed layout: row r of subject s is sum over k >= nt + 1 - r.
  at_risk <- matrix(cs, nt + 1L, n)[nt:1L, , drop = FALSE]
  R_i <- t(at_risk) * wt

  ev <- st == 1
  j_ev <- match(g[ev], times)
  keep <- !is.na(j_ev)
  ev_cnt <- tabulate(
    sid[ev][keep] + n * (j_ev[keep] - 1L),
    nbins = n * nt
  )
  dN_i <- matrix(as.numeric(ev_cnt), n, nt) * wt

  list(R_i = R_i, dN_i = dN_i)
}

#' Reference (loop) weighted-risk-set components
#'
#' The original subject x time x gap loop. Retained as an oracle for testing
#' the sort-based `.wrs_components()`.
#'
#' @inheritParams .wrs_components
#' @return A list with matrices `R_i` and `dN_i`.
#' @keywords internal
#' @noRd
.wrs_components_reference <- function(recs, times) {
  n <- length(recs)
  nt <- length(times)
  R_i <- matrix(0, n, nt)
  dN_i <- matrix(0, n, nt)

  if (!nt) {
    return(list(R_i = R_i, dN_i = dN_i))
  }

  for (i in seq_len(n)) {
    r <- recs[[i]]
    ww <- 1 / r$mstar
    for (j in seq_along(times)) {
      tt <- times[j]
      R_i[i, j] <- ww * sum(r$used_gaps >= tt)
      dN_i[i, j] <- ww * sum(r$used_status == 1 & r$used_gaps == tt)
    }
  }

  list(R_i = R_i, dN_i = dN_i)
}

#' Helmert-style contrast rows
#'
#' @param k Number of causes.
#'
#' @return A `(k - 1) x k` orthonormalized contrast matrix.
#' @keywords internal
#' @noRd
.helmert_rows <- function(k) {
  C <- matrix(0, k - 1, k)
  for (j in 2:k) {
    C[j - 1, 1:(j - 1)] <- 1 / (j - 1)
    C[j - 1, j] <- -1
  }
  C / sqrt(rowSums(C^2))
}

#' Symmetric generalized inverse and numerical rank
#'
#' @param A Symmetric matrix.
#' @param rtol Relative eigenvalue tolerance.
#'
#' @return A list with `inv`, the generalized inverse, and `rank`.
#' @keywords internal
#' @noRd
.pinv_rank <- function(A, rtol = 1e-10) {
  ee <- eigen((A + t(A)) / 2, symmetric = TRUE)
  vmax <- max(abs(ee$values), 1)
  keep <- ee$values > rtol * vmax
  rk <- sum(keep)

  if (!rk) {
    return(list(inv = matrix(0, nrow(A), ncol(A)), rank = 0L))
  }

  V <- ee$vectors[, keep, drop = FALSE]
  list(
    inv = V %*% diag(1 / ee$values[keep], nrow = rk) %*% t(V),
    rank = as.integer(rk)
  )
}

#' Subject-level bootstrap resample
#'
#' Resamples subjects with replacement while assigning new bootstrap subject
#' identifiers.
#'
#' @param d Long-form data frame.
#' @param id Subject identifier column name.
#'
#' @return A bootstrap-resampled long-form data frame.
#' @keywords internal
#' @noRd
.cluster_bootstrap_df <- function(d, id) {
  # Split the row indices once (O(nrow)) instead of rescanning the data frame
  # for every drawn subject.  `sample(ids, n, TRUE)` is implemented as
  # `ids[sample.int(n, n, TRUE)]`, so drawing indices with `sample.int()`
  # consumes the random-number stream identically and reproduces the earlier
  # implementation's draws for a given seed.  Row order within subject and the
  # new 1..n subject identifiers are unchanged; only the row names differ.
  ids <- unique(d[[id]])
  n <- length(ids)
  rows_by_id <- split(seq_len(nrow(d)), factor(match(d[[id]], ids), levels = seq_len(n)))
  draw <- sample.int(n, n, replace = TRUE)
  rows <- rows_by_id[draw]
  out <- d[unlist(rows, use.names = FALSE), , drop = FALSE]
  out[[id]] <- rep.int(seq_len(n), lengths(rows))
  rownames(out) <- NULL
  out
}

#' Warn when the chosen reference distribution is a poor fit for the sample size
#'
#' Two checks, each signalled as a warning of class
#' `"recurSurvTests_inference_warning"` so internal callers can muffle it:
#'
#' * analytic references (`"asymptotic"`, `"jackknife_df"`, `"hc0_df"`) with
#'   fewer than `getOption("recurSurvTests.min_arm", 15)` subjects in the
#'   smallest group, where package simulations found over-rejection;
#' * `"permutation"` with more than `getOption("recurSurvTests.perm_warn_n",
#'   2000)` subjects, where the permutation reference costs much more and
#'   agrees with the analytic references.
#'
#' @param grp Subject-level group labels.
#' @param inference The resolved `inference` argument.
#' @keywords internal
#' @noRd
.inference_size_check <- function(grp, inference) {
  min_arm <- getOption("recurSurvTests.min_arm", 15)
  perm_n <- getOption("recurSurvTests.perm_warn_n", 2000)
  sig <- function(msg) {
    warning(structure(
      class = c("recurSurvTests_inference_warning", "warning", "condition"),
      list(message = msg, call = sys.call(-2))
    ))
  }
  n_arm <- min(table(grp))
  if (inference %in% c("asymptotic", "jackknife_df", "hc0_df") &&
      n_arm < min_arm) {
    sig(paste0(
      "The smallest group has ", n_arm, " subjects (< ", min_arm, "). ",
      "Analytic references can over-reject with this few subjects, ",
      "especially with frailty and rho = 0; consider inference = ",
      "\"permutation\". Set options(recurSurvTests.min_arm = 0) to silence."
    ))
  }
  if (identical(inference, "permutation") && length(grp) > perm_n) {
    sig(paste0(
      "Permutation inference with ", length(grp), " subjects (> ", perm_n,
      "): computing time grows roughly with the square of the number of ",
      "subjects and the analytic references agree at this size; consider ",
      "inference = \"jackknife_df\". Set ",
      "options(recurSurvTests.perm_warn_n = Inf) to silence."
    ))
  }
  invisible(NULL)
}

#' Warn when the effective degrees of freedom are too small for an F/t reference
#'
#' Signals a `"recurSurvTests_inference_warning"` when an effective-df
#' reference (`"jackknife_df"` or `"hc0_df"`) has `nu_hat` below
#' `getOption("recurSurvTests.min_nu", 20)`. In the package's
#' subject-count x gap-count null grid (2,000 replicates per cell) the
#' jackknife reference was within 4.4-6.0% in every cell with median
#' `nu_hat >= 20`, and outside that range in 5 of 7 cells below it (too
#' conservative with 3 vs 9 subjects, 7.2-7.6% with 28-60 subjects and 20 gaps
#' each); the permutation reference held in every cell.
#'
#' @param nu The effective degrees of freedom.
#' @param inference The resolved `inference` argument.
#' @keywords internal
#' @noRd
.inference_nu_check <- function(nu, inference) {
  min_nu <- getOption("recurSurvTests.min_nu", 20)
  if (inference %in% c("jackknife_df", "hc0_df") && length(nu) == 1L &&
      is.finite(nu) && nu < min_nu) {
    warning(structure(
      class = c("recurSurvTests_inference_warning", "warning", "condition"),
      list(message = paste0(
        "Effective degrees of freedom nu_hat = ", format(signif(nu, 3)),
        " (< ", min_nu, "): a few subjects dominate the variance and the ",
        "F/t reference can be too liberal or too conservative; consider ",
        "inference = \"permutation\". Set options(recurSurvTests.min_nu = 0) ",
        "to silence."), call = sys.call(-1))
    ))
  }
  invisible(NULL)
}

#' Evaluate an expression, muffling the package's sample-size warnings
#' @keywords internal
#' @noRd
.quiet_size_check <- function(expr) {
  withCallingHandlers(expr, recurSurvTests_inference_warning = function(w) {
    invokeRestart("muffleWarning")
  })
}

#' Format p-values for printing: below 0.001 as "<0.001", otherwise
#' `digits` significant digits in fixed notation.
#' @noRd
.fmt_p <- function(p, digits = 3L) {
  p <- as.numeric(p)
  out <- trimws(formatC(p, digits = max(1L, as.integer(digits)), format = "fg"))
  out[!is.na(p) & p < 0.001] <- "<0.001"
  out[is.na(p)] <- "NA"
  out
}

#' Replace p-value columns of a table by formatted text (see `.fmt_p()`).
#' @noRd
.fmt_p_cols <- function(tab, digits = 3L) {
  tab <- as.data.frame(tab, check.names = FALSE, stringsAsFactors = FALSE)
  for (j in grep("^p[._]value$", names(tab))) tab[[j]] <- .fmt_p(tab[[j]], digits)
  tab
}
