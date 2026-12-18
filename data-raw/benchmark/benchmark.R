# Benchmark interface: run any method on the exact data sets behind the
# package's committed simulation results, and compare in one long format.
#
#   source("data-raw/benchmark/benchmark.R")   # from the package root
#   names(benchmark_studies)
#   d <- benchmark_data("cure", cell = "null20_n100", rep = 1)
#   attr(d, "truth")$null
#
#   my_test <- function(data, cell) {
#     c(p.value = survival::survdiff(survival::Surv(gap, status) ~ arm,
#                                    data = data)$pvalue)
#   }
#   mine <- run_benchmark("cure", list(naive_pooled_logrank = my_test),
#                         reps = 200, cores = 4)
#   ours <- existing_results("cure")
#   summarise_benchmark(rbind(mine, ours[ours$rep <= 200, ]))
#
# Method interface: function(data, cell) returning a named numeric vector, one
# element per quantity, e.g. c(p.value = 0.03) or
# c(estimate = 0.4, std.error = 0.1, p.value = 0.002). `cell` is the one-row
# design cell (parameters plus `cell`, the cell label); the truth is
# attr(data, "truth"). Each method is called with the random seed set to
# study$seed + 1e6 * k + r + 5e5, so its result does not depend on which
# other methods run or in what order.
#
# Long format (one row per study x cell x rep x method x quantity):
#   study, cell, rep, method, quantity, value
# Quantity conventions: "p.value" (summarised as % rejected at alpha),
# "estimate", "std.error", "error_*" (estimate minus truth), "cover_*"
# (0/1 interval coverage); anything else is summarised by its mean.

if (!exists("sim_cure", mode = "function")) {
  source(file.path("data-raw", "benchmark", "generators.R"))
}
if (!exists("benchmark_studies")) {
  source(file.path("data-raw", "benchmark", "registry.R"))
}

.bm_study <- function(study) {
  if (!study %in% names(benchmark_studies)) {
    stop("Unknown study '", study, "'. Available: ",
         paste(names(benchmark_studies), collapse = ", "))
  }
  benchmark_studies[[study]]
}

.bm_cell_index <- function(s, cell) {
  if (is.numeric(cell)) return(as.integer(cell))
  k <- match(cell, s$cells$cell)
  if (anyNA(k)) stop("Unknown cell(s): ", paste(cell[is.na(k)], collapse = ", "))
  k
}

#' One benchmark data set: cell (label or row number) and replicate r.
benchmark_data <- function(study, cell, rep) {
  s <- .bm_study(study)
  k <- .bm_cell_index(s, cell)
  set.seed(s$seed + 1e6 * k + rep)
  s$generate(s$cells[k, ])
}

#' Run methods on the benchmark data sets.
#' @param methods Named list of functions(data, cell).
#' @param cells Cell labels or row numbers (default: all).
#' @param reps Number of replicates (1..reps) or a vector of replicate ids
#'   (default: the committed number).
#' @param cores Parallel workers (forked; use 1 on Windows).
run_benchmark <- function(study, methods, cells = NULL, reps = NULL,
                          cores = 1L) {
  s <- .bm_study(study)
  if (!is.list(methods) || is.null(names(methods)) || any(names(methods) == "")) {
    stop("methods must be a named list of functions(data, cell)")
  }
  ks <- if (is.null(cells)) seq_len(nrow(s$cells)) else .bm_cell_index(s, cells)
  rr <- if (is.null(reps)) seq_len(s$reps) else if (length(reps) == 1L)
    seq_len(reps) else as.integer(reps)
  jobs <- expand.grid(r = rr, k = ks)
  one <- function(j) {
    k <- jobs$k[j]
    r <- jobs$r[j]
    cell <- s$cells[k, ]
    set.seed(s$seed + 1e6 * k + r)
    d <- s$generate(cell)
    out <- lapply(names(methods), function(m) {
      set.seed(s$seed + 1e6 * k + r + 5e5)
      v <- tryCatch(methods[[m]](d, cell), error = function(e) {
        structure(NA_real_, names = "error", message = conditionMessage(e))
      })
      if (is.null(names(v)) || any(names(v) == "")) {
        stop("Method '", m, "' must return a named numeric vector")
      }
      data.frame(study = study, cell = cell$cell, rep = r, method = m,
                 quantity = names(v), value = as.numeric(v),
                 stringsAsFactors = FALSE)
    })
    do.call(rbind, out)
  }
  res <- if (cores > 1L) {
    parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = cores)
  } else {
    lapply(seq_len(nrow(jobs)), one)
  }
  bad <- vapply(res, inherits, logical(1), "try-error")
  if (any(bad)) stop("Failed jobs: ", sum(bad), "; first: ", res[bad][[1]])
  out <- do.call(rbind, res)
  rownames(out) <- NULL
  out
}

#' The package's own committed results for a study, in the long format.
existing_results <- function(study) {
  s <- .bm_study(study)
  if (!file.exists(s$raw)) {
    message("No committed results yet for '", study, "' (", s$raw, ").")
    return(NULL)
  }
  raw <- readRDS(s$raw)
  cols <- intersect(names(s$columns), names(raw))
  out <- do.call(rbind, lapply(cols, function(cn) {
    data.frame(study = study, cell = raw$cell, rep = as.integer(raw$rep),
               method = s$columns[[cn]][1], quantity = s$columns[[cn]][2],
               value = as.numeric(raw[[cn]]), stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

#' Summarise long results per study, cell, method and quantity.
#' p.value: % rejected at alpha with its Monte Carlo SE; cover_*: % covered;
#' everything else: mean and Monte Carlo SE. Cell parameters are appended.
summarise_benchmark <- function(long, alpha = 0.05) {
  key <- interaction(long$study, long$cell, long$method, long$quantity,
                     drop = TRUE, lex.order = TRUE)
  out <- do.call(rbind, lapply(split(long, key), function(z) {
    v <- z$value[is.finite(z$value)]
    q <- z$quantity[1]
    if (q == "p.value") {
      p <- mean(v <= alpha)
      val <- 100 * p
      se <- 100 * sqrt(p * (1 - p) / length(v))
      stat <- "pct_rejected"
    } else if (startsWith(q, "cover_")) {
      p <- mean(v)
      val <- 100 * p
      se <- 100 * sqrt(p * (1 - p) / length(v))
      stat <- "pct_covered"
    } else {
      val <- mean(v)
      se <- stats::sd(v) / sqrt(length(v))
      stat <- "mean"
    }
    data.frame(study = z$study[1], cell = z$cell[1], method = z$method[1],
               quantity = q, statistic = stat, n = length(v),
               n_missing = nrow(z) - length(v), value = val, mc_se = se,
               stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  params <- do.call(rbind, lapply(names(benchmark_studies), function(st) {
    cl <- benchmark_studies[[st]]$cells
    data.frame(study = st, cell = cl$cell,
               design = apply(cl[setdiff(names(cl), "cell")], 1, function(x)
                 paste(names(x), trimws(x), sep = "=", collapse = ", ")),
               stringsAsFactors = FALSE)
  }))
  merge(out, params, by = c("study", "cell"), all.x = TRUE, sort = FALSE)
}
