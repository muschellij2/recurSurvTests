# Shared progress / checkpoint helper for the data-raw simulation scripts.
#
# sim_lapply() is a drop-in for parallel::mclapply() that
#   * runs the replicates in chunks (default ~20 chunks, at least 2 per core),
#   * after each chunk prints one timestamped line to stdout, e.g.
#       [2026-12-16 14:02:11] ph: 480/2000 (24.0%) elapsed 31.2 min, ETA 98.8 min, 0 errors
#     and flushes, so `tail -f data-raw/slurm-logs/<job>.out` shows progress;
#   * optionally saves the completed results to an .rds checkpoint after every
#     chunk and, when the script is re-run with the same checkpoint path and
#     length, resumes from where it stopped (a TIMEOUT then loses at most one chunk).
#
# Errors inside FUN are returned as "try-error" objects (as mclapply does) and
# counted in the progress line; callers drop them with sim_ok() or record them.
# (A NULL result is passed through unchanged, so FUN may return NULL on purpose.)
#
# Environment variables (all optional):
#   SIM_CHUNKS      number of chunks (default 20)
#   SIM_CHECKPOINT  "false" disables checkpointing even when a path is given
#   SIM_KEEP_CHECKPOINT  "true" keeps the checkpoint file after a clean finish

sim_log <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), ..., "\n", sep = "")
  flush(stdout())
  invisible(NULL)
}

sim_lapply <- function(X, FUN, ..., cores = 1L, label = "sim",
                       checkpoint = NULL,
                       chunks = as.integer(Sys.getenv("SIM_CHUNKS", "20"))) {
  n <- length(X)
  if (identical(Sys.getenv("SIM_CHECKPOINT"), "false")) checkpoint <- NULL
  out <- vector("list", n)
  done <- logical(n)
  if (!is.null(checkpoint) && file.exists(checkpoint)) {
    ck <- readRDS(checkpoint)
    if (identical(ck$n, n) && identical(ck$label, label)) {
      out <- ck$out
      done <- ck$done
      sim_log(label, ": resuming from checkpoint ", checkpoint, " with ",
              sum(done), "/", n, " done")
    } else {
      sim_log(label, ": ignoring checkpoint ", checkpoint,
              " (different label or length)")
    }
  }
  todo <- which(!done)
  size <- max(1L, as.integer(cores) * 2L, ceiling(length(todo) / max(1L, chunks)))
  groups <- split(todo, ceiling(seq_along(todo) / size))
  t0 <- Sys.time()
  n_start <- sum(done)
  sim_log(label, ": ", length(todo), " of ", n, " replicates to run on ",
          cores, " core(s) in ", length(groups), " chunk(s)")
  for (g in groups) {
    # try() per replicate, so one error does not spoil a whole prescheduled job.
    res <- parallel::mclapply(X[g], function(x, ...) try(FUN(x, ...), silent = TRUE),
                              ..., mc.cores = cores, mc.preschedule = TRUE)
    out[g] <- res
    done[g] <- TRUE
    k <- sum(done)
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    rate <- el / max(1, k - n_start)
    n_err <- sum(vapply(out[done], inherits, logical(1), "try-error"))
    sim_log(sprintf("%s: %d/%d (%.1f%%) elapsed %.1f min, ETA %.1f min, %d error(s)",
                    label, k, n, 100 * k / n, el, rate * (n - k), n_err))
    if (!is.null(checkpoint)) {
      dir.create(dirname(checkpoint), showWarnings = FALSE, recursive = TRUE)
      tmp <- paste0(checkpoint, ".tmp")
      saveRDS(list(label = label, n = n, out = out, done = done), tmp)
      file.rename(tmp, checkpoint)
    }
  }
  if (!is.null(checkpoint) && file.exists(checkpoint) &&
      !identical(Sys.getenv("SIM_KEEP_CHECKPOINT"), "true")) {
    unlink(checkpoint)
  }
  errs <- vapply(out, inherits, logical(1), "try-error")
  if (any(errs)) {
    sim_log(label, ": ", sum(errs), " replicate(s) failed; first error: ",
            conditionMessage(attr(out[[which(errs)[1]]], "condition") %||%
                               simpleError(as.character(out[[which(errs)[1]]]))))
  }
  out
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Print R / package / host details once at the top of a run.
sim_header <- function(script, settings = list()) {
  sim_log("start ", script, " on ", Sys.info()[["nodename"]],
          ", R ", as.character(getRversion()),
          ", job ", Sys.getenv("SLURM_JOB_ID", "-"),
          " task ", Sys.getenv("SLURM_ARRAY_TASK_ID", "-"))
  if (length(settings)) {
    sim_log("settings: ", paste(names(settings), unlist(settings), sep = "=",
                                collapse = ", "))
  }
}

# Keep the successful results (drop try-error objects and NULLs).
sim_ok <- function(x) Filter(function(z) !is.null(z) && !inherits(z, "try-error"), x)
