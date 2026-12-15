# Aggregate the WRS null diagnostic (six tasks; one row per replicate and rho).
result_dir <- Sys.getenv("WC_K_DIAGNOSTIC_OUTDIR",
                         file.path("data-raw", "wc-logrank-k-diagnostics", "results"))
n_tasks <- 6L
pattern <- sprintf("^task-[0-9]+-of-%02d[.]rds$", n_tasks)
files <- sort(list.files(result_dir, pattern = pattern, full.names = TRUE))
allow_partial <- Sys.getenv("WC_K_DIAGNOSTIC_ALLOW_PARTIAL") == "true"
if (length(files) != n_tasks && !allow_partial) {
  stop("Expected all ", n_tasks, " diagnostic task files")
}
objects <- lapply(files, readRDS)
ids <- vapply(objects, function(x) x$settings$task_id, integer(1))
if (anyDuplicated(ids)) stop("Duplicate task IDs")
raw <- do.call(rbind, lapply(objects, `[[`, "raw"))
alpha <- objects[[1]]$settings$alpha
methods <- c(chisq = "p_chisq", f_n_minus_q = "p_f", hc0_df = "p_hc0_df",
             jackknife_df = "p_jackknife_df", permutation = "p_permutation",
             plain_permutation = "p_plain_permutation")
summary <- do.call(rbind, lapply(split(raw, list(raw$design, raw$rho), drop = TRUE),
  function(x) {
    do.call(rbind, lapply(names(methods), function(m) {
      p <- x[[methods[[m]]]]
      p <- p[!is.na(p)]
      if (!length(p)) return(NULL)
      k <- sum(p < alpha)
      n <- length(p)
      ci <- stats::binom.test(k, n)$conf.int
      data.frame(
        design = x$design[1], rho = x$rho[1], n_total = x$n_total[1],
        method = m, n_sim = n, size = k / n,
        mc_se = sqrt((k / n) * (1 - k / n) / n),
        ci_low = ci[1], ci_high = ci[2],
        p_nominal = stats::binom.test(k, n, p = alpha)$p.value,
        median_nu_hc0 = stats::median(x$nu_hc0),
        median_nu_jackknife = stats::median(x$nu_jackknife),
        median_kurtosis_psi = stats::median(x$kurtosis_psi)
      )
    }))
  }))
rownames(summary) <- NULL
saveRDS(list(summary = summary, raw = raw),
        file.path(dirname(result_dir), "results.rds"))
utils::write.csv(summary, file.path(dirname(result_dir), "results.csv"),
                 row.names = FALSE)
print(summary)
