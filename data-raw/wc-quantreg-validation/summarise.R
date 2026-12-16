# Summary of the wc_quantreg() validation. Non-finite point estimates (fits
# where the crq solution path does not reach tau) are counted and excluded
# from bias and SD. Re-summarise saved results without re-running:
#   Rscript data-raw/wc-quantreg-validation/summarise.R
wcq_summarise <- function(res) {
  out <- do.call(rbind, lapply(split(res, list(res$n, res$tau)), function(s) {
    f <- is.finite(s$wc)
    data.frame(
      n = s$n[1], tau = s$tau[1], truth = s$truth[1], reps = nrow(s),
      n_nonfinite = sum(!f),
      wc_bias = mean(s$wc[f] - s$truth[f]), wc_sd = stats::sd(s$wc[f]),
      mean_boot_se = mean(s$se[is.finite(s$se)]),
      coverage = mean(s$lo <= s$truth & s$truth <= s$hi, na.rm = TRUE),
      unweighted_bias = mean(s$unweighted - s$truth, na.rm = TRUE),
      unweighted_sd = stats::sd(s$unweighted, na.rm = TRUE))
  }))
  rownames(out) <- NULL
  out
}
if (sys.nframe() == 0L) {
  res <- readRDS("data-raw/wc-quantreg-validation/results-raw.rds")
  summ <- wcq_summarise(res)
  utils::write.csv(summ, "data-raw/wc-quantreg-validation/results-summary.csv",
                   row.names = FALSE)
  print(summ, digits = 3)
}
