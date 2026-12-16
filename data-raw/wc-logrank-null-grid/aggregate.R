# Combine the per-cell summaries of the subject-count x gap-count null grid.
# Run from the package root after the array finishes:
#   Rscript data-raw/wc-logrank-null-grid/aggregate.R
# Writes data-raw/wc-logrank-null-grid/results-summary.csv (committed).
# TAU_SUFFIX="-tau90" combines a truncated run into results-summary-tau90.csv.
sfx <- Sys.getenv("TAU_SUFFIX", "")
files <- list.files(file.path("data-raw", "wc-logrank-null-grid", "results"),
                    pattern = "-summary\\.csv$", full.names = TRUE)
files <- files[grepl(paste0("^n[0-9]+_m[0-9]+", sfx, "-summary\\.csv$"),
                     basename(files))]
if (!length(files)) stop("No per-cell summaries found.")
summ <- do.call(rbind, lapply(files, utils::read.csv))
summ <- summ[order(summ$rho, summ$m_target, summ$n_total), ]
utils::write.csv(summ, file.path("data-raw", "wc-logrank-null-grid",
                                 paste0("results-summary", sfx, ".csv")),
                 row.names = FALSE)
message(nrow(summ), " rows from ", length(files), " cell file(s); ",
        "expected 30 (15 cells x 2 rho).")
print(summ[, c("rho", "n_total", "m_target", "mean_gaps", "asymptotic_pct",
               "jackknife_pct", "permutation_pct", "median_nu_over_n",
               "predicted_nu_over_n")], digits = 3, row.names = FALSE)
