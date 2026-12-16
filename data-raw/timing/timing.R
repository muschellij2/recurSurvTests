# Wall-clock timing of wc_logrank() inference options and the comparison tests
# (999 permutations) on the PSG-shaped generator, two equal arms.
# Run from the package root: Rscript data-raw/timing/timing.R
# Output: data-raw/timing/results.csv (machine-specific; record the machine).
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("data-raw/exploratory/small-sample/gen.R")
set.seed(1)
options(recurSurvTests.min_arm = 0, recurSurvTests.perm_warn_n = Inf)
cat("machine:", Sys.info()[["nodename"]], R.version.string, "cores:", parallel::detectCores(), "\n")
tm <- function(expr) { t0 <- proc.time()[["elapsed"]]; force(expr); proc.time()[["elapsed"]] - t0 }
res <- list()
for (n in c(50, 100, 200, 400, 800, 1600)) {
  d <- simulate(n = c(A = n/2, B = n/2))
  r <- c(n = n, gaps = nrow(d),
    asym = tm(wc_logrank(d, "arm", episode = "episode", inference = "asymptotic")),
    jk = tm(wc_logrank(d, "arm", episode = "episode", inference = "jackknife_df")),
    perm999 = tm(wc_logrank(d, "arm", episode = "episode", inference = "permutation", B = 999)),
    fh_perm999 = if (n <= 800) tm(wc_fh_test(d, "arm", episode = "episode", B = 999)) else NA,
    maxcombo999 = if (n <= 800) tm(wc_maxcombo_test(d, "arm", episode = "episode", B = 999)) else NA,
    curve999 = if (n <= 800) tm(wc_curve_test(d, "arm", episode = "episode", B = 999)) else NA,
    rmst999 = if (n <= 800) tm(wc_rmst_test(d, "arm", tau = 10, episode = "episode", B = 999)) else NA)
  print(r); res[[length(res)+1]] <- r
}
write.csv(do.call(rbind, res), "data-raw/timing/results.csv", row.names = FALSE)
