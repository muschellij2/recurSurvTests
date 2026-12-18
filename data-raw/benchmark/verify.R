# Check that the benchmark regenerates the data sets behind the committed
# results. Run from the package root:
#   Rscript data-raw/benchmark/verify.R
# 1. For every registered study, the benchmark generator returns the same
#    data set as the study script's own generator (identical()).
# 2. Where committed results exist, re-running the package method on the
#    regenerated data reproduces the committed p-value or estimate.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0,
        recurSurvTests.perm_warn_n = Inf)
source("data-raw/benchmark/benchmark.R")

## Load a study script's definitions (everything before its run section)
script_env <- function(path, stop_at) {
  src <- readLines(path)
  end <- grep(stop_at, src)[1] - 1L
  env <- new.env()
  eval(parse(text = src[seq_len(end)]), envir = env)
  env
}
stop_pattern <- "^if \\(identical\\(Sys.getenv\\(\"WC_PILOT\"\\)"
script_gen <- list(
  cure = function(e, g) e$gen_data(g),
  dropout = function(e, g) rbind(e$gen_arm(g$n, g$alpha_a, 1, "A", 0L),
                                 e$gen_arm(g$n, g$alpha_b, g$mult_b, "B", g$n)),
  crossing = function(e, g) e$gen_data(g),
  rcif_causes = function(e, g) e$gen_data(g)
)

fails <- 0L
for (st in names(benchmark_studies)) {
  s <- benchmark_studies[[st]]
  e <- script_env(s$script, stop_pattern)
  stopifnot(identical(e$cells$cell, s$cells$cell), identical(e$seed, s$seed))
  ks <- unique(c(1L, nrow(s$cells), sample(nrow(s$cells), 2)))
  for (k in ks) for (r in c(1L, 7L)) {
    set.seed(s$seed + 1e6 * k + r)
    a <- script_gen[[st]](e, s$cells[k, ])
    b <- benchmark_data(st, k, r)
    attr(b, "truth") <- NULL
    if (!identical(a, b)) {
      fails <- fails + 1L
      cat("MISMATCH data:", st, s$cells$cell[k], "rep", r, "\n")
    }
  }
  cat(sprintf("%-12s data sets identical to the study script (%d cells x 2 reps)\n",
              st, length(ks)))
}

## Re-run deterministic package methods and compare with committed values
check_rerun <- function(study, method_name, fun, n = 6L) {
  ex <- existing_results(study)
  if (is.null(ex)) return(invisible())
  ex <- ex[ex$method == method_name & ex$quantity == "p.value", ]
  ex <- ex[sample(nrow(ex), n), ]
  for (i in seq_len(nrow(ex))) {
    d <- benchmark_data(study, ex$cell[i], ex$rep[i])
    v <- fun(d)
    if (!isTRUE(all.equal(v, ex$value[i], tolerance = 1e-10))) {
      fails <<- fails + 1L
      cat("MISMATCH rerun:", study, ex$cell[i], ex$rep[i], v, ex$value[i], "\n")
    }
  }
  cat(sprintf("%-12s %s reproduced on %d random committed replicates\n",
              study, method_name, n))
}
set.seed(1)
check_rerun("cure", "wc_logrank_asymptotic_rho0", function(d)
  wc_logrank(d, "arm", episode = "episode", rho = 0,
             inference = "asymptotic")$p.value)
check_rerun("dropout", "wc_logrank_jackknife_rho0", function(d)
  wc_logrank(d, "arm", episode = "episode", rho = 0)$p.value)
check_rerun("crossing", "wc_logrank_jackknife_rho1", function(d)
  wc_logrank(d, "arm", episode = "episode", rho = 1)$p.value)
## rcif_causes: both committed p-values depend on bootstrap draws made in the
## study's own RNG sequence, so only the data sets are checked (above).

if (fails) stop(fails, " check(s) failed")
cat("All benchmark checks passed.\n")
