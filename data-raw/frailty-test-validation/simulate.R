# Size and power of gap_frailty_test() (renewal-null simulation) against the
# subject-bootstrap wc_psh_contrast_test(), on the PSG-shaped generator.
# Run from the package root:  Rscript data-raw/frailty-test-validation/simulate.R
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("data-raw/exploratory/small-sample/gen.R")
source("data-raw/sim-progress.R")
reps <- as.integer(Sys.getenv("REPS", "500"))
B <- as.integer(Sys.getenv("BOOT", "199"))
cores <- as.integer(Sys.getenv("CORES", max(1, parallel::detectCores() - 2)))
sim_header("frailty-test-validation", list(reps = reps, B = B, cores = cores))
designs <- expand.grid(
  n = c(20, 60),
  scenario = c("null_iid", "frailty_0.3", "frailty_0.55", "serial_no_frailty"),
  stringsAsFactors = FALSE
)
par_of <- function(s) switch(s,
  null_iid = list(frail_sd = 0, stay = .5),
  frailty_0.3 = list(frail_sd = .3, stay = .5),
  frailty_0.55 = list(frail_sd = .55, stay = .5),
  serial_no_frailty = list(frail_sd = 0, stay = .85))
one <- function(r, n, scenario) {
  set.seed(1e5 + r + 1000 * n)
  d <- do.call(simulate, c(list(n = c(A = n)), par_of(scenario)))
  ft <- gap_frailty_test(d, episode = "episode", B = B)$results
  pc <- wc_psh_contrast_test(d, episode = "episode", B = B)$results
  c(p_over = ft$p.value[1], p_area = ft$p.value[2],
    p_boot = pc$p.value[1], p_jack_t = pc$p.value_jackknife_t[1])
}
out <- do.call(rbind, lapply(seq_len(nrow(designs)), function(k) {
  n <- designs$n[k]; s <- designs$scenario[k]
  t0 <- Sys.time()
  ps <- do.call(rbind, sim_ok(sim_lapply(seq_len(reps), one, n = n,
    scenario = s, cores = cores, label = sprintf("%s n=%d", s, n),
    checkpoint = sprintf("data-raw/frailty-test-validation/checkpoints/%s-n%d-reps%d-B%d.rds",
                         s, n, reps, B))))
  res <- data.frame(n = n, scenario = s, reps = nrow(ps),
                    t(colMeans(ps <= 0.05, na.rm = TRUE)))
  message(sprintf("%s n=%d done in %.1f min", s, n,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  print(res); res
}))
dir.create("data-raw/frailty-test-validation", showWarnings = FALSE)
write.csv(out, "data-raw/frailty-test-validation/results-summary.csv",
          row.names = FALSE)
print(out)
