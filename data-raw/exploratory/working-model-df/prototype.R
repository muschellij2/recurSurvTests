# Prototype: working-model effective df for the jackknife_df reference
# (docs/jackknife-theory.md, Section 5 "Precedent"). Two-group case (q = 1).
#
# The empirical nu_hat plugs in fourth moments of the subject scores, which
# are noisy and correlated with G. A working-model nu replaces them by
# model-based per-subject variances s_i and uses the Gaussian Satterthwaite
# df  nu = (sum s_i)^2 / sum s_i^2  (a Kish effective number of subjects):
#   poisson  : s_i = sum_t w_t^2 (Z_i - e_t)^2 (1/m_i*) R_i(t) dLambda_t
#              (independent gaps; predictable variation of psi_i)
#   cluster  : s_i = (sum_t w_t (Z_i - e_t) R_i(t) dLambda_t)^2
#              (gaps fully dependent within subject; squared compensator)
# Both are label-dependent only through Z and are cheap.
#
# Run from the package root:
#   CORES=8 REPS=2000 Rscript data-raw/exploratory/working-model-df/prototype.R
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("data-raw/exploratory/small-sample/gen.R")
source("data-raw/sim-progress.R")
options(recurSurvTests.min_arm = 0, recurSurvTests.perm_warn_n = Inf,
        recurSurvTests.min_nu = 0)
reps <- as.integer(Sys.getenv("REPS", "1000"))
cores <- as.integer(Sys.getenv("CORES", "4"))

wm_test <- function(d, rho) {
  recs <- .subject_records(d, "id", "gap", "status", group = "arm")
  grp <- vapply(recs, function(r) as.character(r$group), "")
  lev <- unique(grp)
  Z <- matrix(as.numeric(grp == lev[2]), ncol = 1)
  tt <- .event_grid(recs, Inf)
  cc <- .wrs_components(recs, tt)
  st <- .wrs_setup(cc, rho)
  n <- st$n
  psi <- .wrs_psi(cc, st, Z)
  G <- mean(psi)
  Gj <- .wrs_jackknife(cc, Z, rho)
  cm <- sqrt((n - 1) / n) * (Gj[, 1] - mean(Gj[, 1]))
  VJ <- sum(cm^2)
  e <- as.vector(crossprod(cc$R_i, Z) / st$risk); e[!is.finite(e)] <- 0
  wt <- 1 / vapply(recs, `[[`, numeric(1), "mstar")
  D <- outer(Z[, 1], e, "-")                       # n x T, Z_i - e_t
  lam <- rep(st$dl, each = n)
  s_p <- rowSums(rep(st$w^2, each = n) * D^2 * wt * cc$R_i * lam)
  s_c <- rowSums(rep(st$w, each = n) * D * cc$R_i * lam)^2
  kish <- function(s) sum(s)^2 / sum(s^2)
  nu_emp <- .effective_df(matrix(cm, ncol = 1), matrix(VJ))
  tstat <- G / sqrt(VJ)
  pt2 <- function(nu) 2 * stats::pt(abs(tstat), max(nu, 1.5), lower.tail = FALSE)
  c(p_emp = pt2(nu_emp), p_pois = pt2(kish(s_p)), p_clus = pt2(kish(s_c)),
    p_min = pt2(min(nu_emp, kish(s_c))),
    nu_emp = nu_emp, nu_pois = kish(s_p), nu_clus = kish(s_c))
}

cells <- list(
  n028_m020_r0 = list(n = 28, m = 20, rho = 0),
  n060_m020_r0 = list(n = 60, m = 20, rho = 0),
  n136_m020_r0 = list(n = 136, m = 20, rho = 0),
  n012_m200_r0 = list(n = 12, m = 200, rho = 0),
  n028_m200_r0 = list(n = 28, m = 200, rho = 0),
  n060_m200_r1 = list(n = 60, m = 200, rho = 1),
  bf_7v21_rev  = list(bf = TRUE, rho = 0)
)
set.seed(20261216)
rate <- nrow(simulate(n = c(A = 400))) / 400 / 420
gen_cell <- function(cl) {
  win <- c(360, 480) * cl$m / (rate * 420)
  simulate(n = c(A = cl$n / 4, B = 3 * cl$n / 4), win = list(A = win, B = win))
}
out <- do.call(rbind, lapply(names(cells), function(nm) {
  cl <- cells[[nm]]
  if (isTRUE(cl$bf)) {
    source("data-raw/wc-compare-validation/gen.R", local = TRUE)
    gen <- function() simulate(n = c(A = 7, B = 21), frail = c(A = .9, B = .3),
                               within = c(A = .4, B = sqrt(.9^2 + .4^2 - .3^2)),
                               renewal = TRUE)
  } else {
    gen <- function() gen_cell(cl)
  }
  res <- sim_ok(sim_lapply(seq_len(reps), function(r) {
    set.seed(1e6 * match(nm, names(cells)) + r)
    wm_test(gen(), cl$rho)
  }, cores = cores, label = nm))
  m <- do.call(rbind, res)
  data.frame(cell = nm, reps = nrow(m),
             emp_pct = 100 * mean(m[, "p_emp"] < .05),
             pois_pct = 100 * mean(m[, "p_pois"] < .05),
             clus_pct = 100 * mean(m[, "p_clus"] < .05),
             min_pct = 100 * mean(m[, "p_min"] < .05),
             nu_emp = median(m[, "nu_emp"]), nu_pois = median(m[, "nu_pois"]),
             nu_clus = median(m[, "nu_clus"]))
}))
print(out, digits = 3)
write.csv(out, "data-raw/exploratory/working-model-df/results-local.csv",
          row.names = FALSE)
