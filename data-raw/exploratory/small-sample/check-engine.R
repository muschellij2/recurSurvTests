suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("data-raw/exploratory/small-sample/engine.R"); source("data-raw/exploratory/small-sample/gen.R")
set.seed(1); d <- simulate()
p <- wrs_prep(d); for (rho in 0:1) {
s <- wrs_score(p, rho); V <- crossprod(s$psi) / s$n^2
a <- wc_logrank_k(d, "arm", episode = "episode", rho = rho)
cat("rho", rho, "fast chisq", drop(t(s$G) %*% solve(V) %*% s$G), " pkg", a$chisq, "\n") }
print(system.time(for (i in 1:20) wrs_score(wrs_prep(simulate()))))
print(system.time(wc_logrank_k(d, "arm", episode = "episode")))
