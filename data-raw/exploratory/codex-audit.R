# Reproducible, small diagnostics for docs/codex-review.md. Run from package root.
suppressMessages(devtools::load_all(".", quiet = TRUE))
set.seed(20261214)
d <- do.call(rbind, lapply(1:12, function(i) {
  g <- rexp(5, rate = if (i <= 6) .4 else .3)
  data.frame(id = i, arm = if (i <= 6) "A" else "B", episode = 1:5,
             gap = g, status = c(rep(1, 4), 0))
}))
a <- wc_logrank(d, "arm", episode = "episode")
b <- wc_logrank_k(d, "arm", episode = "episode")
cat("two-group chi-square", a$chisq, b$chisq,
    "difference", a$chisq - b$chisq, "\n")
cat("mean psi minus G", mean(a$subject_influence$psi) - a$G, "\n")
cat("HC0 uncentered, centered", mean(a$subject_influence$psi^2),
    mean((a$subject_influence$psi - a$G)^2), "\n")
recs <- recurSurvTests:::.subject_records(
  recurSurvTests:::.validate_gap_data(d, "id", "gap", "status", "episode"),
  "id", "gap", "status")
tt <- sort(unique(unlist(lapply(recs, function(x) x$used_gaps))))
fit <- wc_surv(d, episode = "episode")
emp <- sapply(tt, function(t) mean(vapply(recs, function(x)
  mean(x$used_gaps > t), numeric(1))))
cat("WC/subject-curve max difference", max(abs(fit$surv - emp)), "\n")
dc <- rbind(d, data.frame(id = 13, arm = "B", episode = 1,
                          gap = 1.5, status = 0))
fc <- wc_surv(dc, episode = "episode")
rc <- recurSurvTests:::.subject_records(
  recurSurvTests:::.validate_gap_data(dc, "id", "gap", "status", "episode"),
  "id", "gap", "status")
ec <- sapply(fc$time, function(t) mean(vapply(rc, function(x)
  mean(x$used_gaps > t), numeric(1))))
cat("with censored-only subject max difference", max(abs(fc$surv - ec)), "\n")
z <- zhao_rank_test(d, "arm", episode = "episode", variance_method = "pooled_risk")
cat("Zhao W/n-G, z difference", z$W / 12 - a$G, z$z - a$z, "\n")
zp <- zhao_rank_test(d, "arm", episode = "episode", test = "peto_prentice")
cat("PP first weight Zhao, WC", zp$detail$weight[1],
    wc_logrank(d, "arm", episode = "episode", rho = 1)$detail$weight[1], "\n")
