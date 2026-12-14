# Summarize null calibration: rejection at 0.05 per method, plus variance-bias diagnostic
f <- list.files("data-raw/exploratory/small-sample/results", "-1000\\.rds$", full.names = TRUE)
out <- do.call(rbind, lapply(f, function(ff) {
  x <- readRDS(ff); design <- sub("-1000\\.rds$", "", basename(ff))
  do.call(rbind, lapply(split(x, x$rho), function(y) {
    pc <- grep("^p_", names(y), value = TRUE)
    rej <- sapply(pc, function(k) mean(y[[k]] < .05))
    G <- do.call(rbind, lapply(y$G, as.numeric))
    empV <- cov(G); avg <- function(col) Reduce(`+`, lapply(y[[col]], as.matrix)) / nrow(y)
    ratio <- function(col) sum(diag(avg(col))) / sum(diag(empV))
    data.frame(design, rho = y$rho[1], nrep = nrow(y), t(round(100 * rej, 2)),
      varratio_hc0 = round(ratio("V0"), 3), varratio_welch = round(ratio("Vw"), 3),
      varratio_jack = round(ratio("Vj"), 3),
      kurt_G = round(mean(scale(G[, 1])^4), 2), check.names = FALSE)
  }))
}))
names(out) <- sub("^p_", "", names(out))
print(out, row.names = FALSE)
write.csv(out, "data-raw/exploratory/small-sample/results/summary.csv", row.names = FALSE)
