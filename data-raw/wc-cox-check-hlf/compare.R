# Compare the replication with the published Tables 1 and 2 of Huang, Luo and
# Follmann (2011). Run from the package root after simulate.R.
d <- "data-raw/wc-cox-check-hlf"
ours <- read.csv(file.path(d, "results-1000-1000-summary.csv"))
pub <- read.csv(file.path(d, "hlf2011-published.csv"))
m <- merge(pub, ours, by = c("model", "n", "rho"))
m$diff_prop <- m$rej_prop - m$prop_pub
m$diff_lwy <- m$rej_lwy - m$lwy_pub
m$z_prop <- m$diff_prop / sqrt(m$prop_pub * (1 - m$prop_pub) / 1000 +
                                 m$se_prop^2)
m$z_lwy <- m$diff_lwy / sqrt(m$lwy_pub * (1 - m$lwy_pub) / 1000 +
                               m$se_lwy^2)
m$gain_ours <- m$rej_prop - m$rej_lwy
m$gain_pub <- m$prop_pub - m$lwy_pub
out <- m[, c("model", "n", "rho", "mbar_pub", "mbar", "prop_pub", "rej_prop",
             "lwy_pub", "rej_lwy", "diff_prop", "diff_lwy", "z_prop", "z_lwy",
             "gain_pub", "gain_ours")]
out <- out[order(out$model, out$n, out$rho), ]
write.csv(out, file.path(d, "comparison-with-published.csv"), row.names = FALSE)
cat("Null cells (t1a, t2a): max |diff| proposed =",
    max(abs(out$diff_prop[out$model %in% c("t1a", "t2a")])), "\n")
by_tab <- split(out, paste(substr(out$model, 1, 2), out$n))
print(do.call(rbind, lapply(by_tab, function(x) {
  x <- x[!x$model %in% c("t1a", "t2a"), ]
  c(mean_diff_prop = mean(x$diff_prop), mean_diff_lwy = mean(x$diff_lwy),
    mean_gain_pub = mean(x$gain_pub), mean_gain_ours = mean(x$gain_ours))
})), digits = 3)
summ <- do.call(rbind, lapply(names(by_tab), function(k) {
  x <- by_tab[[k]]
  alt <- x[!x$model %in% c("t1a", "t2a"), ]
  nul <- x[x$model %in% c("t1a", "t2a"), ]
  data.frame(
    table = substr(k, 2, 2), n = as.integer(sub(".* ", "", k)),
    null_prop_pub_min = min(nul$prop_pub), null_prop_pub_max = max(nul$prop_pub),
    null_prop_min = min(nul$rej_prop), null_prop_max = max(nul$rej_prop),
    alt_mean_diff_prop = mean(alt$diff_prop),
    alt_mean_diff_lwy = mean(alt$diff_lwy),
    alt_max_abs_diff_prop = max(abs(alt$diff_prop)),
    alt_mean_gain_pub = mean(alt$gain_pub),
    alt_mean_gain_ours = mean(alt$gain_ours)
  )
}))
write.csv(summ, file.path(d, "comparison-summary.csv"), row.names = FALSE)
print(summ, digits = 3)
