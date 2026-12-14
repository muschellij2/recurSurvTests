suppressMessages(devtools::load_all(".", quiet=TRUE))
set.seed(4)
mk <- function(n, m, res) do.call(rbind, lapply(1:n, function(i){ g <- rexp(m, 1/3); if(!is.null(res)) g <- pmax(res, round(g/res)*res); data.frame(id=i, arm=i%%2, episode=1:m, gap=g, status=c(rep(1,m-1),0))}))
for (res in list(0.5, NULL)) { d <- mk(100, 200, res); cat(if(is.null(res)) "continuous" else "epoch", "unique times:", length(unique(d$gap)), " sec:", system.time(wc_logrank(d,"arm",episode="episode"))[3], "\n") }
