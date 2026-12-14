suppressMessages(devtools::load_all(".", quiet=TRUE))
set.seed(3)
# same process in both arms: bout scale drifts with time of night (longer late bouts); arms differ only in recording length
subj <- function(id, arm, C){ tot <- 0; g <- c(); repeat{ sc <- 2*(1 + 2*tot/480); y <- max(.5, ceiling(rlnorm(1, log(sc*rlnorm(1,0,.0)), .9)/.5)*.5)
  if (tot+y >= C){ g <- c(g, C-tot); break}; g <- c(g,y); tot <- tot+y }
  data.frame(id=id, arm=arm, episode=seq_along(g), gap=g, status=c(rep(1,length(g)-1),0)) }
p <- replicate(200, { d <- do.call(rbind, c(lapply(1:20, function(i) subj(i,"A", runif(1,360,420))), lapply(21:40, function(i) subj(i,"B", runif(1,440,500)))))
  wc_logrank(d, "arm", episode="episode")$p.value })
cat("rejection, same process, different recording length:", mean(p<.05), "\n")
