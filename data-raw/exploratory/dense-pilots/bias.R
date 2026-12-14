set.seed(2)
sim <- function(persist, n=4000, C=480, sd=1.1, sc=c(.55,1.8), base=3.6){
  lapply(1:n, function(i){ st <- rbinom(1,1,.5); tot <- 0; g <- c()
    repeat{ y <- rlnorm(1, log(base*sc[st+1]), sd); if (tot+y>=C) break; g <- c(g,y); tot <- tot+y
      if (runif(1) > persist) st <- 1-st }
    g })
}
truthS <- function(t, sd=1.1, sc=c(.55,1.8), base=3.6) 0.5*plnorm(t, log(base*sc[1]), sd, lower=FALSE)+0.5*plnorm(t, log(base*sc[2]), sd, lower=FALSE)
tt <- c(1,3,10,30,60)
for (p in c(.5,.85,.97,.995)) {
  g <- sim(p)
  wc <- sapply(tt, function(t) mean(sapply(g, function(y) mean(y>t))))
  pooled <- sapply(tt, function(t) mean(unlist(g)>t))
  cat(sprintf("persist=%.3f  WC-truth: %s | pooled-truth: %s\n", p, paste(sprintf("%+.3f", wc-truthS(tt)), collapse=" "), paste(sprintf("%+.3f", pooled-truthS(tt)), collapse=" ")))
}
