# Fast weighted-risk-set (WRS) engine for exploratory calibration work.
# Exploratory only: checked against wc_logrank_k() in check-engine.R.
# Input: long gap data with id, gap, status, group (constant within id),
# rows ordered by episode within id; final row is the censored gap.

wrs_prep <- function(d, id = "id", gap = "gap", status = "status", group = "arm",
                     tau = Inf) {
  d <- d[order(d[[id]]), ]
  ids <- d[[id]]
  # m = rows per subject; used gaps are the first m* = max(1, m - 1)
  m <- as.vector(table(factor(ids, levels = unique(ids))))
  sid <- rep(seq_along(m), m)
  pos <- sequence(m)
  mstar <- ifelse(m == 1, 1L, m - 1L)
  used <- pos <= mstar[sid]
  g <- d[[gap]][used]; st <- d[[status]][used]; s <- sid[used]
  w <- 1 / mstar[s]
  tt <- sort(unique(g[st == 1 & g <= tau]))
  n <- length(m); nt <- length(tt)
  # risk: gaps >= t  -> index of first grid time > g
  k_risk <- findInterval(g, tt)          # number of grid times <= g
  # dN at grid time exactly equal to g (event)
  k_ev <- match(g, tt)
  R <- matrix(0, n, nt + 1)
  # each gap contributes w to R at grid indices 1..k_risk: accumulate then cumsum backwards
  agg <- stats::aggregate(w, by = list(s = s, k = k_risk), FUN = sum)
  R[cbind(agg$s, agg$k + 1)] <- agg$x
  # R_i(t_j) = sum of weights of gaps with k_risk >= j  -> reverse cumsum over columns 2..nt+1
  Rc <- t(apply(R[, -1, drop = FALSE], 1, function(x) rev(cumsum(rev(x)))))
  if (nt == 1) Rc <- matrix(Rc, ncol = 1)
  dN <- matrix(0, n, nt)
  ev <- st == 1 & !is.na(k_ev)
  if (any(ev)) {
    agg2 <- stats::aggregate(w[ev], by = list(s = s[ev], k = k_ev[ev]), FUN = sum)
    dN[cbind(agg2$s, agg2$k)] <- agg2$x
  }
  grp <- as.character(d[[group]][!duplicated(ids)])
  list(R = Rc, dN = dN, grp = grp, tt = tt, m = m)
}

# Score vector and subject influence matrix for K-1 contrasts (first level = reference)
wrs_score <- function(p, rho = 0, lev = unique(p$grp)) {
  R <- p$R; dN <- p$dN
  Rt <- colSums(R); dNt <- colSums(dN); dl <- ifelse(Rt > 0, dNt / Rt, 0)
  sl <- c(1, utils::head(cumprod(pmax(0, 1 - dl)), -1)); w <- sl^rho
  Z <- sapply(lev[-1], function(l) as.numeric(p$grp == l))
  if (is.null(dim(Z))) Z <- matrix(Z, ncol = 1)
  n <- nrow(R); K1 <- ncol(Z)
  psi <- matrix(0, n, K1)
  dM <- dN - sweep(R, 2, dl, "*")
  for (k in seq_len(K1)) {
    e <- colSums(R * Z[, k]) / Rt; e[!is.finite(e)] <- 0
    psi[, k] <- rowSums(sweep(dM, 2, w, "*") * (Z[, k] - matrix(e, n, length(e), byrow = TRUE)))
  }
  list(G = colMeans(psi), psi = psi, Z = Z, n = n)
}
