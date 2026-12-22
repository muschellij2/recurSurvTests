# Prototype: CR2 (Bell-McCaffrey / Pustejovsky-Tipton) variance and
# working-model Satterthwaite df for the two-group Luo-Huang WRS score
# (wc_logrank()), compared with the package's "jackknife_df" and "hc0_df"
# references. Exploratory; nothing here is used by the package.
# Derivation, diagnosis and results: data-raw/df-correction-14v14/NOTES.md.
#
# Design: the PSG-shaped null generator of data-raw/exploratory/small-sample/gen.R
# (the one behind docs/small-sample-correction.md, calib.R / calib-df.R):
# identical arms, burst/recovery states, 360-480 min windows, 30 s epochs,
# about 150 gaps per subject.
#   arms      in {14 vs 14, 7 vs 21, 28 vs 28}
#   frail_sd  in {0 (no frailty), 0.55 (docs default, moderate)}
# plus two Behrens-Fisher (non-exchangeable) null cells, 7 vs 21, from
# data-raw/wc-logrank-k-diagnostics (frailty SD 0.3 vs 0.9: "BF"; reversed,
# large spread in the small arm: "BFrev"), cells 7 and 8.
# Every replicate is analysed at rank weight rho = 0 and rho = 1 (the G-rho
# weight of wc_logrank(); it is NOT a within-subject correlation; the
# within-subject correlation here is carried by the lognormal frailty).
#
# p-value columns (two-sided, all null, so rejection rate = size):
#   p_asy      HC0 Wald, chi-square(1)                ("asymptotic")
#   p_hc0df    HC0, t(nu_hat_HC0)                     ("hc0_df")
#   p_jkdf     jackknife, t(nu_hat_JK)                ("jackknife_df", default)
#   p_cr2bm    CR2 (Poisson working model), t(nu_BM)  (prototype)
#   p_cr2bmR   CR2 (risk-proportional working model, m* ignored), t(nu_BM_R)
#   p_cr2nu    CR2 (Poisson), t(empirical nu_hat of the CR2 contributions)
#   p_jkbm     jackknife variance, t(nu_BM)           (hybrid)
#   p_fedf     fixed-fraction HC0: psi_i = (Z_i - n1/n) a_i, t(its nu_hat)
#              (candidate; equals p_pvar up to (n-1)/n when balanced)
#   p_sh<k>    partially shrunk HC0: e_t -> l_t n1/n + (1 - l_t) e_t,
#              l_t = k / (k + number at risk), k = 1, 3, 10, t(its nu_hat)
#              (candidate, 2026-12-22)
#   p_pvar     label-free permutation variance of G, chi-square(1)
#              (diagnostic: valid only for exchangeable arms)
# Diagnostics kept per replicate: G, the variances, the dfs, kurtosis of psi.
#
# Run from the package root:
#   Rscript data-raw/df-correction-14v14/prototype.R [reps] [cores]
# Pilot timing (one replicate per cell):
#   DFC_PILOT=1 Rscript data-raw/df-correction-14v14/prototype.R
# Restrict to some cells (comma-separated indices): DFC_CELLS=1,2
# Optional suffix for checkpoint/result file names: DFC_TAG=-supp
suppressPackageStartupMessages({
  pkgload::load_all(".", quiet = TRUE)
  library(parallel)
})
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)
source("data-raw/exploratory/small-sample/gen.R")  # one_subject(), simulate()

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 4000L
cores <- if (length(args) >= 2) as.integer(args[2]) else 5L
out_dir <- "data-raw/df-correction-14v14"
seed0 <- 20261222L
RNGkind("L'Ecuyer-CMRG")

# ---------------------------------------------------------------------------
# Estimator
# ---------------------------------------------------------------------------

#' CR2 variance and Bell-McCaffrey df for the two-group WRS score.
#'
#' The null fit is a weighted least-squares fit of dN_it on R_it with one free
#' coefficient dLambda_t per event time (weights 1 / R_it). Its hat matrix is
#' block-diagonal over t with (H_t)_ij = h_it = R_it / risk_t (an oblique
#' projection: dM_hat_t = (I - H_t) dM_t). The score is
#'   G = sum_i sum_t c_it r_it,  c_it = w_t (Z_i - e_t) / n,  r = dM_hat.
#' Working model: dM_it independent over (i, t) with variance phi_it.
#'   E r_it^2 = phi_it (1 - 2 h_it) + h_it^2 Phi_t,   Phi_t = sum_j phi_jt.
#' CR2 rescales each residual by A_it = sqrt(phi_it / E r_it^2) so that
#' E psi2_i^2 = E u_i^2 (u_i the score with the true martingale) exactly
#' under the working model. A_i is diagonal because residuals at different
#' times involve disjoint errors. V_CR2 = sum_i psi2_i^2 / n^2.
#' With b_it = c_it A_it, V_CR2 = eps' (sum_i p_i p_i') eps and
#'   Omega_ij = p_i' Phi p_j = sum_t b_it b_jt
#'              [delta_ij phi_it - h_jt phi_it - h_it phi_jt + h_it h_jt Phi_t],
#'   nu_BM = (tr Omega)^2 / ||Omega||_F^2   (Satterthwaite, Gaussian errors).
#' @param cc .wrs_components() output; setup .wrs_setup(); Z 0/1 vector;
#'   mstar per-subject m*; working "pois" (phi = R dLambda / m*) or "R"
#'   (phi = R dLambda).
cr2_bm <- function(cc, setup, Z, mstar, working = c("pois", "R")) {
  working <- match.arg(working)
  n <- setup$n
  R <- cc$R_i
  risk <- setup$risk
  keep <- risk > 0 & setup$dN > 0
  R <- R[, keep, drop = FALSE]
  risk <- risk[keep]
  dl <- setup$dl[keep]
  w <- setup$w[keep]
  r <- (cc$dN_i - cc$R_i * rep(setup$dl, each = n))[, keep, drop = FALSE]
  e <- colSums(R * Z) / risk
  xt <- outer(Z, e, "-")                      # Z_i - e_t
  cmat <- xt * rep(w, each = n) / n           # c_it
  h <- R / rep(risk, each = n)                # h_it
  phi <- R * rep(dl, each = n)
  if (working == "pois") phi <- phi / mstar
  Phi <- colSums(phi)
  er2 <- phi * (1 - 2 * h) + h^2 * rep(Phi, each = n)
  A <- ifelse(er2 > 1e-14 * max(er2), sqrt(phi / er2), 0)
  b <- cmat * A
  psi2 <- n * rowSums(b * r)
  V <- sum(psi2^2) / n^2
  bp <- b * phi
  bh <- b * h
  Om <- diag(rowSums(b * bp), n) - tcrossprod(bh, bp) - tcrossprod(bp, bh) +
    tcrossprod(bh * rep(sqrt(Phi), each = n))
  list(V = V, psi = psi2, nu_bm = sum(diag(Om))^2 / sum(Om^2),
       EV = sum(diag(Om)))
}

#' All references for one data set and one rank weight rho.
analyse <- function(cc, Z, mstar, rho) {
  setup <- .wrs_setup(cc, rho)
  n <- setup$n
  Zm <- matrix(Z, ncol = 1)
  psi <- drop(.wrs_psi(cc, setup, Zm))
  G <- mean(psi)
  V0 <- sum(psi^2) / n^2
  nu0 <- .effective_df(matrix(psi / n, ncol = 1), matrix(V0))
  Gj <- drop(.wrs_jackknife(cc, Zm, rho))
  cj <- sqrt((n - 1) / n) * (Gj - mean(Gj))
  Vj <- sum(cj^2)
  nuj <- .effective_df(matrix(cj, ncol = 1), matrix(Vj))
  c2 <- cr2_bm(cc, setup, Z, mstar, "pois")
  c2R <- cr2_bm(cc, setup, Z, mstar, "R")
  nu2 <- .effective_df(matrix(c2$psi / n, ncol = 1), matrix(c2$V))
  pt <- function(V, nu) {
    nu <- max(nu, 1.5)
    2 * stats::pt(-abs(G) / sqrt(V), nu)
  }
  # Diagnostic only (valid under exchangeable arms, not a candidate default):
  # G = sum_i Z_i a_i / n with label-free a_i = sum_t w_t dM_hat_it and
  # sum_i a_i = 0, so its exact permutation variance is label-free:
  # V_pv = n0 n1 / (n^3 (n - 1)) sum_i a_i^2, independent of the labels.
  n1 <- sum(Z)
  # Fixed-fraction HC0: replace the plug-in e_t by its null value n1 / n
  # (exact when the arms share follow-up, so E R_i(t) is the same in both
  # arms under H0). G = sum_i (Z_i - n1/n) a_i / n exactly, since sum a_i = 0.
  psi_fe <- (Z - n1 / n) * setup$a
  V_fe <- sum(psi_fe^2) / n^2
  nu_fe <- .effective_df(matrix(psi_fe / n, ncol = 1), matrix(V_fe))
  V_pv <- (n - n1) * n1 / (n^3 * (n - 1)) * sum(setup$a^2)
  # Partial shrinkage (variance only; G unchanged): e~_t = l_t n1/n +
  # (1 - l_t) e_t with l_t = kappa / (kappa + number of subjects at risk at
  # t), so the label dependence is removed late (few at risk) and kept early.
  # kappa = 0 is HC0 (checked against V0 below); kappa = Inf is V_fe.
  rr <- cc$dN_i - cc$R_i * rep(setup$dl, each = n)
  n_at <- colSums(cc$R_i > 0)
  e_pl <- ifelse(setup$risk > 0, colSums(cc$R_i * Z) / setup$risk, 0)
  sh <- function(kappa) {
    lt <- kappa / (kappa + pmax(n_at, 1))
    et <- lt * n1 / n + (1 - lt) * e_pl
    ps <- rowSums(outer(Z, et, "-") * rep(setup$w, each = n) * rr)
    V <- sum(ps^2) / n^2
    c(V = V, nu = .effective_df(matrix(ps / n, ncol = 1), matrix(V)))
  }
  sh0 <- sh(0)
  if (abs(sh0[["V"]] / V0 - 1) > 1e-6) stop("shrinkage HC0 check failed")
  sh1 <- sh(1); sh3 <- sh(3); sh10 <- sh(10)
  # Late-time arm balance: dN-weighted mean of e_t (1 - e_t) over event times
  # above the 75th percentile of the grid (the quantity that drives V).
  e_t <- ifelse(setup$risk > 0, colSums(cc$R_i * Z) / setup$risk, 0)
  late <- seq_along(e_t) > 0.75 * length(e_t)
  ee_late <- sum((setup$w * setup$dN * e_t * (1 - e_t))[late]) /
    max(sum((setup$w * setup$dN)[late]), 1e-300)
  c(G = G, V_hc0 = V0, V_jk = Vj, V_cr2 = c2$V, V_cr2R = c2R$V,
    V_pv = V_pv, V_fe = V_fe, nu_fe = nu_fe, EV_cr2 = c2$EV, nu_hc0 = nu0, nu_jk = nuj, nu_cr2 = nu2,
    nu_bm = c2$nu_bm, nu_bmR = c2R$nu_bm, ee_late = ee_late,
    kurt_psi = mean(psi^4) / mean(psi^2)^2,
    p_asy = stats::pchisq(G^2 / V0, 1, lower.tail = FALSE),
    p_hc0df = pt(V0, nu0), p_jkdf = pt(Vj, nuj),
    p_cr2bm = pt(c2$V, c2$nu_bm), p_cr2bmR = pt(c2R$V, c2R$nu_bm),
    p_cr2nu = pt(c2$V, nu2), p_jkbm = pt(Vj, c2$nu_bm),
    p_fedf = pt(V_fe, nu_fe),
    p_sh1 = pt(sh1[["V"]], sh1[["nu"]]), p_sh3 = pt(sh3[["V"]], sh3[["nu"]]),
    p_sh10 = pt(sh10[["V"]], sh10[["nu"]]),
    p_pvar = stats::pchisq(G^2 / V_pv, 1, lower.tail = FALSE))
}

prep <- function(d) {
  d <- d[order(d$id, d$episode), ]
  recs <- .subject_records(d, "id", "gap", "status", group = "arm")
  times <- .event_grid(recs, Inf)
  cc <- .wrs_components(recs, times)
  arm <- vapply(recs, function(r) as.character(r$group), character(1))
  list(cc = cc, Z = as.numeric(arm == "B"),
       mstar = vapply(recs, function(r) as.numeric(r$mstar), numeric(1)),
       mbar = nrow(d) / length(recs))
}

# Behrens-Fisher null of data-raw/wc-logrank-k-diagnostics/simulate.R
# (tasks 5-6): renewal gaps given frailty, arm frailty SD 0.3 vs 0.9 with the
# within-subject SD chosen so that both arms have the same marginal gap
# distribution (same WC curve) but different frailty spread.
simulate_bf <- function(nA, nB, reversed = FALSE) {
  fs <- if (reversed) c(A = 0.9, B = 0.3) else c(A = 0.3, B = 0.9)
  ws <- sqrt(0.9^2 + 0.4^2 - fs^2)
  arms <- rep(c("A", "B"), c(nA, nB))
  do.call(rbind, lapply(seq_along(arms), function(i) {
    a <- arms[i]
    frailty <- stats::rlnorm(1, 0, fs[[a]])
    end <- floor(stats::runif(1, 360, 480) / 0.5) * 0.5
    total <- 0
    g <- numeric()
    repeat {
      y <- ceiling(stats::rlnorm(1, log(2.4 * frailty), ws[[a]]) / 0.5) * 0.5
      if (total + y >= end) {
        g <- c(g, end - total)
        break
      }
      g <- c(g, y)
      total <- total + y
    }
    data.frame(id = i, arm = a, episode = seq_along(g), gap = g,
               status = c(rep(1L, length(g) - 1L), 0L))
  }))
}

one_rep <- function(cell, r) {
  set.seed(seed0 + 100000L * cell$id + r)
  d <- if (startsWith(cell$arms, "BF")) {
    simulate_bf(cell$nA, cell$nB, reversed = cell$arms == "BFrev")
  } else {
    simulate(n = c(A = cell$nA, B = cell$nB), frail_sd = cell$frail_sd)
  }
  p <- prep(d)
  out <- lapply(c(0, 1), function(rho)
    c(rep = r, rho = rho, mbar = p$mbar, analyse(p$cc, p$Z, p$mstar, rho)))
  do.call(rbind, out)
}

cells <- expand.grid(frail_sd = c(0, 0.55),
                     arms = c("14v14", "7v21", "28v28"),
                     stringsAsFactors = FALSE)
cells$nA <- c("14v14" = 14L, "7v21" = 7L, "28v28" = 28L)[cells$arms]
cells$nB <- c("14v14" = 14L, "7v21" = 21L, "28v28" = 28L)[cells$arms]
cells <- rbind(cells, data.frame(frail_sd = NA_real_, arms = c("BF", "BFrev"),
                                  nA = 7L, nB = 21L))
cells$id <- seq_len(nrow(cells))
sel <- Sys.getenv("DFC_CELLS", "")
tag <- Sys.getenv("DFC_TAG", "")  # optional file-name suffix, e.g. "-supp"
if (nzchar(sel)) cells <- cells[as.integer(strsplit(sel, ",")[[1]]), ]

if (identical(Sys.getenv("DFC_PILOT"), "1")) {
  # Agreement with the package on one data set, then timing.
  set.seed(1)
  d <- simulate(n = c(A = 14, B = 14))
  p <- prep(d)
  a <- analyse(p$cc, p$Z, p$mstar, 0)
  pk <- suppressWarnings(wc_logrank(d, "arm", episode = "episode", rho = 0))
  ph <- suppressWarnings(wc_logrank(d, "arm", episode = "episode", rho = 0,
                                    inference = "hc0_df"))
  cat(sprintf("check vs package: jackknife_df p %.6f vs %.6f; hc0_df p %.6f vs %.6f\n",
              a[["p_jkdf"]], pk$p.value, a[["p_hc0df"]], ph$p.value))
  for (g in seq_len(nrow(cells))) {
    tt <- system.time(x <- one_rep(cells[g, ], 1L))
    cat(sprintf("cell %d %s frail_sd=%.2f: %.2fs/rep mbar=%.0f nu_jk=%.1f nu_bm=%.1f\n",
                cells$id[g], cells$arms[g], cells$frail_sd[g], tt[["elapsed"]],
                x[1, "mbar"], x[1, "nu_jk"], x[1, "nu_bm"]))
  }
  quit(save = "no")
}

cat(sprintf("reps = %d, cores = %d, cells = %d\n", reps, cores, nrow(cells)))
t_start <- Sys.time()
ck_dir <- file.path(out_dir, "checkpoints")
dir.create(ck_dir, showWarnings = FALSE)
raw <- vector("list", nrow(cells))
for (g in seq_len(nrow(cells))) {
  ck <- file.path(ck_dir, sprintf("cell-%02d-%d%s.rds", cells$id[g], reps, tag))
  if (file.exists(ck)) {
    raw[[g]] <- readRDS(ck)
    next
  }
  res <- mclapply(seq_len(reps), function(r)
    tryCatch(one_rep(cells[g, ], r), error = function(e) NULL),
    mc.cores = cores)
  ok <- !vapply(res, is.null, logical(1))
  mat <- as.data.frame(do.call(rbind, res[ok]))
  raw[[g]] <- cbind(cells[rep(g, nrow(mat)), c("id", "arms", "frail_sd")],
                    mat, row.names = NULL)
  saveRDS(raw[[g]], ck)
  cat(sprintf("[%s] cell %d %s frail_sd=%.2f: %d ok, %d failed\n",
              format(Sys.time(), "%H:%M:%S"), cells$id[g], cells$arms[g],
              cells$frail_sd[g], sum(ok), sum(!ok)))
}
raw <- do.call(rbind, raw)
saveRDS(raw, file.path(out_dir, sprintf("results-%d%s-raw.rds", reps, tag)))

# ---------------------------------------------------------------------------
# Summary: size with MC SE, plus the variance diagnostics
#   ratio_*   mean(V) / Var_MC(G)          (bias of the variance estimate)
#   nuemp_*   2 mean(V)^2 / Var_MC(V)       (df V actually has across reps)
#   med_nu_*  median of the per-data-set df
#   rej_oracle   |G| / SD_MC(G) > 1.96      (normality of the numerator)
#   rej_jk_oracledf  jackknife T with t(nuemp_jk) (best possible fixed df)
#   rej_jk_shuffled  G of rep r with V_jk, nu_jk of another rep
#                    (removes the G-V dependence)
#   cor_G2_Vjk   cor(G^2, V_jk); cor_G2_ee, cor_Vjk_ee: with the late-time
#                arm balance ee_late = mean e_t (1 - e_t)
#   rej_jk_nu_t1, rej_jk_nu_t3  jackknife_df size in the lowest / highest
#                tercile of nu_jk
# ---------------------------------------------------------------------------
pcols <- grep("^p_", names(raw), value = TRUE)
summ <- do.call(rbind, lapply(split(raw, list(raw$id, raw$rho), drop = TRUE),
                              function(s) {
  nr <- nrow(s)
  rej <- vapply(pcols, function(p) mean(s[[p]] <= 0.05, na.rm = TRUE), 0)
  vG <- stats::var(s$G)
  nuemp <- function(v) 2 * mean(v)^2 / stats::var(v)
  sh <- c(2:nr, 1L)
  tsh <- abs(s$G) / sqrt(s$V_jk[sh])
  data.frame(
    arms = s$arms[1], frail_sd = s$frail_sd[1], rho = s$rho[1], reps = nr,
    mbar = mean(s$mbar),
    t(setNames(100 * rej, sub("^p_", "rej_", pcols))),
    mcse = 100 * sqrt(0.05 * 0.95 / nr),
    rej_oracle = 100 * mean(abs(s$G) / sqrt(vG) > stats::qnorm(0.975)),
    rej_jk_oracledf = 100 * mean(2 * stats::pt(-abs(s$G) / sqrt(s$V_jk),
                                               nuemp(s$V_jk)) <= 0.05),
    rej_jk_shuffled = 100 * mean(2 * stats::pt(-tsh, pmax(s$nu_jk[sh], 1.5)) <= 0.05),
    ratio_hc0 = mean(s$V_hc0) / vG, ratio_jk = mean(s$V_jk) / vG,
    ratio_cr2 = mean(s$V_cr2) / vG, ratio_cr2R = mean(s$V_cr2R) / vG,
    nuemp_hc0 = nuemp(s$V_hc0), nuemp_jk = nuemp(s$V_jk),
    nuemp_cr2 = nuemp(s$V_cr2),
    med_nu_hc0 = stats::median(s$nu_hc0), med_nu_jk = stats::median(s$nu_jk),
    med_nu_cr2 = stats::median(s$nu_cr2), med_nu_bm = stats::median(s$nu_bm),
    med_nu_bmR = stats::median(s$nu_bmR),
    kurt_G = mean((s$G - mean(s$G))^4) / vG^2,
    cor_G2_Vjk = stats::cor(s$G^2, s$V_jk),
    cor_G2_ee = stats::cor(s$G^2, s$ee_late),
    cor_Vjk_ee = stats::cor(s$V_jk, s$ee_late),
    rej_jk_nu_t1 = 100 * mean((s$p_jkdf <= 0.05)[s$nu_jk <= stats::quantile(s$nu_jk, 1/3)]),
    rej_jk_nu_t3 = 100 * mean((s$p_jkdf <= 0.05)[s$nu_jk > stats::quantile(s$nu_jk, 2/3)]),
    med_kurt_psi = stats::median(s$kurt_psi)
  )
}))
summ <- summ[order(summ$rho, summ$arms, summ$frail_sd), ]
rownames(summ) <- NULL
write.csv(summ, file.path(out_dir, sprintf("results-%d%s-summary.csv", reps, tag)),
          row.names = FALSE)
print(format(summ, digits = 3), row.names = FALSE)
cat(sprintf("Done in %.1f min\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
