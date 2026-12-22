# Reproduce Table 1 of Sisuma and Sankaran (2022, METRON 80:331-342,
# doi:10.1007/s40300-022-00228-x) with ss_rcif_equal_causes_test().
#
# Paper design (Section 3): subject frailty z ~ Exp(1); given z, i.i.d. gap
# times with cause-specific Weibull hazards h_l(t | z) = z lambda_l alpha
# t^(alpha - 1), alpha = 1/2, k = 3 causes; the cause of a gap is drawn with
# probability h_l / sum(h), i.e. lambda_l / sum(lambda); fixed censoring
# C = 2 for everyone; n = 100 or 200; 500 replicates; Sigma(tau) from 500
# bootstrap samples; chi-square(k - 1) reference; a(C_i) = 2 (a constant
# subject weight, which cancels). Weights w = 1, sqrt(n) (a constant, so the
# quadratic form equals that of w = 1), F_j and F; we run w = 1 and w = F
# (the pooled RCIF), which ss_rcif_equal_causes_test() supports directly.
# Published 5%-level rejection rates (Table 1), n = 100 / 200:
#   (1,1,1) null:  w = 1: 0.067 / 0.0587;  w = F: 0.05 / 0.05
#   (1,2,1):       w = 1: 0.60 / 0.76;     w = F: 0.65 / 0.675
#   (1,3,1):       w = 1: 0.75 / 0.817;    w = F: 0.708 / 0.75
#   (1,4,1):       w = 1: 0.783 / 0.85;    w = F: 0.74 / 0.775
#   (1,5,1):       w = 1: 0.858 / 0.875;   w = F: 0.75 / 0.85
#   (2,3,4):       w = 1: 0.817 / 0.9;     w = F: 0.794 / 0.85
#
# Methods per replicate: the paper's (subject bootstrap covariance, B draws,
# chi-square reference: p.value.chisq with variance = "bootstrap") and the
# package default (delete-one-subject jackknife, F reference).
#
# Run from the package root:
#   Rscript data-raw/metron-table1/simulate.R [reps] [B] [cores]
# One cell only: SIM_CELL=k. Combine finished cells only: SIM_COMBINE_ONLY=1.
# Event-rate sensitivity: SIM_SCALE=s multiplies every lambda_l by s (gaps
# shrink by 1/s^2 at alpha = 1/2); s = 0.2 gives about 1.3 completed gaps per
# subject at the null instead of about 19. Files then carry the suffix -s<s>.
# Hazard parametrisation: SIM_HAZARD=pow uses cumulative hazards
# z (lambda_l t)^alpha, the form that matches the denominator of the paper's
# Equation 3.1 (cause probabilities lambda_l^alpha / sum lambda^alpha), instead
# of the printed z lambda_l t^alpha (suffix -pow). Estimator weighting:
# SIM_CW=literal_eq15 passes cause_weighting = "literal_eq15" (the paper's
# Equation 2.13; its estimates can sum above one, as the paper reports)
# (suffix -lit). Suffixes combine in the order -s, -pow, -lit.
# Checkpoints in data-raw/metron-table1/checkpoints/ (git-ignored).
suppressPackageStartupMessages(pkgload::load_all(".", quiet = TRUE))
args <- commandArgs(TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 500L
B <- if (length(args) >= 2) as.integer(args[2]) else 500L
cores <- if (length(args) >= 3) as.integer(args[3]) else 5L
RNGkind("L'Ecuyer-CMRG")
out_dir <- "data-raw/metron-table1"
ck_dir <- file.path(out_dir, "checkpoints")
dir.create(ck_dir, showWarnings = FALSE, recursive = TRUE)

alpha <- 0.5
cens <- 2
lams <- list(c(1, 1, 1), c(1, 2, 1), c(1, 3, 1), c(1, 4, 1), c(1, 5, 1),
             c(2, 3, 4))
cells <- expand.grid(lam = seq_along(lams), n = c(100L, 200L))
scale <- as.numeric(Sys.getenv("SIM_SCALE", "1"))
hazard <- Sys.getenv("SIM_HAZARD", "printed")
cw <- Sys.getenv("SIM_CW", "shared")
stopifnot(hazard %in% c("printed", "pow"), cw %in% c("shared", "literal_eq15"))
sfx <- paste0(if (scale == 1) "" else sprintf("-s%g", scale),
              if (hazard == "pow") "-pow" else "",
              if (cw == "literal_eq15") "-lit" else "")
# (lambda t)^alpha = lambda^alpha t^alpha: the "pow" form is the printed form
# with lambda_l replaced by lambda_l^alpha.
lams_lab <- lams
if (hazard == "pow") lams <- lapply(lams, function(l) l^alpha)
lams <- lapply(lams, `*`, scale)
cells$label <- sprintf("(%s)_n%d", vapply(lams_lab[cells$lam], paste, "",
  collapse = ","), cells$n)

gen <- function(n, lam) {
  z <- stats::rexp(n)
  out <- vector("list", n)
  for (i in seq_len(n)) {
    tot <- 0; gaps <- numeric(0)
    repeat {
      g <- (stats::rexp(1) / (z[i] * sum(lam)))^(1 / alpha)
      if (tot + g > cens) break
      gaps <- c(gaps, g); tot <- tot + g
    }
    m <- length(gaps)
    out[[i]] <- data.frame(
      id = i, episode = seq_len(m + 1L), gap = c(gaps, cens - tot),
      status = c(rep(1L, m), 0L),
      cause = c(sample(seq_along(lam), m, replace = TRUE, prob = lam),
                NA_integer_))
  }
  do.call(rbind, out)
}

wF <- function(curve) curve$F_overall

one_rep <- function(n, lam) {
  d <- gen(n, lam)
  run <- function(variance, weight) {
    r <- tryCatch(suppressWarnings(ss_rcif_equal_causes_test(
      d, episode = "episode", variance = variance, weight = weight, B = B,
      cause_weighting = cw)),
      error = function(e) NULL)
    if (is.null(r)) return(NA_real_)
    if (variance == "bootstrap") r$p.value.chisq else r$p.value
  }
  c(mbar = sum(d$status) / n,
    p_boot_w1 = run("bootstrap", NULL), p_boot_wF = run("bootstrap", wF),
    p_jk_w1 = run("jackknife", NULL), p_jk_wF = run("jackknife", wF))
}

pilot <- nzchar(Sys.getenv("SIM_PILOT"))
todo <- if (nzchar(Sys.getenv("SIM_COMBINE_ONLY"))) integer(0) else if (nzchar(Sys.getenv("SIM_CELL"))) as.integer(Sys.getenv("SIM_CELL")) else seq_len(nrow(cells))
for (k in todo) {
  ck <- file.path(ck_dir, sprintf("cell-%02d-%d-%d%s.rds", k, reps, B, sfx))
  if (file.exists(ck) && !pilot) next
  set.seed(20261222L + k)
  t0 <- Sys.time()
  res <- parallel::mclapply(seq_len(if (pilot) cores else reps), function(i)
    one_rep(cells$n[k], lams[[cells$lam[k]]]), mc.cores = cores,
    mc.set.seed = TRUE)
  res <- as.data.frame(do.call(rbind, res))
  dt <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("[%s] cell %d %s: %d reps, %.1f min\n",
              format(Sys.time(), "%H:%M:%S"), k, cells$label[k], nrow(res), dt))
  if (pilot) { print(res); next }
  res$cell <- k; res$label <- cells$label[k]; res$n <- cells$n[k]
  saveRDS(res, ck)
}
if (pilot) quit(save = "no")

fs <- list.files(ck_dir, sprintf("-%d-%d%s\\.rds$", reps, B, gsub(".", "\\.", sfx, fixed = TRUE)), full.names = TRUE)
if (length(fs)) {
  raw <- do.call(rbind, lapply(fs, readRDS))
  pc <- grep("^p_", names(raw), value = TRUE)
  summ <- do.call(rbind, lapply(split(raw, raw$cell), function(s) {
    data.frame(cell = s$cell[1], label = s$label[1], n = s$n[1],
               reps = nrow(s), mbar = mean(s$mbar),
               t(sapply(pc, function(p) mean(s[[p]] <= 0.05, na.rm = TRUE))),
               na = sum(!stats::complete.cases(s[pc])))
  }))
  names(summ) <- sub("^p_", "rej_", names(summ))
  saveRDS(raw, file.path(out_dir, sprintf("results-%d-%d%s-raw.rds", reps, B, sfx)))
  write.csv(summ, file.path(out_dir, sprintf("results-%d-%d%s-summary.csv", reps, B, sfx)),
            row.names = FALSE)
  print(summ, row.names = FALSE, digits = 3)
}
