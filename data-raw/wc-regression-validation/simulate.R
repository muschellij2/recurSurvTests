# Validation of wc_coxph() / wc_ph_test() for the Wang-Chang (WC) marginal
# recurrent gap-time hazard.
#
# Usage (local smoke test; do not treat as a final validation):
#   Rscript data-raw/wc-regression-validation/simulate.R [reps] [n] [B] [cores]
# Defaults: reps = 200, n = 60 subjects, B = 500 multipliers, cores = 4.
#
# Data-generating mechanism
# -------------------------
# Subject i has frailty u_i, and its gaps are i.i.d. given u_i (a renewal
# process) with conditional cumulative hazard u_i * H_x(t). Follow-up is a
# fixed window [0, tau]. The last gap is censored by the window.
#
# * Positive-stable frailty (Laplace transform exp(-s^alpha)) gives the
#   marginal survival exp(-H_x(t)^alpha). With H_1 = c * H_0, the
#   **WC marginal** model is PH with log HR = alpha * log(c) (Hougaard 1986).
#   This is the truth that wc_coxph() targets.
# * The gap count m_i is about u_i * H(tau) and so is informative through the
#   frailty. The unweighted coxph(Surv(gap, status) ~ x + cluster(id)) weights
#   subjects by m_i and includes the terminal censored gap. It therefore
#   targets a different, size-biased quantity (design PH-PS: compare means).
#
# Designs
#   PH-none : no frailty, H_1 = exp(0.5) t.  PH holds; both models -> 0.5.
#   PH-PS   : PS(alpha = 0.8) frailty, H_1 = exp(0.5) t.  WC truth 0.4.
#   PH-gam  : gamma(var 1) frailty, conditional PH with beta = 0.5.  The WC
#             marginal is NOT PH. A mild violation is expected; it is reported
#             as "rejection", not as size.
#   NPH-cross: PS frailty, H_0 = t, H_1 = t^2 (hazards cross).
#   NPH-fade : PS frailty, conditional HR 3 for gaps < 0.4, then 1.

suppressPackageStartupMessages({
  if (requireNamespace("pkgload", quietly = TRUE) && file.exists("DESCRIPTION")) {
    pkgload::load_all(".", quiet = TRUE)
  } else {
    library(recurSurvTests)
  }
  library(survival)
})

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 200L
n_sub <- if (length(args) >= 2) as.integer(args[2]) else 60L
B <- if (length(args) >= 3) as.integer(args[3]) else 500L
cores <- if (length(args) >= 4) as.integer(args[4]) else 4L
tau <- 5
alpha_ps <- 0.8
out_dir <- file.path("data-raw", "wc-regression-validation")

# Positive-stable variate with Laplace transform exp(-s^alpha) (Kanter 1975).
rpstable <- function(n, alpha) {
  U <- stats::runif(n, 0, pi)
  E <- stats::rexp(n)
  (sin(alpha * U) / sin(U)^(1 / alpha)) *
    (sin((1 - alpha) * U) / E)^((1 - alpha) / alpha)
}

# Inverse conditional cumulative hazards H_x^{-1}(y), by design and arm.
hinv <- list(
  ph = function(y, x) y / ifelse(x == 1, exp(0.5), 1),
  cross = function(y, x) if (x == 1) sqrt(y) else y,
  fade = function(y, x) {
    if (x == 0) {
      return(y)
    }
    ifelse(y < 1.2, y / 3, 0.4 + (y - 1.2))
  }
)

# Positive-stable frailty has a very heavy tail: over the 360,000 subject draws
# of the three PS designs (2,000 replicates x 60 subjects) the largest u is
# about 1.6e7, i.e. tens of millions of gaps for one subject in [0, tau], which
# never finishes. A subject is therefore followed until tau or until its
# max_gaps-th completed gap, whichever comes first. Given u the gaps form a
# renewal process, so the gaps before a fixed event count are i.i.d. draws from
# the subject's gap distribution: the subject still contributes that
# distribution with total weight one, and the Wang-Chang target (and the PS
# truth alpha * beta) is unchanged. The capped subject's terminal censored gap
# is a positive fraction of the next gap (it is dropped by the used-gap rule).
# Only the unweighted gap-level comparison fit changes; `capped` records it.
max_gaps <- as.integer(Sys.getenv("WC_REG_MAX_GAPS", "1000"))

gen_subject <- function(i, x, u, hfun) {
  gaps <- numeric(max_gaps)
  m_ev <- 0L
  total <- 0
  capped <- FALSE
  repeat {
    g <- hfun(stats::rexp(50L) / u, x)
    cs <- total + cumsum(g)
    hit <- which(cs >= tau)
    k <- if (length(hit)) hit[1] - 1L else 50L # completed gaps inside [0, tau]
    room <- max_gaps - m_ev
    if (k >= room) {
      # Cap reached: keep `room` gaps; the next gap is censored part-way.
      if (room > 0) gaps[m_ev + seq_len(room)] <- g[seq_len(room)]
      m_ev <- max_gaps
      nxt <- if (room < 50L) g[room + 1L] else hfun(stats::rexp(1L) / u, x)
      last <- nxt * stats::runif(1)
      capped <- TRUE
      break
    }
    if (k > 0) gaps[m_ev + seq_len(k)] <- g[seq_len(k)]
    m_ev <- m_ev + k
    if (length(hit)) {
      last <- tau - (if (k > 0) cs[k] else total)
      break
    }
    total <- cs[50L]
  }
  g_all <- c(gaps[seq_len(m_ev)], last)
  data.frame(
    id = i, gap = g_all, status = c(rep(1, m_ev), 0), x = x,
    ep = seq_along(g_all), capped = capped
  )
}

gen_data <- function(design) {
  x <- rep(0:1, length.out = n_sub)
  u <- switch(design$frailty,
    none = rep(1, n_sub),
    ps = rpstable(n_sub, alpha_ps),
    gamma = stats::rgamma(n_sub, 1, 1)
  )
  hfun <- hinv[[design$h]]
  do.call(rbind, lapply(seq_len(n_sub), function(i) {
    gen_subject(i, x[i], u[i], hfun)
  }))
}

designs <- list(
  "PH-none" = list(frailty = "none", h = "ph", truth = 0.5, null = TRUE),
  "PH-PS" = list(frailty = "ps", h = "ph", truth = alpha_ps * 0.5, null = TRUE),
  "PH-gam" = list(frailty = "gamma", h = "ph", truth = NA, null = FALSE),
  "NPH-cross" = list(frailty = "ps", h = "cross", truth = NA, null = FALSE),
  "NPH-fade" = list(frailty = "ps", h = "fade", truth = NA, null = FALSE)
)

# Optional: run one design only (name or index), e.g. one SLURM array task per
# design via WC_REG_DESIGN=${SLURM_ARRAY_TASK_ID}. Seeds depend only on the
# design and replicate, so the results match the all-design run.
all_designs <- names(designs) # fixed order; seeds use the position here
design_sel <- Sys.getenv("WC_REG_DESIGN", "")
if (nzchar(design_sel)) {
  k <- suppressWarnings(as.integer(design_sel))
  keep <- if (!is.na(k)) names(designs)[k] else design_sel
  if (anyNA(keep) || !all(keep %in% names(designs))) {
    stop("WC_REG_DESIGN must name or index one of: ",
         paste(names(designs), collapse = ", "))
  }
  designs <- designs[keep]
}

one_rep <- function(r, dname) {
  design <- designs[[dname]]
  set.seed(1e5 * match(dname, all_designs) + r)
  dat <- gen_data(design)
  m <- table(dat$id)
  res <- tryCatch(
    {
      fit <- wc_coxph(~x, dat, episode = "ep")
      unw <- coxph(Surv(gap, status) ~ x, data = dat, cluster = id)
      sp_g <- wc_ph_test(fit, B = B, multiplier = "gaussian")
      sp_r <- wc_ph_test(fit, B = B, multiplier = "rademacher")
      sch_km <- wc_ph_test(fit, method = "schoenfeld", transform = "km")
      sch_log <- wc_ph_test(fit, method = "schoenfeld", transform = "log")
      # Naive (non-clustered) cox.zph on the unweighted gap-level fit, for
      # contrast: different estimand, model-based variance.
      zph <- tryCatch(
        cox.zph(coxph(Surv(gap, status) ~ x, data = dat), transform = "km")$table[1, "p"],
        error = function(e) NA_real_
      )
      b <- unname(coef(fit))
      se <- unname(sqrt(fit$var[1, 1]))
      data.frame(
        design = dname, rep = r,
        beta_wc = b, se_wc = se,
        beta_unw = unname(coef(unw)), se_unw = unname(sqrt(unw$var[1, 1])),
        cover_wc = if (is.na(design$truth)) NA else abs(b - design$truth) / se < 1.96,
        p_sp_gauss = sp_g$table$p.value[1],
        p_sp_rade = sp_r$table$p.value[1],
        p_sch_km = sch_km$table$p.value[1],
        p_sch_log = sch_log$table$p.value[1],
        p_zph_unw = zph,
        median_m = stats::median(m), max_m = max(m), share_m1 = mean(m == 1),
        n_capped = sum(tapply(dat$capped, dat$id, any))
      )
    },
    error = function(e) {
      data.frame(design = dname, rep = r, error = conditionMessage(e))
    }
  )
  res
}

source(file.path("data-raw", "sim-progress.R"))
sim_header("wc-regression-validation",
           list(reps = reps, n = n_sub, B = B, cores = cores, max_gaps = max_gaps,
                designs = paste(names(designs), collapse = "+")))

run_design <- function(dname) {
  parts <- sim_lapply(seq_len(reps), one_rep,
    dname = dname, cores = cores, label = dname,
    checkpoint = file.path(out_dir, "checkpoints",
                           sprintf("%s-n%d-reps%d-B%d.rds", dname, n_sub, reps, B))
  )
  do.call(plyr_rbind, sim_ok(parts))
}

plyr_rbind <- function(...) {
  l <- list(...)
  nms <- unique(unlist(lapply(l, names)))
  do.call(rbind, lapply(l, function(z) {
    z[setdiff(nms, names(z))] <- NA
    z[nms]
  }))
}

t0 <- Sys.time()
raw <- do.call(plyr_rbind, lapply(names(designs), function(dn) {
  t1 <- Sys.time()
  res <- run_design(dn)
  message(sprintf("%s finished in %.1f min", dn,
                  as.numeric(difftime(Sys.time(), t1, units = "mins"))))
  res
}))
elapsed <- difftime(Sys.time(), t0, units = "mins")
if (is.null(raw$error)) raw$error <- NA_character_

ok <- raw[is.na(raw$error), ]
rate <- function(p) {
  p <- p[!is.na(p)]
  c(rate = mean(p < 0.05), mcse = sqrt(mean(p < 0.05) * (1 - mean(p < 0.05)) / length(p)))
}
fmt <- function(p) {
  z <- rate(p)
  sprintf("%.1f (%.1f)", 100 * z[1], 100 * z[2])
}
tab <- do.call(rbind, lapply(names(designs), function(dn) {
  z <- ok[ok$design == dn, ]
  data.frame(
    design = dn,
    reps_ok = nrow(z),
    wc_truth = designs[[dn]]$truth,
    mean_beta_wc = round(mean(z$beta_wc), 3),
    sd_beta_wc = round(stats::sd(z$beta_wc), 3),
    mean_se_wc = round(mean(z$se_wc), 3),
    wald_cover_wc = if (is.na(designs[[dn]]$truth)) NA else round(mean(z$cover_wc), 3),
    mean_beta_unw = round(mean(z$beta_unw), 3),
    sd_beta_unw = round(stats::sd(z$beta_unw), 3),
    score_proc_gauss = fmt(z$p_sp_gauss),
    score_proc_rade = fmt(z$p_sp_rade),
    schoen_km = fmt(z$p_sch_km),
    schoen_log = fmt(z$p_sch_log),
    zph_unweighted_naive = fmt(z$p_zph_unw),
    median_m = stats::median(z$median_m),
    max_m = max(z$max_m),
    share_m1 = round(mean(z$share_m1), 3)
  )
}))

cat(sprintf(
  "SMOKE TEST: reps = %d per design, n = %d subjects, B = %d, tau = %g, %.1f min\n",
  reps, n_sub, B, tau, as.numeric(elapsed)
))
cat("Rejection %% at alpha = 0.05 (MC SE in parentheses)\n")
print(tab, row.names = FALSE)
if (any(!is.na(raw$error))) {
  cat("Errors:\n")
  print(table(raw$error))
}

# Default smoke settings keep the original file names.
stem <- if (identical(args, character(0))) "smoke-results" else
  paste0("results-", paste(args, collapse = "-"))
if (nzchar(design_sel)) stem <- paste0(stem, "-", names(designs))
saveRDS(raw, file.path(out_dir, paste0(stem, "-raw.rds")))
utils::write.csv(tab, file.path(out_dir, paste0(stem, "-summary.csv")), row.names = FALSE)
