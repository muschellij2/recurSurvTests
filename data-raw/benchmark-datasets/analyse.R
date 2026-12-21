# Benchmark recurSurvTests on public recurrent-event data sets
#
# Run from the package root:
#   Rscript data-raw/benchmark-datasets/analyse.R
#
# Data sets (all public, shipped with R packages):
#   bladder1     survival::bladder1, VA bladder tumour trial, 118 subjects,
#                all recurrences, placebo / pyridoxine / thiotepa.
#                Published reference: Huang & Chen (2003, Lifetime Data
#                Analysis 9:293-303), Table 2.
#   bladder2     survival::bladder2, the 85-subject placebo / thiotepa
#                subset truncated at the 4th recurrence (WLW version).
#   cgd          survival::cgd, rIFN-gamma vs placebo, serious infections.
#   readmission  frailtypack::readmission (Gonzalez et al. 2005), colorectal
#                cancer rehospitalisations, gap times given directly.
#
# Conversion from counting-process (start, stop] rows to the package's long
# gap format (one row per gap, terminal censored gap last):
#   gap = stop - start, status = 1 for a recurrence and 0 otherwise.
#   Deaths (bladder1 status 2/3, readmission death = 1) end follow-up and are
#   treated as censoring of the current gap.
#   If a subject's last row ends in a recurrence (follow-up stopped at the
#   event), a terminal censored gap of length 0 is appended: the residual
#   follow-up after the last event is zero, so the last observed recurrence
#   gap is complete and is used (m* = number of completed gaps). This is the
#   convention of Wang & Chang (1999) and Huang & Chen (2003, Section 2),
#   and the one required by survrec::Survr().
#
# Outputs (in data-raw/benchmark-datasets/):
#   results.csv  dataset, quantity, recurSurvTests, reference,
#                reference_source, agreement, note
#
# Reference software that is not a package dependency (survrec,
# newTestSurvRec, reda, frailtypack, quantreg) is used only if installed.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)
suppressMessages(library(survival))

out_dir <- "data-raw/benchmark-datasets"
seed <- 20261221L
B_perm <- 999L
B_boot <- 200L
has <- function(p) requireNamespace(p, quietly = TRUE)
set.seed(seed)

## ---------------------------------------------------------------------------
## Conversion
## ---------------------------------------------------------------------------
counting_to_gaps <- function(df, id, start, stop, event, keep) {
  df <- df[order(df[[id]], df[[start]]), , drop = FALSE]
  out <- data.frame(
    id = df[[id]],
    gap = as.numeric(df[[stop]] - df[[start]]),
    status = as.integer(df[[event]] == 1),
    df[keep],
    check.names = FALSE
  )
  stopifnot(all(out$gap >= 0))
  ## contiguity: each start equals the previous stop within subject
  prev_stop <- ave(df[[stop]], df[[id]], FUN = function(x) c(0, head(x, -1)))
  stopifnot(all(df[[start]] == prev_stop))
  last <- !duplicated(out$id, fromLast = TRUE)
  add <- out[last & out$status == 1L, , drop = FALSE]
  if (nrow(add)) {
    add$gap <- 0
    add$status <- 0L
    out <- rbind(out, add)
  }
  out$.ord <- seq_len(nrow(out))
  out <- out[order(out$id, out$.ord), , drop = FALSE]
  out$.ord <- NULL
  out$episode <- ave(out$gap, out$id, FUN = seq_along)
  attr(out, "n_appended_zero_gaps") <- nrow(add)
  rownames(out) <- NULL
  out
}

bladder1 <- survival::bladder1
bl1 <- counting_to_gaps(bladder1, "id", "start", "stop", "status",
                        keep = c("treatment", "number", "size"))
bl1$pyridoxine <- as.integer(bl1$treatment == "pyridoxine")
bl1$thiotepa <- as.integer(bl1$treatment == "thiotepa")
bl1$arm <- as.character(bl1$treatment)
bl1_pt <- bl1[bl1$arm != "pyridoxine", ]

bladder2 <- survival::bladder2
bl2 <- counting_to_gaps(bladder2, "id", "start", "stop", "event",
                        keep = c("rx", "number", "size"))
bl2$arm <- ifelse(bl2$rx == 1, "placebo", "thiotepa")

cgd <- survival::cgd
cg <- counting_to_gaps(cgd, "id", "tstart", "tstop", "status",
                       keep = c("treat", "sex", "age", "inherit", "steroids"))
cg$arm <- as.character(cg$treat)
cg$rIFN <- as.integer(cg$treat == "rIFN-g")

rd <- NULL
if (has("frailtypack")) {
  e <- new.env()
  utils::data("readmission", package = "frailtypack", envir = e)
  ra <- e$readmission
  stopifnot(all(ra$time == ra$t.stop - ra$t.start))
  rd <- counting_to_gaps(ra, "id", "t.start", "t.stop", "event",
                         keep = c("sex", "chemo", "dukes", "death"))
  rd$arm <- as.character(rd$sex)
  rd$female <- as.integer(rd$sex == "Female")
  rd$chemo_treated <- as.integer(rd$chemo == "Treated")
}

## ---------------------------------------------------------------------------
## Result accumulation
## ---------------------------------------------------------------------------
res <- list()
add <- function(dataset, quantity, ours, ref = NA_real_, source = NA_character_,
                agreement = NA_character_, note = "") {
  res[[length(res) + 1L]] <<- data.frame(
    dataset = dataset, quantity = quantity, recurSurvTests = ours,
    reference = ref, reference_source = source, agreement = agreement,
    note = note, stringsAsFactors = FALSE
  )
}
## agreement for a software reference computed in this script
flag_soft <- function(a, b, tol = 1e-8) {
  if (is.na(a) || is.na(b)) return("not_available")
  if (isTRUE(all.equal(a, b, tolerance = 0)) || abs(a - b) <= tol) "exact" else
    if (abs(a - b) <= 1e-4 * max(1, abs(b))) "numerical" else "differs"
}
## agreement for a value printed to `digits` decimals in a paper
flag_pub <- function(a, b, digits = 3) {
  d <- abs(round(a, digits) - b)
  half <- 0.5 * 10^-digits
  if (sign(a) != sign(b) && abs(round(abs(a), digits) - abs(b)) <= 1e-12)
    return("sign_only")
  if (d <= 1e-12) "printed_precision" else
    if (abs(a - b) <= half + 1e-12) "printed_precision" else
      if (d <= 10 * half * 2) "close" else "differs"
}

step_at <- function(time, surv, t) {
  vapply(t, function(u) {
    i <- which(time <= u)
    if (length(i)) surv[max(i)] else 1
  }, numeric(1))
}
q50 <- function(time, surv) .recurrent_surv_quantile_from_values(time, surv, 0.5)

## ---------------------------------------------------------------------------
## Descriptive checks against published counts
## ---------------------------------------------------------------------------
n_events_by_subject <- function(d) tapply(d$status, d$id, sum)
ev <- n_events_by_subject(bl1)
hc <- "Huang & Chen (2003) LIDA 9:293, Sec. 4.2"
add("bladder1", "n_subjects", length(ev), 118, hc,
    flag_soft(length(ev), 118))
add("bladder1", "n_recurrences", sum(ev), 189, hc, flag_soft(sum(ev), 189))
add("bladder1", "n_subjects_with_recurrence", sum(ev > 0), 62, hc,
    flag_soft(sum(ev > 0), 62))
add("bladder1", "n_subjects_by_arm placebo/pyridoxine/thiotepa",
    paste(table(bl1$arm[!duplicated(bl1$id)]), collapse = "/"),
    "48/32/38", hc,
    ifelse(paste(table(bl1$arm[!duplicated(bl1$id)]), collapse = "/") ==
             "48/32/38", "exact", "differs"))
dist <- paste(table(factor(ev[ev > 0], levels = 1:9)), collapse = ",")
add("bladder1", "subjects with 1..9 recurrences", dist,
    "23,11,8,4,8,1,1,3,3", hc,
    ifelse(dist == "23,11,8,4,8,1,1,3,3", "exact", "differs"))
add("bladder1", "zero-length terminal gaps appended",
    attr(bl1, "n_appended_zero_gaps"), NA, NA, "no_reference",
    "subjects whose last row is a recurrence")
add("bladder2", "zero-length terminal gaps appended",
    attr(bl2, "n_appended_zero_gaps"), NA, NA, "no_reference",
    "follow-up truncated at the 4th recurrence in this data set")
add("cgd", "zero-length terminal gaps appended",
    attr(cg, "n_appended_zero_gaps"), NA, NA, "no_reference", "")
if (!is.null(rd)) {
  evr <- n_events_by_subject(rd)
  lz <- "Louzada et al. (2017) SMMR 26:2000, Sec. 5 (data description)"
  add("readmission", "n_subjects", length(evr), 403, lz,
      flag_soft(length(evr), 403))
  add("readmission", "n_subjects_without_recurrence", sum(evr == 0), 200, lz,
      flag_soft(sum(evr == 0), 200),
      "paper: 200 (49.6%); its '861 readmissions' is the number of rows")
  add("readmission", "n_rows (counting-process records)", nrow(ra), 861, lz,
      flag_soft(nrow(ra), 861))
}

## ---------------------------------------------------------------------------
## Curves: WC, PSH, pooled KM; reference packages
## ---------------------------------------------------------------------------
curve_checks <- function(name, d) {
  wc <- wc_surv(d, episode = "episode")
  ps <- psh_surv(d, episode = "episode")
  km <- survfit(Surv(gap, status) ~ 1, data = d)
  km_at <- step_at(km$time, km$surv, ps$time)
  add(name, "max|psh_surv - survfit pooled KM| (all gaps)",
      max(abs(ps$surv - km_at)), 0, "survival::survfit",
      flag_soft(max(abs(ps$surv - km_at)), 0))
  if (has("survrec")) {
    sr <- survrec::Survr(d$id, d$gap, d$status)
    swc <- survrec::wc.fit(sr)
    sps <- survrec::psh.fit(sr)
    dwc <- max(abs(wc$surv - step_at(swc$time, swc$survfunc, wc$time)))
    dps <- max(abs(ps$surv - step_at(sps$time, sps$survfunc, ps$time)))
    add(name, "max|wc_surv - survrec::wc.fit|", dwc, 0,
        paste0("survrec ", utils::packageVersion("survrec")), flag_soft(dwc, 0))
    add(name, "max|psh_surv - survrec::psh.fit|", dps, 0,
        paste0("survrec ", utils::packageVersion("survrec")), flag_soft(dps, 0))
  }
  if (has("newTestSurvRec")) {
    nt <- newTestSurvRec::WC.fit(as.matrix(d[, c("id", "gap", "status")]))
    dnt <- max(abs(wc$surv - step_at(nt$time, nt$survfunc, wc$time)))
    add(name, "max|wc_surv - newTestSurvRec::WC.fit|", dnt, 0,
        paste0("newTestSurvRec ", utils::packageVersion("newTestSurvRec")),
        flag_soft(dnt, 1e-8, tol = 1e-7), "reference rounds to 8 decimals")
  }
  km_med <- unname(summary(km)$table["median"])
  add(name, "median gap: Wang-Chang", q50(wc$time, wc$surv), NA, NA,
      "no_reference", "pooled over arms")
  add(name, "median gap: psh_surv (pooled KM)", q50(ps$time, ps$surv), km_med,
      "survival::survfit median", flag_soft(q50(ps$time, ps$surv), km_med),
      "survfit averages when S = 0.5 on an interval")
  d1 <- d[d$episode == 1, ]
  add(name, "median gap: first-gap KM",
      unname(summary(survfit(Surv(gap, status) ~ 1, data = d1))$table["median"]),
      NA, NA, "no_reference", "")
  invisible(wc)
}

arm_medians <- function(name, d) {
  for (a in sort(unique(d$arm))) {
    s <- d[d$arm == a, ]
    wc <- wc_surv(s, episode = "episode")
    ps <- psh_surv(s, episode = "episode")
    add(name, paste0("median gap WC [", a, "]"), q50(wc$time, wc$surv),
        NA, NA, "no_reference", "")
    add(name, paste0("median gap PSH/pooled KM [", a, "]"),
        q50(ps$time, ps$surv), NA, NA, "no_reference", "")
  }
}

## ---------------------------------------------------------------------------
## Two-sample tests
## ---------------------------------------------------------------------------
## Luo-Huang G_0* with the asymptotic reference is the robust (cluster) score
## test at beta = 0 of the WC-weighted Cox model with Breslow ties, so
## survival::coxph(..., weights = 1/m*, cluster = id)$rscore is an independent
## software reference for the chi-square statistic.
used_gaps_manual <- function(d) {
  sp <- split(d, d$id)
  do.call(rbind, lapply(sp, function(s) {
    m <- nrow(s)
    k <- if (m == 1L) 1L else m - 1L
    u <- s[seq_len(k), , drop = FALSE]
    u$w <- 1 / k
    u
  }))
}

two_sample <- function(name, d, ref_level) {
  trt <- setdiff(unique(d$arm), ref_level)
  lr_a <- wc_logrank(d, "arm", episode = "episode", inference = "asymptotic")
  lr_j <- wc_logrank(d, "arm", episode = "episode")
  lr_p <- wc_logrank(d, "arm", episode = "episode", inference = "permutation",
                     B = B_perm, seed = seed)
  lr_1 <- wc_logrank(d, "arm", episode = "episode", rho = 1)
  u <- used_gaps_manual(d)
  u$z <- as.integer(u$arm == trt)
  cf <- coxph(Surv(gap, status) ~ z, data = u, weights = w, cluster = id,
              ties = "breslow", control = coxph.control(timefix = FALSE))
  add(name, "wc_logrank rho=0 chisq (asymptotic)", lr_a$chisq, cf$rscore,
      "survival::coxph WC-weighted robust score test",
      flag_soft(lr_a$chisq, cf$rscore, tol = 1e-6))
  add(name, "wc_logrank rho=0 p (asymptotic)", lr_a$p.value,
      pchisq(cf$rscore, 1, lower.tail = FALSE),
      "survival::coxph WC-weighted robust score test",
      flag_soft(lr_a$p.value, pchisq(cf$rscore, 1, lower.tail = FALSE), 1e-6))
  add(name, "wc_logrank rho=0 p (jackknife_df, default)", lr_j$p.value, NA, NA,
      "no_reference", sprintf("nu_hat = %.1f", lr_j$nu_hat))
  add(name, sprintf("wc_logrank rho=0 p (permutation, B=%d)", B_perm),
      lr_p$p.value, NA, NA, "no_reference", "")
  add(name, "wc_logrank rho=1 p (jackknife_df)", lr_1$p.value, NA, NA,
      "no_reference", "")
  mc <- wc_maxcombo_test(d, "arm", episode = "episode", B = B_perm, seed = seed)
  add(name, sprintf("wc_maxcombo_test p (permutation, B=%d)", B_perm),
      mc$p.value, NA, NA, "no_reference", "")

  ## Naive comparisons that ignore the informative number of gaps
  sd_all <- survdiff(Surv(gap, status) ~ arm, data = d)
  add(name, "naive pooled-gap log-rank p (survdiff, all gaps)",
      pchisq(sd_all$chisq, 1, lower.tail = FALSE), NA, NA,
      "context_different_method", "treats every gap as independent")
  d1 <- d[d$episode == 1, ]
  sd1 <- survdiff(Surv(gap, status) ~ arm, data = d1)
  add(name, "first-gap log-rank p (survdiff)",
      pchisq(sd1$chisq, 1, lower.tail = FALSE), NA, NA,
      "context_different_method", "first gap only")

  ## Treatment regression
  d$z <- as.integer(d$arm == trt)
  fc <- wc_coxph(~ z, d, episode = "episode")
  add(name, sprintf("wc_coxph log HR (%s vs %s)", trt, ref_level),
      unname(coef(fc)), unname(coef(cf)),
      "survival::coxph, manual 1/m* weights + cluster(id)",
      flag_soft(unname(coef(fc)), unname(coef(cf)), 1e-10))
  add(name, "wc_coxph robust SE", sqrt(fc$var[1, 1]), sqrt(cf$var[1, 1]),
      "survival::coxph, manual 1/m* weights + cluster(id)",
      flag_soft(sqrt(fc$var[1, 1]), sqrt(cf$var[1, 1]), 1e-10))
  naive <- coxph(Surv(gap, status) ~ z + cluster(id), data = d,
                 ties = "breslow")
  add(name, "naive all-gaps coxph log HR (cluster(id))", unname(coef(naive)),
      NA, NA, "context_different_estimand",
      "unweighted, includes terminal censored gaps (Lee-Wei-Amato type)")
  if (has("survival")) {
    fr <- coxph(Surv(gap, status) ~ z + frailty(id, distribution = "gamma"),
                data = d, ties = "breslow")
    add(name, "gamma-frailty coxph log HR (conditional)",
        unname(coef(fr)["z"]), NA, NA, "context_different_estimand",
        "subject-conditional hazard ratio, not the WC marginal gap HR")
  }
  pos <- unique(d$id[ave(d$gap, d$id, FUN = sum) > 0])
  fa <- wc_aft(~ z, d[d$id %in% pos, ], episode = "episode", B = B_boot,
               seed = seed)
  u <- u[u$id %in% pos, ]
  add(name, sprintf("wc_aft Gehan log time ratio (%s vs %s)", trt, ref_level),
      unname(fa$coefficients[1]),
      gehan_rq(u, "z"), "quantreg::rq pairwise weighted-Gehan (L1) fit",
      flag_soft(unname(fa$coefficients[1]), gehan_rq(u, "z"), 1e-6))
  add(name, sprintf("wc_aft bootstrap SE (B=%d)", B_boot),
      sqrt(fa$var[1, 1]), NA, NA, "no_reference", "")

  ## Calendar-time mean cumulative function: a different estimand
  if (has("reda")) {
    dd <- d
    dd$tstop <- ave(dd$gap, dd$id, FUN = cumsum)
    ## reda::Recur() needs the end of follow-up strictly after the last
    ## event: move a zero-length terminal gap 1e-6 time units later.
    z0 <- dd$status == 0 & dd$gap == 0 & dd$episode > 1
    dd$tstop[z0] <- dd$tstop[z0] + 1e-6
    dd <- dd[dd$tstop > 0, ]
    f0 <- reda::mcf(reda::Recur(tstop, id, status) ~ 1,
                    data = dd[dd$arm == ref_level, ])
    f1 <- reda::mcf(reda::Recur(tstop, id, status) ~ 1,
                    data = dd[dd$arm == trt, ])
    tst <- tryCatch(reda::mcfDiff.test(f1, f0), error = function(e) NULL)
    if (!is.null(tst)) {
      add(name, "reda::mcfDiff.test constant-weight pseudo-score p (calendar-time MCF)",
          NA, unname(tst@.Data[1, 5]),
          paste0("reda ", utils::packageVersion("reda")),
          "context_different_estimand",
          "mean cumulative number of events over calendar time, not gap time")
    }
  }
  invisible(NULL)
}

## Weighted Gehan estimator by quantreg: minimize
##   sum_{i,j} w_i delta_i w_j (e_j - e_i)^+,  e = log Y - X beta,
## using (x)^+ = (|x| + x) / 2 and a large pseudo-observation for the linear
## part (Jin, Lin, Wei & Ying 2003, Biometrika 90:341).
gehan_rq <- function(u, vars) {
  if (!has("quantreg")) return(NA_real_)
  y <- log(u$gap)
  X <- as.matrix(u[, vars, drop = FALSE])
  ev <- which(u$status == 1)
  ij <- expand.grid(i = ev, j = seq_len(nrow(u)))
  ij <- ij[ij$i != ij$j, ]
  cw <- u$w[ij$i] * u$w[ij$j]
  dy <- y[ij$j] - y[ij$i]
  dX <- X[ij$j, , drop = FALSE] - X[ij$i, , drop = FALSE]
  M <- 1e6
  yy <- c(dy, M + sum(cw * dy))
  XX <- rbind(dX, colSums(cw * dX))
  ww <- c(cw, 1)
  fit <- quantreg::rq.wfit(XX, yy, tau = 0.5, weights = ww, method = "br")
  unname(fit$coefficients)
}

## ---------------------------------------------------------------------------
## bladder1: reproduction of Huang & Chen (2003) Table 2
## ---------------------------------------------------------------------------
curve_checks("bladder1", bl1)
arm_medians("bladder1", bl1)
hc_tab <- list(
  beta = c(pyridoxine = -0.297, thiotepa = -0.531, number = 0.258,
           size = 0.056),
  se_beta = c(0.298, 0.306, 0.056, 0.077),
  beta1 = c(-0.343, -0.540, 0.250, 0.055),
  se_beta1 = c(0.297, 0.306, 0.057, 0.075),
  beta_a = c(0.080, -0.360, 0.149, 0.002),
  se_beta_a = c(0.230, 0.205, 0.046, 0.048),
  beta_b = c(-0.037, -0.480, 0.197, 0.019),
  se_beta_b = c(0.219, 0.236, 0.049, 0.054)
)
hct <- "Huang & Chen (2003) LIDA 9:293, Table 2"
fml <- ~ pyridoxine + thiotepa + number + size
for (ties in c("breslow", "efron")) {
  f_all <- wc_coxph(fml, bl1, episode = "episode", ties = ties)
  f_1 <- wc_coxph(fml, bl1, episode = "episode", gaps = "first", ties = ties)
  for (k in seq_along(hc_tab$beta)) {
    v <- names(hc_tab$beta)[k]
    nm <- function(s) sprintf("%s [%s, ties=%s]", s, v, ties)
    add("bladder1", nm("wc_coxph beta-hat (WC weights)"), coef(f_all)[[v]],
        hc_tab$beta[[k]], paste(hct, "beta-hat"),
        flag_pub(coef(f_all)[[v]], hc_tab$beta[[k]]))
    add("bladder1", nm("wc_coxph robust SE"), sqrt(f_all$var[v, v]),
        hc_tab$se_beta[k], paste(hct, "SE_MF of beta-hat"),
        flag_pub(sqrt(f_all$var[v, v]), hc_tab$se_beta[k]))
    add("bladder1", nm("wc_coxph(gaps='first') beta"), coef(f_1)[[v]],
        hc_tab$beta1[k], paste(hct, "beta-hat_(1)"),
        flag_pub(coef(f_1)[[v]], hc_tab$beta1[k]))
    add("bladder1", nm("wc_coxph(gaps='first') robust SE"),
        sqrt(f_1$var[v, v]), hc_tab$se_beta1[k], paste(hct, "SE_MF of beta-hat_(1)"),
        flag_pub(sqrt(f_1$var[v, v]), hc_tab$se_beta1[k]))
  }
}
## Huang & Chen's naive comparators (not package functions; reproduced with
## survival::coxph to confirm the data construction)
na_ <- coxph(Surv(gap, status) ~ pyridoxine + thiotepa + number + size +
               cluster(id), data = bl1, ties = "breslow")
ub <- used_gaps_manual(bl1)
nb_ <- coxph(Surv(gap, status) ~ pyridoxine + thiotepa + number + size +
               cluster(id), data = ub, ties = "breslow")
for (k in seq_along(hc_tab$beta)) {
  v <- names(hc_tab$beta)[k]
  add("bladder1", sprintf("survival::coxph all gaps, unweighted [%s]", v),
      coef(na_)[[v]], hc_tab$beta_a[k], paste(hct, "beta-tilde_a"),
      flag_pub(coef(na_)[[v]], hc_tab$beta_a[k]),
      "naive comparator, not a recurSurvTests estimate")
  add("bladder1", sprintf("survival::coxph used gaps, unweighted [%s]", v),
      coef(nb_)[[v]], hc_tab$beta_b[k], paste(hct, "beta-tilde_b"),
      flag_pub(coef(nb_)[[v]], hc_tab$beta_b[k]),
      paste("naive comparator, not a recurSurvTests estimate",
            if (identical(flag_pub(coef(nb_)[[v]], hc_tab$beta_b[k]),
                          "sign_only")) {
              "; magnitude matches, sign differs from the printed table"
            } else ""))
}
## Three-arm WC test
lk <- wc_logrank_k(bl1, "arm", episode = "episode")
add("bladder1", "wc_logrank_k 3-arm p (jackknife_df)", lk$p.value, NA, NA,
    "no_reference", "")
lkp <- wc_logrank_k(bl1, "arm", episode = "episode",
                    inference = "permutation", B = B_perm, seed = seed)
add("bladder1", sprintf("wc_logrank_k 3-arm p (permutation, B=%d)", B_perm),
    lkp$p.value, NA, NA, "no_reference", "")
## Multivariable AFT with quantreg cross-check
## wc_aft() needs positive used gaps: drop the 2 subjects with zero follow-up
## (their only gap is a censored gap of length 0, which carries no
## information for the Gehan or Cox estimating functions).
pos_ids <- unique(bl1$id[ave(bl1$gap, bl1$id, FUN = sum) > 0])
bl1_pos <- bl1[bl1$id %in% pos_ids, ]
fa4 <- wc_aft(fml, bl1_pos, episode = "episode", se = "none")
g4 <- gehan_rq(used_gaps_manual(bl1_pos),
               c("pyridoxine", "thiotepa", "number", "size"))
for (k in 1:4) {
  add("bladder1", sprintf("wc_aft Gehan coefficient [%s]", names(hc_tab$beta)[k]),
      unname(fa4$coefficients[k]), g4[k],
      "quantreg::rq pairwise weighted-Gehan (L1) fit",
      flag_soft(unname(fa4$coefficients[k]), g4[k], 1e-6))
}
## Two-arm analyses: placebo vs thiotepa
two_sample("bladder1 (placebo vs thiotepa)", bl1_pt, "placebo")

## ---------------------------------------------------------------------------
## bladder2, cgd, readmission
## ---------------------------------------------------------------------------
curve_checks("bladder2", bl2)
arm_medians("bladder2", bl2)
two_sample("bladder2", bl2, "placebo")

curve_checks("cgd", cg)
arm_medians("cgd", cg)
two_sample("cgd", cg, "placebo")
fcg <- wc_coxph(~ rIFN + age + inherit + steroids, cg, episode = "episode")
add("cgd", "wc_coxph log HR rIFN-g (adjusted: age, inherit, steroids)",
    coef(fcg)[["rIFN"]], NA, NA, "no_reference", "")

if (!is.null(rd)) {
  curve_checks("readmission", rd)
  arm_medians("readmission", rd)
  two_sample("readmission (sex)", rd, "Male")
  frd <- wc_coxph(~ female + chemo_treated + dukes, rd, episode = "episode")
  add("readmission", "wc_coxph log HR female (adj. chemo, Dukes)",
      coef(frd)[["female"]], NA, NA, "context_different_estimand",
      paste("Gonzalez et al. (2005) frailty Cox HR men vs women 1.52,",
            "cited secondhand in Louzada et al. (2017); conditional estimand"))
}

res <- do.call(rbind, res)
res$recurSurvTests <- as.character(ifelse(
  vapply(res$recurSurvTests, function(x) suppressWarnings(!is.na(as.numeric(x))),
         logical(1)),
  signif(suppressWarnings(as.numeric(res$recurSurvTests)), 6),
  res$recurSurvTests))
res$reference <- as.character(ifelse(
  vapply(res$reference, function(x) suppressWarnings(!is.na(as.numeric(x))),
         logical(1)),
  signif(suppressWarnings(as.numeric(res$reference)), 6), res$reference))
utils::write.csv(res, file.path(out_dir, "results.csv"), row.names = FALSE)
print(table(res$agreement, useNA = "ifany"))
cat("Wrote", file.path(out_dir, "results.csv"), "with", nrow(res), "rows\n")
