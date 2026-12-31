# Trace the numbers stated in the text of vignettes/jss-manuscript.qmd to a
# committed results file and recompute it. Table cells, figure points and
# inline R results are not asserted here: R chunks compute them from the same
# files when the manuscript or replication/replication.R runs.
#
# Run from the package root:
#   Rscript data-raw/trace-manuscript-numbers.R
#
# Each claim gives a short quote that must occur on one line of the
# manuscript (its line number is looked up, so edits elsewhere do not break
# the check), the value as printed, the value recomputed from the source, and
# the source file. A printed value matches when it is a correct rounding of the
# recomputed value to the printed number of decimals (ties may go either way).
# Ranges are checked as two claims (min and max over the cells the sentence
# describes). Claims that are inequalities ("at least", "within", "at most")
# are checked as conditions. The script exits with status 1 if any claim does
# not match or any quote is no longer found in the manuscript.

qmd_file <- Sys.getenv("TRACE_QMD", "vignettes/jss-manuscript.qmd")
stopifnot(file.exists(qmd_file), file.exists("data-raw/trace-manuscript-numbers.R"))
qmd <- readLines(qmd_file, warn = FALSE)
# Results moved to the technical supplement are traced there; their line
# numbers are reported as "S<line>".
supp_file <- Sys.getenv("TRACE_SUPP", "vignettes/jss-supplement.qmd")
supp <- if (file.exists(supp_file)) readLines(supp_file, warn = FALSE) else character()
qmd_all <- c(qmd, supp)
line_label <- function(ln) ifelse(ln > length(qmd), paste0("S", ln - length(qmd)), ln)
# In a git checkout, every source must be tracked; in the JSS replication
# archive (no .git), every source must exist.
in_git <- nzchar(Sys.which("git")) && dir.exists(".git")
tracked <- if (in_git) {
  system2("git", c("ls-files", "data", "data-raw", "docs", "R", "vignettes"),
          stdout = TRUE)
} else {
  list.files(c("data", "data-raw", "docs", "R", "vignettes"), recursive = TRUE,
             full.names = TRUE, all.files = TRUE)
}

claims <- list()
add <- function(quote, stated, value, source, ok = NULL, note = "") {
  ln <- line_label(grep(quote, qmd_all, fixed = TRUE))
  stopifnot(is.character(stated), length(stated) == 1L)
  if (is.null(ok)) {
    dec <- if (grepl(".", stated, fixed = TRUE))
      nchar(sub(".*\\.", "", stated)) else 0L
    ok <- abs(as.numeric(gsub(",", "", stated)) - value) <= 0.5 * 10^-dec + 1e-8
    shown <- format(signif(value, 6))
  } else {
    shown <- as.character(value)
  }
  found <- length(ln) >= 1L
  claims[[length(claims) + 1L]] <<- data.frame(
    line = if (found) paste(ln, collapse = ",") else NA_character_,
    quote = quote, stated = stated, recomputed = shown, source = source,
    tracked = all(strsplit(source, "; ", fixed = TRUE)[[1]] %in% tracked),
    match = isTRUE(ok) && found && grepl(stated, quote, fixed = TRUE),
    note = if (!found) "quote not found in manuscript" else note,
    stringsAsFactors = FALSE)
}
# A range "a–b": two claims, min and max.
add_range <- function(quote, lo, hi, x, source, note = "") {
  add(quote, lo, min(x), source, note = paste("range min;", note))
  add(quote, hi, max(x), source, note = paste("range max;", note))
}
pct <- function(x) 100 * x
csv <- function(f) read.csv(f, stringsAsFactors = FALSE)

rev7 <- "bf_7v21_reversed"; rev28 <- "bf_28v84_reversed"

## ---------------------------------------------------------------------------
## Abstract and calibration of the rank tests (tbl-calibration)
## ---------------------------------------------------------------------------
f_kd <- "data-raw/wc-logrank-k-diagnostics/results.csv"
kd <- csv(f_kd)
k_designs <- c("original_unbalanced", "balanced_same_N", "unbalanced_2xN",
               "unbalanced_4xN")
kd_get <- function(method, rho, designs = k_designs)
  100 * kd$size[kd$method == method & kd$rho == rho & kd$design %in% designs]
cv_dir <- "data-raw/wc-compare-validation/results"
cv_file <- function(cell) file.path(cv_dir, paste0(cell, "-summary.csv"))
cv_get <- function(cell, method) {
  z <- csv(cv_file(cell))
  z$reject_pct[z$method == method]
}
exch_2grp <- c("null_7v21", "null_30v90")
src_cal <- paste(c(f_kd, cv_file(exch_2grp)), collapse = "; ")
jk_exch <- c(kd_get("jackknife_df", 0), sapply(exch_2grp, cv_get, "lh_jk"))
chi_exch <- c(kd_get("chisq", 0), sapply(exch_2grp, cv_get, "lh_hc0"))
perm_exch <- c(kd_get("permutation", 0), sapply(exch_2grp, cv_get, "lh_perm"))
note_ex <- "6 exchangeable rows of tbl-calibration (4 K=3 + null_7v21 + null_30v90)"
add_range("test over-rejected (5.4%–7.5% at the 5% level", "5.4", "7.5",
          chi_exch, src_cal, note_ex)
add_range("4.8%–5.7% in the same designs", "4.8", "5.7", jk_exch, src_cal, note_ex)
add_range("exchangeable arms, the jackknife reference rejected 4.8%–5.7%",
          "4.8", "5.7", jk_exch, src_cal, note_ex)
add_range("compared with 5.4%–7.5% for the chi-square reference", "5.4", "7.5",
          chi_exch, src_cal, note_ex)
add_range("rejected 4.5%–5.4%. At `rho = 1`", "4.5", "5.4", perm_exch, src_cal,
          note_ex)
add_range("4.6%–5.4% in the same K-group designs", "4.6", "5.4",
          c(kd_get("chisq", 1), kd_get("jackknife_df", 1),
            kd_get("permutation", 1)), f_kd, "rho = 1, 3 refs x 4 K=3 designs")
kurt <- kd$median_kurtosis_psi[kd$method == "jackknife_df" & kd$rho == 0 &
                                 kd$design %in% k_designs]
add("(median kurtosis 6.5–9.1 at", "6.5", min(kurt), f_kd,
    note = "median kurtosis_psi over the 4 K=3 designs; BF designs (3.4, 6.6) excluded")
add("(median kurtosis 6.5–9.1 at", "9.1", max(kurt), f_kd)
add("Monte Carlo standard errors are about 0.3 percentage points near 5%",
    "0.3", csv(cv_file("null_7v21"))$mcse_pct[csv(cv_file("null_7v21"))$method == "lh_perm"],
    cv_file("null_7v21"), note = "mcse_pct of lh_perm at 5.0%")
se12 <- with(csv(cv_file(rev7)), mcse_pct[method %in% c("lh_hc0", "lh_perm")])
add("and 0.45 near 12%", "0.45", paste(round(se12, 3), collapse = "/"),
    cv_file(rev7), ok = all(abs(se12 - 0.45) < 0.01),
    note = "'about': mcse_pct of lh_hc0 (11.94%) and lh_perm (11.48%) in the 7 vs 21 reversed row")
add("We compared the three references in 5,000 null datasets per design", "5,000",
    unique(c(kd$n_sim[kd$design %in% k_designs],
             unlist(lapply(exch_2grp, function(cl) csv(cv_file(cl))$reps)))),
    src_cal, ok = all(c(kd$n_sim[kd$design %in% k_designs],
                        unlist(lapply(exch_2grp, function(cl) csv(cv_file(cl))$reps))) == 5000))
add("gap distribution, but subject frailty has standard deviation 0.9 in one",
    "0.9", 0.9, "data-raw/wc-compare-validation/simulate.R",
    ok = any(grepl("frail = c(A = 0.3, B = 0.9)",
                   readLines("data-raw/wc-compare-validation/simulate.R"),
                   fixed = TRUE)),
    note = "frailty SD 0.9 vs 0.3 in compare-validation generator")

# Unequal spread
add("jackknife and permutation references rejected 11.9%, 9.3% and 11.5%. With",
    "11.9", cv_get(rev7, "lh_hc0"), cv_file(rev7))
add("jackknife and permutation references rejected 11.9%, 9.3% and 11.5%. With",
    "9.3", cv_get(rev7, "lh_jk"), cv_file(rev7))
add("jackknife and permutation references rejected 11.9%, 9.3% and 11.5%. With",
    "11.5", cv_get(rev7, "lh_perm"), cv_file(rev7))
add("28 versus 84 subjects the jackknife rejected 5.7%.", "5.7",
    cv_get(rev28, "lh_jk"), cv_file(rev28))
add("rejected 56% at 7 versus 21 and 21% at 28 versus 84.", "56",
    cv_get(rev7, "ks_perm"), cv_file(rev7), note = "ks_perm")
add("rejected 56% at 7 versus 21 and 21% at 28 versus 84.", "21",
    cv_get(rev28, "ks_perm"), cv_file(rev28), note = "ks_perm")
integ <- c(cv_get(rev28, "cvm_perm"), cv_get(rev28, "rmst_perm"),
           cv_get(rev28, "rmst_jk"))
add("5.5% at 28 versus 84.", "5.5", max(integ), cv_file(rev28),
    note = "max of cvm_perm, rmst_perm, rmst_jk; 'within 5.5%' read as <= 5.5 after rounding (rmst_perm = 5.54)")

## ---------------------------------------------------------------------------
## Two-group power study (80 cells)
## ---------------------------------------------------------------------------
f_pw <- "data-raw/wc-logrank-power/results.csv"
pw <- csv(f_pw)
add("80-cell two-group power study with 25–200 subjects per", "80", nrow(pw), f_pw)
add_range("80-cell two-group power study with 25–200 subjects per", "25", "200",
          pw$n_per_group, f_pw)
add("Across the 16 null cells of an", "16", sum(pw$log_time_shift == 0), f_pw)
pw0 <- pw[pw$log_time_shift == 0, ]
add_range("reference rejected 4.7%–6.5% and the chi-square reference 5.2%–8.2%.",
          "4.7", "6.5", pct(pw0$power_rho0_jackknife), f_pw, "rho = 0")
add_range("reference rejected 4.7%–6.5% and the chi-square reference 5.2%–8.2%.",
          "5.2", "8.2", pct(pw0$power_rho0), f_pw, "rho = 0")
pwa <- pw[pw$log_time_shift != 0, ]
loss <- 100 * (1 - mean(pwa$power_rho0_jackknife) / mean(pwa$power_rho0))
add("Averaged over the alternatives, the jackknife's power was 4% lower", "4",
    loss, f_pw,
    note = "1 - ratio of mean powers, rho = 0, 64 alternative cells")

## ---------------------------------------------------------------------------
## Null grid (tbl-null-grid) and truncation
## ---------------------------------------------------------------------------
f_ng <- "data-raw/wc-logrank-null-grid/results-summary.csv"
f_nt <- "data-raw/wc-logrank-null-grid/results-summary-tau90.csv"
ng <- csv(f_ng); nt <- csv(f_nt)
ng0 <- ng[ng$rho == 0, ]; ng1 <- ng[ng$rho == 1, ]
add("We also varied the number of subjects and gaps per subject in 15", "15",
    nrow(ng0), f_ng)
add("exchangeable-arm null designs (@tbl-null-grid). Each cell used 2,000", "2,000",
    unique(ng$reps), f_ng, ok = all(ng$reps == 2000) && all(nt$reps == 2000))
add("datasets, about 20, 200, or 2,000 gaps per subject, a 1:3 arm", "2,000",
    paste(sort(unique(ng$m_target)), collapse = "/"), f_ng,
    ok = identical(sort(unique(ng$m_target)), c(20L, 200L, 2000L)))
add("are about 0.5 percentage points.", "0.5",
    median(ng0$jackknife_mcse[abs(ng0$jackknife_pct - 5) < 1]), f_ng,
    note = "median jackknife MC SE among cells within 1 point of 5%")
add_range("Permutation rejected 4.2%–5.9% across these exchangeable-arm cells,",
          "4.2", "5.9", ng0$permutation_pct, f_ng, "rho = 0 untruncated")
add_range("there (1.4%–2.4% for `rho = 0`), but over-rejected with 20 gaps per",
          "1.4", "2.4", ng0$jackknife_pct[ng0$n_total == 12], f_ng,
          "jackknife, 12 subjects (3 vs 9)")
add("subject at 28 and 60 subjects (7.2% and 7.6%).", "7.2",
    ng0$jackknife_pct[ng0$n_total == 28 & ng0$m_target == 20], f_ng)
add("subject at 28 and 60 subjects (7.2% and 7.6%).", "7.6",
    ng0$jackknife_pct[ng0$n_total == 60 & ng0$m_target == 20], f_ng)
nu0 <- ng0$median_nu_over_n * ng0$n_total
low <- nu0 < 20
out <- ng0$jackknife_pct < 4.4 | ng0$jackknife_pct > 6.0
add("subject at 28 and 60 subjects (7.2% and 7.6%). In the seven cells with",
    "seven", sum(low), f_ng, ok = sum(low) == 7,
    note = "median nu_hat = median_nu_over_n * n_total < 20")
add("median $\\hat\\nu < 20$, five jackknife rejection rates fell outside", "five",
    sum(low & out), f_ng, ok = sum(low & out) == 5)
add("4.4%–6.0%; all eight cells with median $\\hat\\nu \\ge 20$ were within",
    "eight", sum(!low), f_ng, ok = sum(!low) == 8 && !any(!low & out))
add_range("that range. At `rho = 1`, jackknife rejection was 3.7%–5.1% for",
          "3.7", "5.1", ng1$jackknife_pct[ng1$n_total >= 28], f_ng, "rho = 1, n >= 28")
k272 <- ng1$median_kurtosis[ng1$n_total == 272]
add("settled near 5.5 and $\\hat\\nu/n$ approached $2/(\\kappa-1) \\approx 0.44$.",
    "5.5", mean(k272), f_ng,
    ok = all(abs(k272 - 5.5) < 0.15),
    note = "rho = 1, n = 272 median kurtosis (5.58-5.61); 'near 5.5'")
add("settled near 5.5 and $\\hat\\nu/n$ approached $2/(\\kappa-1) \\approx 0.44$.",
    "0.44", mean(ng1$median_nu_over_n[ng1$n_total == 272]), f_ng,
    note = "rho = 1, n = 272 median nu/n (mean over 3 gap counts)")
nt0 <- nt[nt$rho == 0 & nt$tau_q == 0.9, ]
add_range("gaps, the `rho = 0` jackknife rejected 4.0%–5.9% for at least 28 subjects,",
          "4.0", "5.9", nt0$jackknife_pct[nt0$n_total >= 28], f_nt)
add("including 5.8% and 5.9% in the two cells that over-rejected without",
    "5.8", nt0$jackknife_pct[nt0$n_total == 28 & nt0$m_target == 20], f_nt)
add("including 5.8% and 5.9% in the two cells that over-rejected without",
    "5.9", nt0$jackknife_pct[nt0$n_total == 60 & nt0$m_target == 20], f_nt)

f_tp <- "data-raw/wc-logrank-truncation-power/results-2000-999-summary.csv"
tp <- csv(f_tp)
tn <- tp[tp$scenario == "null", ]
add("200 gaps (2,000 new datasets each) gave 4.2%–7.0% with truncation and",
    "2,000", unique(tp$reps), f_tp, ok = all(tp$reps == 2000))
add_range("200 gaps (2,000 new datasets each) gave 4.2%–7.0% with truncation and",
          "4.2", "7.0", tn$jackknife_pct[tn$tau == "q90"], f_tp, "jackknife, q90")
add_range("5.1%–7.9% without; the 7.0% cell (28 subjects, 20 gaps) has median",
          "5.1", "7.9", tn$jackknife_pct[tn$tau == "none"], f_tp, "jackknife, none")
add("$\\hat\\nu \\approx 16$, where we recommend permutation for exchangeable arms.", "16",
    tn$median_nu_hat[tn$tau == "q90" & tn$n_total == 28 & tn$m_target == 20], f_tp)
cost <- function(scen, q) {
  a <- tp[tp$scenario == scen & tp$tau == "none", ]
  b <- tp[tp$scenario == scen & tp$tau == q, ]
  m <- merge(a, b, by = c("n_total", "m_target"))
  m$permutation_pct.x - m$permutation_pct.y
}
add("replication, truncation at the 90th percentile cost at most 1.9 percentage",
    "1.9", max(cost("scale", "q90")), f_tp, note = "permutation, scale")
add_range("stretched by 1.5, and 1.3–5.5 points when only its long gaps were; the",
          "1.3", "5.5", cost("long", "q90"), f_tp, "permutation, long, q90")
add("75th percentile cost up to 14.3 points.", "14.3",
    max(cost("scale", "q75"), cost("long", "q75")), f_tp, note = "permutation")

## ---------------------------------------------------------------------------
## PSG-shaped simulation (tbl-psg)
## ---------------------------------------------------------------------------
f_psg <- "data-raw/psg-validation-results.csv"
psg <- csv(f_psg)
pg <- function(d, m, a) 100 * psg$rejection_rate[psg$design == d &
                                                   psg$method == m &
                                                   psg$alternative == a]
pgse <- function(d, m, a) 100 * psg$monte_carlo_se[psg$design == d &
                                                     psg$method == m &
                                                     psg$alternative == a]
add("frailty. The 1.25 and 0.80 treatment multipliers are reciprocal shifts",
    "1.25", 1.25, "data-raw/psg-validation-simulations.R",
    ok = any(grepl("c(1, 1.25, .8)", readLines("data-raw/psg-validation-simulations.R"),
                   fixed = TRUE)))
add("on the log-gap scale. Each design–alternative cell has 10,000 datasets.",
    "10,000", unique(psg$n_sim), f_psg, ok = all(psg$n_sim == 10000))
add("Paired tests use 999 random swaps.", "999", unique(psg$B), f_psg,
    ok = all(psg$B == 999))
psg_src <- readLines("data-raw/psg-validation-simulations.R")
add("The independent two-arm PSG-shaped simulation has 7 control and 21", "7", 7,
    "data-raw/psg-validation-simulations.R",
    ok = any(grepl("n_control = 7", psg_src, fixed = TRUE)) &&
      any(grepl("n_treatment = 21", psg_src, fixed = TRUE)))
add("states, and 420–800 minute recording windows. Paired visits share subject",
    "420", 420, "data-raw/psg-validation-simulations.R",
    ok = any(grepl("pmin(800, pmax(420", psg_src, fixed = TRUE)))
pv <- "paired_visits"; iu <- "independent_unequal_arms"
add("Under the null, paired permutation rejected 5.16% for `rho = 0` and 5.03%",
    "5.16", pg(pv, "paired_perm_rho0", "null"), f_psg)
add("Under the null, paired permutation rejected 5.16% for `rho = 0` and 5.03%",
    "5.03", pg(pv, "paired_perm_rho1", "null"), f_psg)
add("5.77% (Monte Carlo SE 0.23 percentage points; 95% binomial interval",
    "5.77", pg(iu, "wc_rho0", "null"), f_psg)
add("5.77% (Monte Carlo SE 0.23 percentage points; 95% binomial interval",
    "0.23", pgse(iu, "wc_rho0", "null"), f_psg)
ci <- 100 * binom.test(round(psg$rejection_rate[psg$design == iu &
                                                  psg$method == "wc_rho0" &
                                                  psg$alternative == "null"] * 1e4),
                       1e4)$conf.int
add("5.32%–6.25%), while `rho = 1` rejected 4.81%. The former is modest",
    "5.32", ci[1], f_psg, note = "Clopper-Pearson")
add("5.32%–6.25%), while `rho = 1` rejected 4.81%. The former is modest",
    "6.25", ci[2], f_psg, note = "Clopper-Pearson")
add("5.32%–6.25%), while `rho = 1` rejected 4.81%. The former is modest",
    "4.81", pg(iu, "wc_rho1", "null"), f_psg)
add("Its Zhao pooled-risk log-rank row has the same p-values algebraically.",
    "same", 0, f_psg,
    ok = all(pg(iu, "zhao", "null") == pg(iu, "wc_rho0", "null"),
             pg(iu, "zhao", "longer_bouts") == pg(iu, "wc_rho0", "longer_bouts"),
             pg(iu, "zhao", "shorter_bouts") == pg(iu, "wc_rho0", "shorter_bouts")),
    note = "identical rejection rates in all three alternatives")
add("37.3% and 41.5%; paired `rho = 1` rejection was 42.5% and 47.6%.", "37.3",
    pg(pv, "paired_perm_rho0", "longer_bouts"), f_psg)
add("37.3% and 41.5%; paired `rho = 1` rejection was 42.5% and 47.6%.", "41.5",
    pg(pv, "paired_perm_rho0", "shorter_bouts"), f_psg)
add("37.3% and 41.5%; paired `rho = 1` rejection was 42.5% and 47.6%.", "42.5",
    pg(pv, "paired_perm_rho1", "longer_bouts"), f_psg)
add("37.3% and 41.5%; paired `rho = 1` rejection was 42.5% and 47.6%.", "47.6",
    pg(pv, "paired_perm_rho1", "shorter_bouts"), f_psg)
add("Independent-arm `rho = 0` rejection was 17.1% and 9.3%; `rho = 1`", "17.1",
    pg(iu, "wc_rho0", "longer_bouts"), f_psg)
add("Independent-arm `rho = 0` rejection was 17.1% and 9.3%; `rho = 1`", "9.3",
    pg(iu, "wc_rho0", "shorter_bouts"), f_psg)
add("rejection was 12.2% and 11.0%.", "12.2", pg(iu, "wc_rho1", "longer_bouts"), f_psg)
add("rejection was 12.2% and 11.0%.", "11.0", pg(iu, "wc_rho1", "shorter_bouts"), f_psg)
add("rejected 0.07% under the null and 4.65% and 5.12% under the", "0.07",
    pg(pv, "zhao_unpaired_sensitivity", "null"), f_psg)
add("rejected 0.07% under the null and 4.65% and 5.12% under the", "4.65",
    pg(pv, "zhao_unpaired_sensitivity", "longer_bouts"), f_psg)
add("rejected 0.07% under the null and 4.65% and 5.12% under the", "5.12",
    pg(pv, "zhao_unpaired_sensitivity", "shorter_bouts"), f_psg)

## K-group validation
f_kv <- "data-raw/wc-logrank-k-validation-results/wc-logrank-k-validation-results.csv"
kv <- csv(f_kv)
kv_src <- readLines("data-raw/wc-logrank-k-validation-simulation.R")
add("A separate K-group design used 30, 45, and 60 subjects, 360–480", "30", 30,
    "data-raw/wc-logrank-k-validation-simulation.R",
    ok = any(grepl("n = c(A = 30, B = 45, C = 60)", kv_src, fixed = TRUE)) &&
      any(grepl("runif(1, 360, 480)", kv_src, fixed = TRUE)))
add("minute windows, and 20,000 datasets per scenario. The chi-square", "20,000",
    unique(kv$n_sim), f_kv, ok = all(kv$n_sim == 20000))
add("Wald test rejected 6.8% under the null (95% binomial interval", "6.8",
    100 * kv$rejection_rate[kv$scenario == "null"], f_kv)
add("6.4%–7.1%); the ordered alternative gave 88.2% power (Monte Carlo", "6.4",
    100 * kv$ci_low[kv$scenario == "null"], f_kv)
add("6.4%–7.1%); the ordered alternative gave 88.2% power (Monte Carlo", "7.1",
    100 * kv$ci_high[kv$scenario == "null"], f_kv)
add("6.4%–7.1%); the ordered alternative gave 88.2% power (Monte Carlo", "88.2",
    100 * kv$rejection_rate[kv$scenario == "ordered"], f_kv)
add("SE 0.23 percentage points). That excess belongs to the chi-square reference; the",
    "0.23", 100 * kv$mc_se[kv$scenario == "ordered"], f_kv)

## ---------------------------------------------------------------------------
## Zhao comparison
## ---------------------------------------------------------------------------
f_z <- "docs/zhao-validation/comparison.csv"
zc <- csv(f_z)
add("The pooled-risk Zhao validation compared 120 cells with published", "120",
    nrow(zc), f_z)
add("38 cells were compatible and 82 discrepant, including all 72 power", "38",
    sum(zc$comparison == "compatible"), f_z)
add("38 cells were compatible and 82 discrepant, including all 72 power", "82",
    sum(zc$comparison == "discrepant"), f_z)
add("38 cells were compatible and 82 discrepant, including all 72 power", "72",
    sum(zc$table == "table3"), f_z,
    ok = sum(zc$table == "table3") == 72 &&
      all(zc$comparison[zc$table == "table3"] == "discrepant"))

## ---------------------------------------------------------------------------
## Renewal diagnostics (gap_frailty_test)
## ---------------------------------------------------------------------------
f_fr <- "data-raw/frailty-test-validation/results-summary.csv"
fr <- csv(f_fr)
fget <- function(sc, n, col) 100 * fr[[col]][fr$scenario == sc & fr$n == n]
add("censored serially, so we calibrate the score by simulation. In 2,000 null datasets,",
    "2,000", unique(fr$reps), f_fr, ok = all(fr$reps == 2000))
add("the two statistics rejected 5.85% and 4.5% at 20 subjects, and 5.05% and",
    "5.85", fget("null_iid", 20, "p_over"), f_fr)
add("the two statistics rejected 5.85% and 4.5% at 20 subjects, and 5.05% and",
    "4.5", fget("null_iid", 20, "p_area"), f_fr)
add("the two statistics rejected 5.85% and 4.5% at 20 subjects, and 5.05% and",
    "5.05", fget("null_iid", 60, "p_over"), f_fr)
add("4.95% at 60 subjects (Monte Carlo standard errors 0.5, 0.5, 0.5 and 0.5",
    "4.95", fget("null_iid", 60, "p_area"), f_fr)
fn <- fr[fr$scenario == "null_iid", ]
fse <- 100 * sqrt(c(fn$p_over, fn$p_area) * (1 - c(fn$p_over, fn$p_area)) / fn$reps)
add_range("4.95% at 60 subjects (Monte Carlo standard errors 0.5, 0.5, 0.5 and 0.5",
          "0.5", "0.5", fse, f_fr, "binomial SE of the four rates")
ff <- fr[grepl("^frailty", fr$scenario), ]
add("deviation 0.3 or 0.55, both statistics rejected at least 99.9% at 20 or",
    "99.9", 100 * min(ff$p_over, ff$p_area), f_fr,
    ok = 100 * min(ff$p_over, ff$p_area) >= 99.9)
add_range("19.6%–21.5% under the same renewal null. Rejection alone does not identify",
          "19.6", "21.5", pct(fn$p_boot), f_fr, "p_boot")
fs <- fr[fr$scenario == "serial_no_frailty", ]
add_range("rejected 91.5%–100% across these designs.", "91.5", "100",
          pct(c(fs$p_over, fs$p_area)), f_fr)

## ---------------------------------------------------------------------------
## wc_quantreg
## ---------------------------------------------------------------------------
f_q <- "data-raw/wc-quantreg-validation/results-summary.csv"
q <- csv(f_q)
add("1,000 simulated datasets per cell with informative gap counts, its 95%",
    "1,000", unique(q$reps), f_q, ok = all(q$reps == 1000))
add_range("94.4%–95.7% across quantiles 0.25, 0.5 and 0.75 at 40 and 100 subjects",
          "94.4", "95.7", pct(q$coverage), f_q)
add_range("(Monte Carlo standard errors about 0.6–0.7 percentage points). Weighted",
          "0.6", "0.7", 100 * sqrt(q$coverage * (1 - q$coverage) / q$reps), f_q)
add("biases had magnitude at most 0.021, against 0.012–0.032 for unweighted",
    "0.021", max(abs(q$wc_bias)), f_q)
add_range("biases had magnitude at most 0.021, against 0.012–0.032 for unweighted",
          "0.012", "0.032", abs(q$unweighted_bias), f_q)
r <- q$unweighted_sd / q$wc_sd
add_range("estimates were 14%–30% more variable at quantiles 0.25 and 0.5 but about",
          "14", "30", 100 * (r[q$tau < 0.7] - 1), f_q, "SD ratio unweighted/weighted - 1")
add("10% less variable at 0.75. Four of the 1,000 fits at 40 subjects and", "10",
    100 * mean(1 - r[q$tau == 0.75]), f_q,
    ok = all(abs(100 * (1 - r[q$tau == 0.75]) - 10) <= 2.5),
    note = sprintf("'about 10%%': per-cell %s%%",
                   paste(sprintf("%.1f", 100 * (1 - r[q$tau == 0.75])), collapse = ", ")))
add("10% less variable at 0.75. Four of the 1,000 fits at 40 subjects and", "Four",
    q$n_nonfinite[q$n == 40 & q$tau == 0.75], f_q,
    ok = q$n_nonfinite[q$n == 40 & q$tau == 0.75] == 4 &&
      sum(q$n_nonfinite) == 4)

## ---------------------------------------------------------------------------
## wc_coxph / wc_ph_test (tbl-regression)
## ---------------------------------------------------------------------------
reg_f <- sprintf("data-raw/wc-regression-validation/results-2000-%d-999-14-summary.csv",
                 c(60, 120))
reg <- do.call(rbind, lapply(1:2, function(i) cbind(csv(reg_f[i]), n = c(60, 120)[i])))
num <- function(x) as.numeric(sub(" \\(.*", "", x))
se_of <- function(x) as.numeric(sub(".*\\((.*)\\)", "\\1", x))
src_reg <- paste(reg_f, collapse = "; ")
add("in 2,000 datasets per design (@tbl-regression). `wc_coxph()` recovered the",
    "2,000", unique(reg$reps_ok), src_reg, ok = all(reg$reps_ok == 2000))
add("WC marginal log hazard ratio under positive-stable frailty (truth 0.4), with",
    "0.4", unique(reg$wc_truth[reg$design == "PH-PS"]), src_reg)
add_range("Wald coverage of 93.4%–94.0%. Without frailty, the unweighted gap-level Cox",
          "93.4", "94.0", pct(reg$wald_cover_wc[reg$design == "PH-PS"]), src_reg,
          "PH-PS, n = 60 and 120 (PH-none 93.5-93.6 also inside)")
reg_src <- readLines("data-raw/wc-regression-validation/simulate.R")
add("quantity. Each subject was capped at 1,000 completed gaps in the generator.",
    "1,000", max(reg$max_m) - 1, src_reg,
    ok = any(grepl("WC_REG_MAX_GAPS\", \"1000\"", reg_src, fixed = TRUE)) &&
      max(reg$max_m) == 1001,
    note = "max_m = 1001 records (1,000 completed + 1 censored)")
ph <- reg[reg$design %in% c("PH-none", "PH-PS"), ]
wc_checks <- c("score_proc_gauss", "score_proc_rade", "schoen_km", "schoen_log")
add_range("from 6.3% to 8.2% at 60 subjects and from 5.5% to 7.1% at 120 subjects",
          "6.3", "8.2", num(unlist(ph[ph$n == 60, wc_checks])), src_reg,
          "PH-none and PH-PS, 4 WC checks")
add_range("from 6.3% to 8.2% at 60 subjects and from 5.5% to 7.1% at 120 subjects",
          "5.5", "7.1", num(unlist(ph[ph$n == 120, wc_checks])), src_reg,
          "PH-none and PH-PS, 4 WC checks")
add_range("(Monte Carlo standard errors 0.5–0.6 percentage points). Frailty did not",
          "0.5", "0.6", se_of(unlist(ph[, wc_checks])), src_reg)
add_range("83.0%–88.9%. Against a fading effect, the score process had greater power",
          "83.0", "88.9", num(reg$zph_unweighted_naive[reg$design == "PH-PS"]),
          src_reg)
fade <- reg[reg$design == "NPH-fade", ]
add("83.0%–88.9%. Against a fading effect, the score process had greater power",
    "greater", 0, src_reg,
    ok = all(pmin(num(fade$score_proc_gauss), num(fade$score_proc_rade)) >
               pmax(num(fade$schoen_km), num(fade$schoen_log))))
tabd <- reg[reg$design %in% c("PH-none", "PH-PS", "NPH-fade"), ]
add("Rejection uses a 5% level; Monte Carlo standard errors of rejection percentages are at most 1.1 percentage points.",
    "1.1", max(se_of(unlist(tabd[, c(wc_checks, "zph_unweighted_naive")]))), src_reg,
    ok = max(se_of(unlist(tabd[, c(wc_checks, "zph_unweighted_naive")]))) <= 1.1)
add("Each design has 2,000 datasets; score-process checks use 999 multiplier draws.",
    "999", 999, src_reg, ok = all(grepl("-999-", reg_f)),
    note = "B taken from results file name")

## ---------------------------------------------------------------------------
## Huang, Luo and Follmann (2011) replication
## ---------------------------------------------------------------------------
f_h <- "data-raw/wc-cox-check-hlf/results-1000-1000-summary.csv"
f_hc <- "data-raw/wc-cox-check-hlf/comparison-with-published.csv"
f_hs <- "data-raw/wc-cox-check-hlf/comparison-summary.csv"
h <- csv(f_h); hc <- csv(f_hc); hs <- csv(f_hs)
hlf_src <- readLines("data-raw/wc-cox-check-hlf/simulate.R")
add("We also reran the published simulations of @huang2011check: 1,000 datasets",
    "1,000", unique(h$reps), f_h, ok = all(h$reps == 1000))
add("per cell, 50 or 100 subjects, within-subject correlation from 0 to 0.75 and",
    "0.75", max(h$rho), f_h,
    ok = identical(sort(unique(h$n)), c(50L, 100L)) &&
      identical(sort(unique(h$rho)), c(0, 0.25, 0.5, 0.75)))
add("about 25% of subjects without a completed gap. The comparison is the", "25", 25,
    "data-raw/wc-cox-check-hlf/simulate.R",
    ok = any(grepl("about 25% of subjects have no completed gap", hlf_src, fixed = TRUE)),
    note = "design setting in simulate.R header")
add_range("in `wc_cox_check()` rejected 4.3%–5.9% (published: 3.1%–6.3%), and the",
          "4.3", "5.9", pct(h$rej_prop[h$model == "t1a"]), f_h, "t1a")
add_range("in `wc_cox_check()` rejected 4.3%–5.9% (published: 3.1%–6.3%), and the",
          "3.1", "6.3", pct(hc$prop_pub[hc$model == "t1a"]), f_hc, "t1a published")
add_range("`wc_ph_test()` score process rejected 4.6%–7.2% (published: 4.1%–5.6%).",
          "4.6", "7.2", pct(h$rej_prop[h$model == "t2a"]), f_h, "t2a")
add_range("`wc_ph_test()` score process rejected 4.6%–7.2% (published: 4.1%–5.6%).",
          "4.1", "5.6", pct(hc$prop_pub[hc$model == "t2a"]), f_hc, "t2a published")
t2 <- hs[hs$table == 2, ]
add("0.7 percentage points of theirs on average. Against the functional-form",
    "0.7", 100 * max(abs(t2$alt_mean_diff_prop)), f_hs,
    ok = round(100 * max(abs(t2$alt_mean_diff_prop)), 1) <= 0.7,
    note = sprintf("mean diff by n: %s", paste(sprintf("%.3f", 100 * t2$alt_mean_diff_prop), collapse = ", ")))
t1 <- hs[hs$table == 1, ]
add("published, by 6.1 and 5.3 points with 50 subjects and by 2.0 and 2.4 points",
    "6.1", 100 * t1$alt_mean_diff_prop[t1$n == 50], f_hs)
add("published, by 6.1 and 5.3 points with 50 subjects and by 2.0 and 2.4 points",
    "5.3", 100 * t1$alt_mean_diff_lwy[t1$n == 50], f_hs)
add("published, by 6.1 and 5.3 points with 50 subjects and by 2.0 and 2.4 points",
    "2.0", 100 * t1$alt_mean_diff_prop[t1$n == 100], f_hs)
add("published, by 6.1 and 5.3 points with 50 subjects and by 2.0 and 2.4 points",
    "2.4", 100 * t1$alt_mean_diff_lwy[t1$n == 100], f_hs)
add("6.4 against 5.6 points with 50 subjects, and 8.2 against 8.6 with 100. The",
    "6.4", 100 * t1$alt_mean_gain_ours[t1$n == 50], f_hs)
add("6.4 against 5.6 points with 50 subjects, and 8.2 against 8.6 with 100. The",
    "5.6", 100 * t1$alt_mean_gain_pub[t1$n == 50], f_hs)
add("6.4 against 5.6 points with 50 subjects, and 8.2 against 8.6 with 100. The",
    "8.2", 100 * t1$alt_mean_gain_ours[t1$n == 100], f_hs)
add("6.4 against 5.6 points with 50 subjects, and 8.2 against 8.6 with 100. The",
    "8.6", 100 * t1$alt_mean_gain_pub[t1$n == 100], f_hs)
add_range("weighted Schoenfeld test was slightly liberal (5.7%–7.3%) but more powerful",
          "5.7", "7.3", pct(h$rej_schoen[h$model == "t2a"]), f_h, "t2a")
add_range("against a log-time effect (69.8%–96.0%, against 53.8%–92.0% for the score",
          "69.8", "96.0", pct(h$rej_schoen[h$model == "t2b"]), f_h, "t2b Schoenfeld")
add_range("against a log-time effect (69.8%–96.0%, against 53.8%–92.0% for the score",
          "53.8", "92.0", pct(h$rej_prop[h$model == "t2b"]), f_h, "t2b score process")
z50 <- h[h$model == "t2a" & h$n == 50, ]; z100 <- h[h$model == "t2a" & h$n == 100, ]
add("grew, from 6.3% to 33.6% with 50 subjects and from 5.5% to 37.8% with 100. The",
    "6.3", pct(z50$rej_zph[z50$rho == 0]), f_h)
add("grew, from 6.3% to 33.6% with 50 subjects and from 5.5% to 37.8% with 100. The",
    "33.6", pct(z50$rej_zph[z50$rho == 0.75]), f_h)
add("grew, from 6.3% to 33.6% with 50 subjects and from 5.5% to 37.8% with 100. The",
    "5.5", pct(z100$rej_zph[z100$rho == 0]), f_h)
add("grew, from 6.3% to 33.6% with 50 subjects and from 5.5% to 37.8% with 100. The",
    "37.8", pct(z100$rej_zph[z100$rho == 0.75]), f_h)
add_range("7.1%–8.9% under the null, so it is not the default. The global check was",
          "7.1", "8.9", pct(h$rej_prop_std[h$model == "t1a"]), f_h, "t1a rej_prop_std")
add_range("conservative (2.6%–4.7%).", "2.6", "4.7",
          pct(h$rej_global[h$model == "t1a"]), f_h, "t1a rej_global")

## ---------------------------------------------------------------------------
## AFT check
## ---------------------------------------------------------------------------
f_a <- "data-raw/wc-aft-check/results-1000-400-200-summary.csv"
a <- csv(f_a)
aft_src <- readLines("data-raw/wc-aft-check/simulate.R")
an <- a[a$scenario == "aft" & a$param == 0, ]
add("$Z_i \\sim N(2, 1)$, standard normal errors split into subject and gap parts",
    "2", 2, "data-raw/wc-aft-check/simulate.R",
    ok = any(grepl("Z_i ~ N(2, 1)", aft_src, fixed = TRUE)))
add("subjects without an event, and 100 or 200 subjects (1,000 datasets per null",
    "1,000", unique(an$reps), f_a,
    ok = all(an$reps == 1000) && identical(sort(unique(a$n)), c(100L, 200L)) &&
      identical(sort(unique(a$noevent_target)), c(0.2, 0.4)))
add("cell, 400 per alternative, 200 refits per test). Under the AFT model the",
    "400", unique(a$reps[!(a$scenario == "aft" & a$param == 0)]), f_a,
    ok = all(a$reps[!(a$scenario == "aft" & a$param == 0)] == 400))
add("cell, 400 per alternative, 200 refits per test). Under the AFT model the",
    "200", 200, f_a, ok = grepl("-200-summary", f_a),
    note = "B from file name results-<null>-<alt>-<B>")
add_range("functional-form check rejected 5.2%–8.4%, and its standardized version",
          "5.2", "8.4", pct(an$rej_aft_ff), f_a, "aft null, 8 cells")
add_range("2.3%–5.2%. The standardized version was the more powerful: 33.2%–72.8% at",
          "2.3", "5.2", pct(an$rej_aft_ff_std), f_a, "aft null")
g2 <- a[a$scenario == "aft" & a$param == 0.2, ]
g4 <- a[a$scenario == "aft" & a$param == 0.4, ]
add_range("2.3%–5.2%. The standardized version was the more powerful: 33.2%–72.8% at",
          "33.2", "72.8", pct(g2$rej_aft_ff_std), f_a, "gamma 0.2")
add_range("$\\gamma = 0.2$ and 77.0%–98.5% at $\\gamma = 0.4$, against 29.0%–59.5% and",
          "77.0", "98.5", pct(g4$rej_aft_ff_std), f_a, "gamma 0.4")
add_range("$\\gamma = 0.2$ and 77.0%–98.5% at $\\gamma = 0.4$, against 29.0%–59.5% and",
          "29.0", "59.5", pct(g2$rej_first_ff_std), f_a, "first gaps std, gamma 0.2")
add_range("68.2%–96.8% for the same check on first gaps only, which is the check of",
          "68.2", "96.8", pct(g4$rej_first_ff_std), f_a, "first gaps std, gamma 0.4")
ap <- a[a$scenario == "ph", ]
add_range("80.2%–97.2%, while `wc_cox_check()` rejected 5.5%–8.2% and `wc_ph_test()`",
          "80.2", "97.2", pct(ap$rej_aft_ff), f_a, "ph scenario")
add_range("80.2%–97.2%, while `wc_cox_check()` rejected 5.5%–8.2% and `wc_ph_test()`",
          "5.5", "8.2", pct(ap$rej_cox_ff), f_a, "ph scenario")
add_range("5.0%–5.8%. Under the log-normal AFT null, `wc_ph_test()` rejected",
          "5.0", "5.8", pct(ap$rej_cox_ph), f_a, "ph scenario")
add_range("33.5%–84.8%. Two further alternatives gave weak signals. Gaps that lengthened",
          "33.5", "84.8", pct(an$rej_cox_ph), f_a, "aft null, 8 cells")
at <- a[a$scenario == "trend", ]
add_range("with episode number were not detected (4.5%–9.8%); in this design the number",
          "4.5", "9.8", pct(at$rej_aft_ff), f_a,
          "trend, rej_aft_ff (std version gives 3.0-6.25)")
ac <- a[a$scenario == "cure", ]
add_range("30.2%–47.8% and `wc_ph_test()` 97.8%–100%. The standardized global AFT check",
          "30.2", "47.8", pct(ac$rej_aft_ff), f_a, "cure")
add_range("30.2%–47.8% and `wc_ph_test()` 97.8%–100%. The standardized global AFT check",
          "97.8", "100", pct(ac$rej_cox_ph), f_a, "cure")
add_range("almost never rejected (0%–0.2% under the null), as @choi2024 also found for",
          "0", "0.2", pct(an$rej_aft_gl_std), f_a, "aft null")

## ---------------------------------------------------------------------------
## Two-covariate PH design (Lee et al. 2019)
## ---------------------------------------------------------------------------
f_l <- "data-raw/wc-ph-two-covariate/results-1000-1000-summary.csv"
l <- csv(f_l)
lee_src <- readLines("data-raw/wc-ph-two-covariate/simulate.R")
add("subjects, correlation 0 or 0.5, 30% of subjects without an event, 1,000", "1,000",
    unique(l$reps), f_l,
    ok = all(l$reps == 1000) && identical(sort(unique(l$n)), c(100L, 200L)) &&
      identical(sort(unique(l$rho)), c(0, 0.5)) &&
      any(grepl("target = 0.3", lee_src, fixed = TRUE)),
    note = "reps, n, rho from results; 30% no-event target from simulate.R")
ln <- l[l$model == "null", ]; la <- l[l$model == "a", ]; lb <- l[l$model == "b", ]
add_range("datasets per cell). The `wc_ph_test()` score process rejected 5.4%–7.2% under",
          "5.4", "7.2", pct(unlist(ln[, c("rej_score_z1", "rej_score_z2", "rej_score_gl")])),
          f_l, "null, z1/z2/global")
add_range("$Z_1$ changed with $\\log t$, it rejected for $Z_1$ in 88.7%–99.6% of datasets",
          "88.7", "99.6", pct(la$rej_score_z1), f_l)
add_range("and for $Z_2$ in 5.7%–7.8%. When the effect of $Z_2$ vanished after",
          "5.7", "7.8", pct(la$rej_score_z2), f_l)
add_range("$t = 0.7$, it rejected for $Z_2$ in 17.6%–34.0% and for $Z_1$ in 5.4%–7.2%.",
          "17.6", "34.0", pct(lb$rej_score_z2), f_l)
add_range("$t = 0.7$, it rejected for $Z_2$ in 17.6%–34.0% and for $Z_1$ in 5.4%–7.2%.",
          "5.4", "7.2", pct(lb$rej_score_z1), f_l)
add_range("The first-gap check was less powerful (75.7%–97.9% and 10.6%–21.7%).",
          "75.7", "97.9", pct(la$rej_first_z1), f_l)
add_range("The first-gap check was less powerful (75.7%–97.9% and 10.6%–21.7%).",
          "10.6", "21.7", pct(lb$rej_first_z2), f_l)
lnc <- ln[ln$rho == 0.5, ]
add_range("Naive `cox.zph` rejected 14.6%–24.7% under the null with correlated gaps and",
          "14.6", "24.7", pct(unlist(lnc[, c("rej_zph_z1", "rej_zph_z2", "rej_zph_gl")])),
          f_l, "null, rho = 0.5, z1/z2/global")
add_range("attributed the second violation to $Z_1$ in 37.4%–41.3% of datasets.",
          "37.4", "41.3", pct(lb$rej_zph_z1[lb$rho == 0.5]), f_l, "model b, rho = 0.5")

## ---------------------------------------------------------------------------
## Timing (fig-timing)
## ---------------------------------------------------------------------------
f_t <- "data-raw/timing/results.csv"
tm <- csv(f_t)
t16 <- tm[tm$n == 1600, ]
add("At 1,600 subjects and 227,243 gap records, the asymptotic and jackknife",
    "227,243", t16$gaps, f_t, ok = t16$gaps == 227243)
add("references each took less than 0.5 seconds; 999 rank-test permutations",
    "0.5", max(t16$asym, t16$jk), f_t, ok = max(t16$asym, t16$jk) < 0.5)
add("took 4.3 seconds. Permutation time grows roughly quadratically in subject",
    "4.3", t16$perm999, f_t)
add("took 4.3 seconds. Permutation time grows roughly quadratically in subject",
    "quadratically", round(t16$perm999 / tm$perm999[tm$n == 800], 2), f_t,
    ok = abs(log2(t16$perm999 / tm$perm999[tm$n == 800]) - 2) < 0.3,
    note = "time ratio for doubling 800 -> 1,600 subjects")
add("Permutation warns above 2,000 subjects", "2,000", 2000, "R/utils.R",
    ok = any(grepl("perm_warn_n\", 2000)", readLines("R/utils.R"), fixed = TRUE)),
    note = "package option default")
add("references warn when the smaller arm has fewer than 15 subjects", "15", 15,
    "R/utils.R", ok = any(grepl("min_arm\", 15)", readLines("R/utils.R"), fixed = TRUE)))
add("$\\hat\\nu < 20$ (`recurSurvTests.min_nu`).", "20", 20, "R/utils.R",
    ok = any(grepl("min_nu\", 20)", readLines("R/utils.R"), fixed = TRUE)))

## ---------------------------------------------------------------------------
## Discussion pilot (time-of-night drift)
## ---------------------------------------------------------------------------
f_tod <- "data-raw/exploratory/dense-pilots/tod-check-results.csv"
tod <- csv(f_tod)
tg <- function(d, col) 100 * tod[[col]][tod$design == d]
add("separate 1,000-dataset decomposition with the same conditional gap",
    "1,000", unique(tod$reps), f_tod, ok = all(tod$reps == 1000))
add("chi-square reference to reject 42.5% (Monte Carlo SE 1.56 percentage", "42.5",
    tg("unequal_drift", "rejection"), f_tod)
add("chi-square reference to reject 42.5% (Monte Carlo SE 1.56 percentage", "1.56",
    tg("unequal_drift", "mc_se"), f_tod)
add("points); removing drift while retaining unequal windows gave 4.9% (0.68),",
    "4.9", tg("unequal_stationary", "rejection"), f_tod)
add("points); removing drift while retaining unequal windows gave 4.9% (0.68),",
    "0.68", tg("unequal_stationary", "mc_se"), f_tod)
add("and equalizing windows while retaining drift gave 5.1% (0.70). The 42.5%",
    "5.1", tg("equal_drift", "rejection"), f_tod)
add("and equalizing windows while retaining drift gave 5.1% (0.70). The 42.5%",
    "0.70", tg("equal_drift", "mc_se"), f_tod)

## ---------------------------------------------------------------------------
## Remaining design settings and qualitative claims
## ---------------------------------------------------------------------------
add("subjects. These are single-run, machine-specific timings (@fig-timing).",
    "single-run", nrow(tm), f_t, ok = !anyDuplicated(tm$n))
add("count for this implementation, and the package warns above 2,000", "2,000",
    2000, "R/utils.R",
    ok = any(grepl("perm_warn_n\", 2000)", readLines("R/utils.R"), fixed = TRUE)))
add("has fewer than 15 subjects.", "15", 15,
    "R/utils.R", ok = any(grepl("min_arm\", 15)", readLines("R/utils.R"), fixed = TRUE)))
add("as above, follow-up scaled to each subject's median gap, 20% or 40% of", "40",
    paste(sort(unique(a$noevent_target)), collapse = "/"), f_a,
    ok = identical(sort(unique(a$noevent_target)), c(0.2, 0.4)))
add("with only one covariate violating proportional hazards (100 or 200", "200",
    paste(sort(unique(l$n)), collapse = "/"), f_l,
    ok = identical(sort(unique(l$n)), c(100L, 200L)))
kd_src <- readLines("data-raw/wc-logrank-k-diagnostics/simulate.R")
add("with 999 permutations per dataset (@tbl-calibration). The K-group", "999", 999,
    "data-raw/wc-logrank-k-diagnostics/simulate.R; data-raw/wc-compare-validation/simulation.sbatch",
    ok = any(grepl("WC_K_DIAGNOSTIC_B\", \"999\"", kd_src, fixed = TRUE)) &&
      any(grepl("WC_COMPARE_B:-999", readLines("data-raw/wc-compare-validation/simulation.sbatch"),
                fixed = TRUE)),
    note = "defaults in the driver scripts; B is not stored in the summaries")
add("designs reuse the generator above with 30/45/60, 45/45/45, 60/90/120",
    "60/90/120", "30/45/60 45/45/45 60/90/120 120/180/240",
    "data-raw/wc-logrank-k-diagnostics/simulate.R",
    ok = all(sapply(c("n = c(A = 30L, B = 45L, C = 60L)", "n = c(A = 45L, B = 45L, C = 45L)",
                      "n = c(A = 60L, B = 90L, C = 120L)", "n = c(A = 120L, B = 180L, C = 240L)"),
                    function(p) any(grepl(p, kd_src, fixed = TRUE)))) &&
      identical(sort(unique(kd$n_total[kd$design %in% k_designs])), c(135L, 270L, 540L)))
add("and 120/180/240 subjects. The two-group designs use 360–480 minute", "360",
    "360-480", "data-raw/wc-compare-validation/gen.R",
    ok = any(grepl("win = c(360, 480)", readLines("data-raw/wc-compare-validation/gen.R"),
                   fixed = TRUE)))
loss_n <- tapply(pwa$power_rho0_jackknife, pwa$n_per_group, mean) /
  tapply(pwa$power_rho0, pwa$n_per_group, mean)
add("mostly with 25 subjects per arm, where part of the chi-square", "25",
    names(which.min(loss_n)), f_pw, ok = names(which.min(loss_n)) == "25",
    note = sprintf("relative loss by n: %s",
                   paste(sprintf("%.1f%%", 100 * (1 - loss_n)), collapse = ", ")))
ng_src <- readLines("data-raw/wc-logrank-null-grid/simulate.R")
add("allocation, and 999 permutations. Monte Carlo standard errors near 5%", "999", 999,
    "data-raw/wc-logrank-null-grid/simulate.R",
    ok = any(grepl("GRID_B\", \"999\"", ng_src, fixed = TRUE)) &&
      any(grepl("arms 1:3", ng_src, fixed = TRUE)),
    note = "default in simulate.R; the sbatch does not override it")
k_by_n <- tapply(ng0$median_kurtosis, list(ng0$m_target, ng0$n_total), identity)
add("At `rho = 0` without truncation, kurtosis grew with subject count,", "grew",
    "monotone in n for each gap count", f_ng,
    ok = all(apply(k_by_n, 1, function(z) all(diff(z) > 0))))
add("$\\hat\\nu/n$ approached $2/(\\kappa-1) \\approx 0.44$.", "0.44",
    2 / (mean(k272) - 1), f_ng, note = "2/(kappa - 1) at n = 272, rho = 1")

## ---------------------------------------------------------------------------
## Executable AFT example (numbers stated in prose about chunk output)
## ---------------------------------------------------------------------------
chunk_start <- grep("#| label: aft-example", qmd, fixed = TRUE)
if (length(chunk_start) == 1L) {
  chunk_end <- chunk_start + which(grepl("^```", qmd[-seq_len(chunk_start)]))[1]
  code <- qmd[(chunk_start + 1L):(chunk_end - 1L)]
  ex <- new.env()
  if (!"package:recurSurvTests" %in% search() && file.exists("DESCRIPTION") &&
      requireNamespace("pkgload", quietly = TRUE)) {
    suppressMessages(pkgload::load_all(".", quiet = TRUE))
  } else {
    library(recurSurvTests)
  }
  options(recurSurvTests.min_arm = 0, recurSurvTests.min_nu = 0)
  code[length(code)] <- paste("aft_chk <-", code[length(code) - 1L], code[length(code)])
  code <- code[-(length(code) - 1L)]
  utils::capture.output(eval(parse(text = code), envir = ex))
  b <- unname(ex$aft_fit$coefficients[1])
  add("`x` shortens a typical gap by about 44%, against a true ratio of", "44",
      100 * (1 - exp(b)), qmd_file, note = "aft-example chunk re-run")
  add("$e^{-0.5} = 0.61$, and neither check rejects. The simulation section",
      "0.61", exp(-0.5), qmd_file)
  add("$e^{-0.5} = 0.61$, and neither check rejects. The simulation section",
      "neither", paste(signif(ex$aft_chk$table$p.value, 3), collapse = "/"), qmd_file,
      ok = all(ex$aft_chk$table$p.value > 0.05))
}

## ---------------------------------------------------------------------------
## Newcastle data description
## ---------------------------------------------------------------------------
f_nc <- "data/newcastle_bouts.rda"
nc_env <- new.env()
load(f_nc, envir = nc_env)
ncb <- nc_env$newcastle_bouts
add("The Newcastle data contain one PSG night for each of 28 adults, scored in",
    "28", length(unique(ncb$id)), f_nc)
add("The Newcastle data contain one PSG night for each of 28 adults, scored in",
    "adults", paste("min age", min(ncb$age)), f_nc, ok = min(ncb$age) >= 18)
add("30-second epochs [@newcastle2018; @vanhees2015]. We define a sleep bout as a",
    "30-second", "every gap a multiple of 0.5 min", f_nc,
    ok = all(abs(2 * ncb$gap - round(2 * ncb$gap)) < 1e-8))

## ---------------------------------------------------------------------------
## Results files read by R chunks: path present in the qmd, file tracked
## ---------------------------------------------------------------------------
chunk_files <- c("data-raw/timing/results.csv",
                 "data-raw/psg-validation-results.csv",
                 "data-raw/wc-logrank-k-diagnostics/results.csv",
                 "data-raw/wc-logrank-null-grid/results-summary.csv",
                 "data-raw/wc-logrank-null-grid/results-summary-tau90.csv",
                 reg_f, cv_file(c(exch_2grp, "bf_7v21", rev7, rev28)))
for (f in chunk_files) {
  pattern <- if (grepl("wc-regression-validation", f))
    "results-2000-%d-999-14-summary.csv" else if (grepl("wc-compare-validation", f))
    "data-raw/wc-compare-validation/results" else f
  pattern <- sub("^data-raw/wc-logrank-null-grid/", "", pattern)
  ln <- grep(pattern, qmd, fixed = TRUE)
  claims[[length(claims) + 1L]] <- data.frame(
    line = if (length(ln)) paste(ln, collapse = ",") else NA_character_,
    quote = paste("chunk reads", basename(f)), stated = "file",
    recomputed = if (file.exists(f)) "exists" else "missing", source = f,
    tracked = f %in% tracked,
    match = length(ln) > 0 && file.exists(f) && f %in% tracked,
    note = "R chunk input", stringsAsFactors = FALSE)
}

## ---------------------------------------------------------------------------
## Informative gap counts (AFT), cure fraction and informative dropout
## ---------------------------------------------------------------------------
f_ic <- "data-raw/wc-aft-informative-counts/results-1000-400-200-summary.csv"
ic <- csv(f_ic)
ic_chk <- c("rej_aft_ff", "rej_aft_gl", "rej_aft_ff_std", "rej_first_ff",
            "rej_first_gl", "rej_first_ff_std")
add_range("$e^{0.5(Z_i - 2)}$, 400 datasets per cell), the same trend moved the all-gap",
          "400", "400", ic$reps[ic$param > 0], f_ic)
add_range("estimate from $-1.00$ to between $-0.93$ and $-0.89$, while the first-gap",
          "-0.93", "-0.89", ic$beta_aft[ic$param > 0], f_ic)
add("estimate from $-1.00$ to between $-0.93$ and $-0.89$, while the first-gap",
    "-1.00", mean(ic$beta_aft[ic$param == 0]), f_ic, note = "null mean")
add_range("estimate (`gaps = \"first\"`) stayed between $-1.01$ and $-1.00$. The residual",
          "-1.01", "-1.00", ic$beta_first[ic$param > 0], f_ic)
add_range("checks still rejected only 1.0%–9.2%, close to their null rates of",
          "1.0", "9.2", pct(unlist(ic[ic$param > 0, ic_chk])), f_ic)
add_range("1.8%–8.6%. Comparing the all-gap and first-gap estimates, as",
          "1.8", "8.6", pct(unlist(ic[ic$param == 0, ic_chk])), f_ic)

f_cu <- "data-raw/wc-logrank-cure/results-2000-499-summary.csv"
cu <- csv(f_cu)
add_range("arm never recurred, `wc_logrank()` with `rho = 0` rejected 4.5%–6.0% with the",
          "4.5", "6.0", cu$p_jackknife_r0[cu$scenario == "null20"], f_cu)
add_range("jackknife reference and 3.9%–5.0% by permutation (2,000 datasets per cell, 40",
          "3.9", "5.0", cu$p_permutation_r0[cu$scenario == "null20"], f_cu)
add_range("jackknife reference and 3.9%–5.0% by permutation (2,000 datasets per cell, 40",
          "2,000", "2,000", cu$reps, f_cu)
add_range("30%) changes the WC target and was detected in 29.6%–85.2% of datasets.",
          "29.6", "85.2", cu$p_jackknife_r0[cu$scenario == "cure"], f_cu,
          note = "jackknife rho = 0")

f_do <- "data-raw/wc-dropout/results-1000-summary.csv"
do <- csv(f_do)
indep <- do$alpha_a == 0 & do$alpha_b == 0
add("was unbiased (absolute bias at most 0.003) and normal-approximation 95%",
    "0.003", max(abs(unlist(do[indep, grep("^bias_", names(do))]))), f_do,
    ok = max(abs(unlist(do[indep, grep("^bias_", names(do))]))) <= 0.003)
add_range("intervals covered 95.2%–99.2%. With $\\alpha = 1$, where subjects with long gaps",
          "95.2", "99.2", unlist(do[indep, grep("^cover_", names(do))]), f_do)
a1 <- c(do$bias_b_q75[do$alpha_b == 1], do$bias_a_q75[do$alpha_a == 1])
c1 <- c(do$cover_b_q75[do$alpha_b == 1], do$cover_a_q75[do$alpha_a == 1])
add_range("$-0.032$ and coverage fell to 90.7%–92.9%; with $\\alpha = 2$ the bias was",
          "90.7", "92.9", c1, f_do)
add("leave early, the curve at the 75th percentile was biased by $-0.024$ to",
    "-0.024", max(a1), f_do)
add("$-0.032$ and coverage fell to 90.7%–92.9%; with $\\alpha = 2$ the bias was",
    "-0.032", min(a1), f_do)
a2 <- do$alpha_b == 2
add("$-0.064$ to $-0.072$ and coverage 69.9%–81.4%. When only one arm had",
    "-0.064", max(do$bias_b_q75[a2]), f_do)
add("$-0.064$ to $-0.072$ and coverage 69.9%–81.4%. When only one arm had",
    "-0.072", min(do$bias_b_q75[a2]), f_do)
add_range("$-0.064$ to $-0.072$ and coverage 69.9%–81.4%. When only one arm had",
          "69.9", "81.4", do$cover_b_q75[a2], f_do)
add_range("$\\alpha = 2$, the `rho = 0` jackknife test rejected 13.1%–20.7% with identical",
          "13.1", "20.7", do$rej_jk_r0[a2 & do$mult_b == 1], f_do)
add_range("and a true 1.25-fold gap effect in that arm was masked (5.0%–6.4% rejection",
          "5.0", "6.4", do$rej_jk_r0[a2 & do$mult_b == 1.25], f_do)
add_range("against 17.2%–31.9% with independent dropout). The same dependence in both",
          "17.2", "31.9", do$rej_jk_r0[indep & do$mult_b == 1.25], f_do)
add_range("arms ($\\alpha = 1$) left the size at 5.3%–6.0%.",
          "5.3", "6.0", do$rej_jk_r0[do$alpha_a == 1 & do$mult_b == 1], f_do)

## ---------------------------------------------------------------------------
## Report
## ---------------------------------------------------------------------------
f_rc <- "data-raw/ss-rcif-causes/results-1000-499-summary.csv"
f_rj <- "data-raw/ss-rcif-causes/results-jackknife-1000-summary.csv"
f_vc <- "data-raw/ss-rcif-causes/variance-check-400-199-summary.csv"
f_cr <- "data-raw/wc-logrank-crossing/results-1000-999-summary.csv"
rc <- csv(f_rc); rj <- csv(f_rj); vc <- csv(f_vc); cr <- csv(f_cr)
add("rare (10%), and crossing scenarios each used 1,000 datasets at 50, 100, and",
    "1,000", unique(rc$reps), f_rc, ok = all(rc$reps == 1000))
add("rare (10%), and crossing scenarios each used 1,000 datasets at 50, 100, and",
    "10", 100 * mean(rc$frac_A[rc$scenario == "rare"]), f_rc,
    ok = abs(100 * mean(rc$frac_A[rc$scenario == "rare"]) - 10) < 1)
add("rare (10%), and crossing scenarios each used 1,000 datasets at 50, 100, and",
    "50", min(rc$n), f_rc)
add("rare (10%), and crossing scenarios each used 1,000 datasets at 50, 100, and",
    "100", rc$n[rc$n == 100][1], f_rc)
add("200 subjects. With the default shared weighting, the largest absolute",
    "200", max(rc$n), f_rc)
add("estimator bias was 0.013, and cause increments were additive.", "0.013",
    max(abs(unlist(rc[grep("^bias[AB]_shared_paper", names(rc))]))), f_rc)
add("Under the literal reading of the printed Equation 15, bias reached 0.15",
    "0.15", max(abs(unlist(rc[grep("^bias[AB]_literal_paper", names(rc))]))), f_rc)
eq <- rj[rj$scenario == "equal", ]
add_range("4.7%–6.5% under equality (mean 5.5% across sample sizes)",
          "4.7", "6.5", eq$rej_jk_tauInf, f_rj)
add("mean 5.5% across sample sizes", "5.5", mean(eq$rej_jk_tauInf), f_rj)
add_range("6.8%–8.9% for the optional bootstrap", "6.8", "8.9", eq$rej_boot, f_rj)
add("standard error was about 10% too small in a separate variance check.",
    "10", 100 * (mean(vc$ratio_boot[vc$scenario == "equal"]) - 1), f_vc)
alt <- rj$scenario %in% c("unequal", "rare")
add_range("Against unequal or rare causes, the jackknife rejected 63.4%–100%.",
          "63.4", "100", rj$rej_jk_tauInf[alt], f_rj)
cx <- rj[rj$scenario == "crossing", ]
add_range("8.5%–10.4% rejection when the cause curves crossed.",
          "8.5", "10.4", cx$rej_jk_tauInf, f_rj)
for (i in seq_len(3)) add(if (i < 3) "`tau = 15` before analysis raised crossing rejection to 64.6%, 91.8%,"
                         else "and 99.9% at 50, 100, and 200 subjects, respectively.",
                         c("64.6", "91.8", "99.9")[i],
                         cx$rej_jk_tau15[i], f_rj,
                         ok = abs(cx$rej_jk_tau15[i] - c(64.6,91.8,99.9)[i]) < 0.01)
add("percentages have Monte Carlo standard errors of at most 1.6 points.",
    "1.6", max(sqrt(rj$rej_jk_tauInf / 100 *
                    (1 - rj$rej_jk_tauInf / 100) / rj$reps) * 100), f_rj,
    ok = max(sqrt(rj$rej_jk_tauInf / 100 *
                  (1 - rj$rej_jk_tauInf / 100) / rj$reps) * 100) <= 1.6)
add("Each cell used 1,000 datasets with 50 or", "1,000", unique(cr$reps),
    f_cr, ok = all(cr$reps == 1000))
add("50th, or 75th percentile of arm A (stretch 1.3 or 1.6)", "75",
    100 * max(cr$p_cross[cr$shape == "cross"]), f_cr)
add("50th, or 75th percentile of arm A (stretch 1.3 or 1.6)", "1.3",
    min(cr$s[cr$shape != "null"]), f_cr)
add("50th, or 75th percentile of arm A (stretch 1.3 or 1.6)", "1.6",
    max(cr$s[cr$shape != "null"]), f_cr)
add("Each cell used 1,000 datasets with 50 or", "50", min(cr$n), f_cr)
add("100 subjects per arm and 999 permutations.", "100", max(cr$n), f_cr)
add("100 subjects per arm and 999 permutations.", "999", 999,
    "data-raw/wc-logrank-crossing/simulate.R",
    ok = any(grepl("B = 999", readLines("data-raw/wc-logrank-crossing/simulate.R"),
                   fixed = TRUE)))
null <- cr[cr$shape == "null", ]
add_range("4.5%–5.4% under the null", "4.5", "5.4",
          unlist(null[c("rej_lr0", "rej_lr1", "rej_maxcombo", "rej_cvm", "rej_rmst")]), f_cr)
add("Monte Carlo standard error about 0.7 points", "0.7",
    sqrt(max(unlist(null[c("rej_lr0", "rej_lr1", "rej_maxcombo", "rej_cvm", "rej_rmst")])) / 100 *
           (1 - max(unlist(null[c("rej_lr0", "rej_lr1", "rej_maxcombo", "rej_cvm", "rej_rmst")])) / 100) /
           unique(null$reps)) * 100, f_cr)
winner <- apply(cr[cr$shape != "null", c("rej_lr0", "rej_lr1", "rej_maxcombo", "rej_cvm", "rej_rmst")],
                1, function(x) names(which.max(x)))
add("MaxCombo had the highest rejection in 12 of 16 alternative cells", "12",
    sum(winner == "rej_maxcombo"), f_cr)
add("MaxCombo had the highest rejection in 12 of 16 alternative cells", "16",
    length(winner), f_cr)
late <- cr[cr$shape == "cross" & cr$p_cross == 0.75, ]
add("four late-crossing cells", "four", nrow(late), f_cr,
    ok = nrow(late) == 4)
add_range("exceeding MaxCombo by 10–32 percentage points", "10", "32",
          late$rej_cvm - late$rej_maxcombo, f_cr)
for (f in f_cr) {
  claims[[length(claims) + 1L]] <- data.frame(
    line = paste(grep(basename(f), qmd, fixed = TRUE), collapse = ","),
    quote = paste("chunk reads", basename(f)), stated = "file",
    recomputed = "exists", source = f, tracked = f %in% tracked,
    match = any(grepl(basename(f), qmd, fixed = TRUE)) && file.exists(f),
    note = "simulation result or displayed table", stringsAsFactors = FALSE)
}
## Bladder example and the 2026-12-21 simulation additions
f_bl <- "data-raw/benchmark-datasets/results.csv"
bl <- csv(f_bl)
bl <- bl[bl$dataset == "bladder1", ]
bl_value <- function(q) as.numeric(bl$recurSurvTests[bl$quantity == q])
add("contain 118 subjects in placebo", "118", bl_value("n_subjects"), f_bl)
bl_raw <- survival::bladder1
add("Two subjects have zero follow-up", "Two",
    length(unique(bl_raw$id[bl_raw$start == 0 & bl_raw$stop == 0])),
    "data-raw/benchmark-datasets/NOTES.md",
    ok = length(unique(bl_raw$id[bl_raw$start == 0 & bl_raw$stop == 0])) == 2L)
bl_cox_rows <- bl[grepl("wc_coxph (beta-hat|robust SE)", bl$quantity) &
                    grepl("ties=breslow", bl$quantity), ]
add("All four estimates and four robust standard errors agree", "four",
    nrow(bl_cox_rows), f_bl, ok = nrow(bl_cox_rows) == 8L &&
      all(bl_cox_rows$agreement == "printed_precision"))
add("values to three decimals. The three-arm", "three",
    nrow(bl_cox_rows), f_bl, ok = nrow(bl_cox_rows) == 8L &&
      all(bl_cox_rows$agreement == "printed_precision"))
bl_terms <- c("pyridoxine", "thiotepa", "number", "size")
bl_beta <- c(-0.297, -0.531, 0.258, 0.056)
bl_se <- c(0.298, 0.306, 0.056, 0.077)
for (i in seq_along(bl_terms)) {
  q_beta <- sprintf("wc_coxph beta-hat (WC weights) [%s, ties=breslow]", bl_terms[i])
  q_se <- sprintf("wc_coxph robust SE [%s, ties=breslow]", bl_terms[i])
  add("beta = c(-0.297, -0.531, 0.258, 0.056)",
      sprintf("%.3f", abs(bl_beta[i])), abs(as.numeric(bl$reference[bl$quantity == q_beta])), f_bl)
  add("se = c(0.298, 0.306, 0.056, 0.077)",
      sprintf("%.3f", bl_se[i]), as.numeric(bl$reference[bl$quantity == q_se]), f_bl)
}
bl_ref <- bl[grepl("max\\|wc_surv - (survrec|newTestSurvRec)", bl$quantity), ]
add("Independent checks found that the WC curves agreed", "agreed",
    max(as.numeric(bl_ref$recurSurvTests)), f_bl,
    ok = nrow(bl_ref) == 2L && all(bl_ref$agreement == "exact"))

f_fg <- "data-raw/wc-first-gap-test/results-2000-1000-200-summary.csv"
fg <- csv(f_fg)
fg0 <- fg[fg$kappa == 0, ]
add_range("rejection of 3.7%–5.5% for AFT", "3.7", "5.5",
          pct(fg0$rej_aft_jk), f_fg)
add_range("2.4%–4.4% for Cox", "2.4", "4.4",
          pct(fg0$rej_cox_jk), f_fg)
add_range("6.2%–8.2% for Cox", "6.2", "8.2",
          pct(fg0$rej_cox_mult), f_fg)
fg_example <- fg[fg$kappa == 0.4 & fg$rho == 0.5 & fg$n == 200, ]
add("rejection was 70.1%", "70.1", pct(fg_example$rej_aft_jk), f_fg)
add("versus 22.8%", "22.8", pct(fg_example$rej_cox_jk), f_fg)
add("SEs 1.4 and 1.3 percentage points", "1.4", pct(fg_example$se_aft_jk), f_fg)
add("SEs 1.4 and 1.3 percentage points", "1.3", pct(fg_example$se_cox_jk), f_fg)
add("jackknife power remained below 15%", "15",
    max(pct(unlist(fg[fg$kappa > 0 & fg$n == 50,
                       c("rej_aft_jk", "rej_cox_jk")]))), f_fg,
    ok = max(unlist(fg[fg$kappa > 0 & fg$n == 50,
                            c("rej_aft_jk", "rej_cox_jk")])) < 0.15)

f_pow <- "data-raw/calibration-open-issues/results-part3-summary.csv"
pw <- csv(f_pow)
add_range("rejected 7.0%–8.6% under the null", "7.0", "8.6",
          pct(pw$rej_lr0_asy[pw$null]), f_pow)
add("Monte Carlo SE at most 0.63", "0.63",
    max(pct(pw$se_lr0_asy[pw$null])), f_pow,
    ok = max(pct(pw$se_lr0_asy[pw$null])) < 0.63)
add("at most 3.8 percentage points of power", "3.8",
    max(pct(pw$adj_lr0_perm[!pw$null] - pw$adj_lr0_jk[!pw$null])), f_pow)

f_heavy <- "data-raw/dense-structures/heavy_tail/results-1000-500-999-summary.csv"
ht <- csv(f_heavy)
ht_alt <- ht[!ht$null, ]
ht_ratio <- c(ht_alt$rej_all_maxcombo / ht_alt$rej_all_lh_jk,
              ht_alt$rej_all_rmst_30 / ht_alt$rej_all_lh_jk)
add("about 1.5–2 times the power", "1.5", min(ht_ratio), f_heavy,
    ok = min(ht_ratio) > 1.45)
add("about 1.5–2 times the power", "2", max(ht_ratio), f_heavy,
    ok = max(ht_ratio) < 2)
ht_strong <- ht[ht$alpha_B == 1 & ht$frailty_sd == 0, ]
add("percentages were 84.6%, 85.4%, and 57.4%", "84.6",
    pct(ht_strong$rej_all_maxcombo), f_heavy)
add("percentages were 84.6%, 85.4%, and 57.4%", "85.4",
    pct(ht_strong$rej_all_rmst_30), f_heavy)
add("percentages were 84.6%, 85.4%, and 57.4%", "57.4",
    pct(ht_strong$rej_all_lh_jk), f_heavy)
add("SEs 1.6, 1.6, and 2.2 points", "1.6",
    pct(ht_strong$se_all_maxcombo), f_heavy)
add("SEs 1.6, 1.6, and 2.2 points", "1.6",
    pct(ht_strong$se_all_rmst_30), f_heavy)
add("SEs 1.6, 1.6, and 2.2 points", "2.2",
    pct(ht_strong$se_all_lh_jk), f_heavy)

f_terminal <- "data-raw/dense-structures/terminal/results-1000-500-999-summary.csv"
te <- csv(f_terminal)
te_rej <- pct(unlist(te[, grep("^rej_all_", names(te))]))
add_range("rejection was 3.9%–6.4%", "3.9", "6.4", te_rej, f_terminal)
add("Monte Carlo SE at most 0.8", "0.8",
    max(pct(unlist(te[, grep("^se_all_", names(te))]))), f_terminal,
    ok = max(pct(unlist(te[, grep("^se_all_", names(te))]))) < 0.8)

## Non-exchangeable nulls and the other comparison tests
f_open <- "data-raw/calibration-open-issues/results-summary.csv"
op <- csv(f_open)
op0 <- op[op$null, ]
f1_rows <- grepl("^exch_f1_", op0$cell)
op_f1_ab <- op0$n_A[f1_rows] == op0$n_B[f1_rows]
add("the $\\rho = 0$ jackknife rejected 7.0%–8.1% with balanced or unbalanced",
    "unbalanced", "SD-1 frailty cells include equal and unequal arm sizes", f_open,
    ok = all(c(TRUE, FALSE) %in% op_f1_ab))
add("exchangeable groups; the $\\rho = 1$ jackknife",
    "exchangeable", max(pct(op0$rej_lr0_perm)), f_open,
    ok = max(op0$rej_lr0_perm) > 0.1)
add("held its level across our frailty, window, allocation and epoch null designs.", "held",
    max(pct(op0$rej_lr1_jk)), f_open,
    ok = all(op0$rej_lr1_jk >= 0.023 & op0$rej_lr1_jk <= 0.058))
add("discrete epoch length (2,000 datasets per cell)", "2,000",
    unique(op0$reps), f_open)
add_range("jackknife rejected 2.4%–5.8% across all these cells",
          "2.4", "5.8", pct(op0$rej_lr1_jk), f_open)
add("Monte Carlo SE at most 0.53 points", "0.53",
    max(pct(op0$se_lr1_jk)), f_open,
    ok = max(pct(op0$se_lr1_jk)) < 0.53)
op_f1 <- op0[grepl("^exch_f1_", op0$cell), ]
add("of SD 1 in both arms gave", "1", unique(op_f1$frail_A), f_open,
    ok = all(op_f1$frail_A == 1 & op_f1$frail_B == 1))
add_range("gave 7.0%–8.1% jackknife rejection", "7.0", "8.1",
          pct(op_f1$rej_lr0_jk), f_open)
add_range("the $\\rho = 0$ jackknife rejected 7.0%–8.1% with balanced or unbalanced",
          "7.0", "8.1", pct(op_f1$rej_lr0_jk), f_open, "abstract")
add_range("while permutation gave 5.0%–5.1%", "5.0", "5.1",
          pct(op_f1$rej_lr0_perm), f_open)
op_nonex <- op0[!grepl("^exch_|^epoch_", op0$cell), ]
add("permutation reached 11.2%", "11.2",
    max(pct(op_nonex$rej_lr0_perm)), f_open)
op_epoch <- op0[op0$part == 2, ]
add_range("rejection was 4.7%–6.1% across the epoch null cells",
          "4.7", "6.1", pct(op_epoch$rej_lr0_jk), f_open)

## Choosing rho after a frailty test (two-stage)
f_two <- "data-raw/two-stage-rho/results-summary.csv"
ts <- csv(f_two)
ts_n <- ts[ts$type != "alt", ]; ts_a <- ts[ts$type == "alt", ]
tsp <- function(d, p) d[d$procedure == p, ]
w05 <- tsp(ts_n, "within_arm_05")
add("In 1,000 null datasets per cell (frailty SD 0, 0.3, 0.55 or 1 in both", "1,000",
    unique(ts_n$reps), f_two)
add("arms with 10, 14 or 30 subjects per arm, and SD 1 against 0 at 14", "30",
    max(ts_n$n_A), f_two, ok = setequal(ts_n$n_A[ts_n$type == "null"], c(10, 14, 30)) &&
      setequal(ts_n$frail_A[ts_n$type == "null"], c(0, 0.3, 0.55, 1)))
ts_u <- ts_n[ts_n$type == "null_unequal", ]
add("versus 14 and 7 versus 21 subjects; 199 renewal draws per test),", "21",
    max(ts_u$n_B), f_two,
    ok = setequal(paste(ts_u$n_A, ts_u$n_B), c("14 14", "7 21")) &&
      all(ts_u$frail_A == 1 & ts_u$frail_B == 0) &&
      grepl("B_GATE <- 199L", paste(readLines("data-raw/two-stage-rho/simulate.R"), collapse = "\n"), fixed = TRUE))
add_range("it rejected 3.8%–6.2% (Monte Carlo SE at most 0.8 points),",
          "3.8", "6.2", pct(w05$reject), f_two)
add("it rejected 3.8%–6.2% (Monte Carlo SE at most 0.8 points),", "0.8",
    max(pct(ts_n$se[ts_n$procedure != "always_rho0"])), f_two,
    ok = max(pct(ts_n$se[ts_n$procedure != "always_rho0"])) <= 0.8)
add_range("against 3.2%–6.3% for `rho = 1` throughout and", "3.2", "6.3",
          pct(tsp(ts_n, "always_rho1")$reject), f_two)
add_range("3.7%–8.9% for `rho = 0` throughout, or", "3.7", "8.9",
          pct(tsp(ts_n, "always_rho0")$reject), f_two)
add_range("6.9%–8.9% with frailty SD 1 in either arm.", "6.9", "8.9",
          pct(tsp(ts_n, "always_rho0")$reject[tsp(ts_n, "always_rho0")$frail_A == 1]), f_two)
add_range("It chose `rho = 1` in 9.8%–10.5% of datasets without frailty,", "9.8", "10.5",
          pct(w05$chose_rho1[w05$frail_A == 0]), f_two)
add_range("in 64.5%–93.5% at SD 0.3, where `rho = 0` was not liberal,", "64.5", "93.5",
          pct(w05$chose_rho1[w05$frail_A == 0.3]), f_two)
add("in 64.5%–93.5% at SD 0.3, where `rho = 0` was not liberal,", "liberal",
    max(pct(tsp(ts_n, "always_rho0")$reject[tsp(ts_n, "always_rho0")$frail_A == 0.3])),
    f_two, ok = max(tsp(ts_n, "always_rho0")$reject[tsp(ts_n, "always_rho0")$frail_A == 0.3]) < 0.06)
add_range("and in 98.8%–100% at SD 0.55 or more. Testing the pooled data instead", "98.8", "100",
          pct(w05$chose_rho1[w05$frail_A >= 0.55]), f_two)
add("also kept the level, but under a 1.5-fold gap effect without frailty it", "1.5",
    unique(ts_a$mult_B), f_two,
    ok = max(tsp(ts_n, "pooled_05")$reject) < 0.065 && all(ts_a$mult_B == 1.5))
pa0 <- tsp(ts_a, "pooled_05"); pa0 <- pa0[pa0$frail_A == 0, ]
add_range("chose `rho = 1` in 22.2%–40.0% of datasets,", "22.2", "40.0",
          pct(pa0$chose_rho1), f_two)
add("(500 datasets per cell), `rho = 1` was more powerful than `rho = 0`", "500",
    unique(ts_a$reps), f_two,
    ok = all(unique(ts_a$reps) == 500) &&
      all(tsp(ts_a, "always_rho1")$reject >= tsp(ts_a, "always_rho0")$reject))
add_range("(35.8%–88.6% against 31.6%–58.4%),", "35.8", "88.6",
          pct(tsp(ts_a, "always_rho1")$reject), f_two)
add_range("(35.8%–88.6% against 31.6%–58.4%),", "31.6", "58.4",
          pct(tsp(ts_a, "always_rho0")$reject), f_two)
add("so the test gained nothing over pre-specifying `rho = 1`. It may help when", "nothing",
    max(pct(w05$reject)), f_two,
    ok = all(tsp(ts_a, "within_arm_05")$reject <= tsp(ts_a, "always_rho1")$reject))

f_other <- function(x) paste0("data-raw/other-tests-validation/results-", x,
                              "-2000-1000-199-summary.csv")
ot <- lapply(c("stratified", "trend", "tost", "interval"),
             function(x) csv(f_other(x)))
names(ot) <- c("stratified", "trend", "tost", "interval")
src_other <- paste(vapply(names(ot), f_other, ""), collapse = "; ")
add("We evaluated four other comparisons", "four", length(ot), src_other,
    ok = length(ot) == 4L)
add("most 1.2 points under the null and 1.6 under alternatives). With three",
    "three", 3, "data-raw/other-tests-validation/simulate.R",
    ok = any(grepl("3 strata with baseline rates",
                   readLines("data-raw/other-tests-validation/simulate.R"),
                   fixed = TRUE)))
add("with 2,000 null and 1,000 alternative", "2,000",
    unique(unlist(lapply(ot, function(x) unique(x$reps[x$null])))), src_other)
add("with 2,000 null and 1,000 alternative", "1,000",
    unique(unlist(lapply(ot, function(x) unique(x$reps[!x$null])))), src_other)
add("and 199 permutations where applicable", "199", 199,
    "data-raw/other-tests-validation/simulate.sbatch",
    ok = any(grepl("simulate.R 2000 1000 199",
                   readLines("data-raw/other-tests-validation/simulate.sbatch"),
                   fixed = TRUE)))
ot_se_null <- unlist(lapply(ot, function(x)
  unlist(x[x$null, grep("^mcse_", names(x)), drop = FALSE])))
ot_se_alt <- unlist(lapply(ot, function(x)
  unlist(x[!x$null, grep("^mcse_", names(x)), drop = FALSE])))
add("most 1.2 points under the null", "1.2", max(pct(ot_se_null)),
    src_other, ok = max(pct(ot_se_null)) < 1.2)
add("and 1.6 under alternatives", "1.6", max(pct(ot_se_alt)),
    src_other, ok = max(pct(ot_se_alt)) < 1.6)
st <- ot$stratified
add_range("3.9%–4.8% under the null", "3.9", "4.8",
          pct(st$rej_strat_jk[st$null]), f_other("stratified"))
add_range("4.6%–5.4% with", "4.6", "5.4",
          pct(st$rej_strat_perm[st$null]), f_other("stratified"))
add_range("rejected 29.6%–99.8%", "29.6", "99.8",
          pct(st$rej_unstrat_jk[st$null]), f_other("stratified"))
tr <- ot$trend
add("For four ordered groups", "four", 4,
    "data-raw/other-tests-validation/simulate.R",
    ok = any(grepl("scores = 1:4",
                   readLines("data-raw/other-tests-validation/simulate.R"),
                   fixed = TRUE)))
add_range("rejected 4.0%–5.7% under the null", "4.0", "5.7",
          pct(tr$rej_trend_jk[tr$null]), f_other("trend"))
add_range("and 3.0%–4.8% against a U-shaped alternative", "3.0", "4.8",
          pct(tr$rej_trend_jk[tr$setting == "ushape"]), f_other("trend"))
add_range("rejected 2.9%–5.3% without frailty", "2.9", "5.3",
          pct(tr$rej_omni_jk[tr$null & tr$theta == 0]), f_other("trend"))
add_range("and 6.6%–8.0% with frailty", "6.6", "8.0",
          pct(tr$rej_omni_jk[tr$null & tr$theta > 0]), f_other("trend"))
add_range("rejected 4.8%–5.7% under these exchangeable nulls", "4.8", "5.7",
          pct(tr$rej_omni_perm[tr$null]), f_other("trend"))
to <- ot$tost
add("with 100 subjects per group", "100", unique(to$n[to$n == 100]),
    f_other("tost"))
add("false equivalence rate at the tested margin was at", "margin",
    max(pct(to$rej_tost_jk[to$null])), f_other("tost"),
    ok = all(to$null[to$setting != "equal"]))
add("most 5.8%; with 100 subjects", "5.8",
    max(pct(to$rej_tost_jk[to$null])), f_other("tost"))
add("in 49.5% of equal-distribution datasets", "49.5",
    pct(to$rej_tost_jk[to$setting == "equal" & to$n == 100 & to$theta == 0]),
    f_other("tost"))
add("and 16.0% with", "16.0",
    pct(to$rej_tost_jk[to$setting == "equal" & to$n == 100 & to$theta > 0]),
    f_other("tost"))
it <- ot$interval
add_range("global null rejection was 4.2%–6.5%", "4.2", "6.5",
          pct(c(it$rej_int_perm[it$null], it$rej_int_asy[it$null])),
          f_other("interval"))
add_range("effect began was 3.2%–5.4%", "3.2", "5.4",
          pct(c(it$rate_false_perm[!it$null], it$rate_false_asy[!it$null])),
          f_other("interval"))

## ---------------------------------------------------------------------------
## METRON Table 1 reproduction (Sisuma and Sankaran 2022)
mt_f <- "data-raw/metron-table1/results-500-500-summary.csv"
mt <- csv(mt_f)
mt_null <- mt[grepl("^\\(1,1,1\\)", mt$label), ]
add_range("chi-square test rejected 5.8%–7.0% with unit weights", "5.8", "7.0",
          pct(mt_null$rej_boot_w1), mt_f)
add_range("and 6.2%–7.0% with pooled-incidence weights", "6.2", "7.0",
          pct(mt_null$rej_boot_wF), mt_f)
add_range("jackknife F test rejected 4.6%–6.2%", "4.6", "6.2",
          pct(c(mt_null$rej_jk_w1, mt_null$rej_jk_wF)), mt_f)
add("design yields about 19 completed gaps", "19", mean(mt_null$mbar), mt_f)
add_range("33–165 under the alternatives", "33", "165",
          mt$mbar[!grepl("^\\(1,1,1\\)", mt$label)], mt_f)
mt_v <- do.call(rbind, lapply(c("", "-pow", "-lit", "-pow-lit"), function(v)
  csv(sprintf("data-raw/metron-table1/results-500-500%s-summary.csv", v))))
mt_vf <- paste(sprintf("data-raw/metron-table1/results-500-500%s-summary.csv",
                       c("", "-pow", "-lit", "-pow-lit")), collapse = "; ")
mt_vnull <- mt_v[grepl("^\\(1,1,1\\)", mt_v$label), ]
add_range("rejection stayed within 4.4%–7.0%", "4.4", "7.0",
          pct(unlist(mt_vnull[c("rej_boot_w1", "rej_boot_wF", "rej_jk_w1", "rej_jk_wF")])),
          mt_vf)
mt_pl <- csv("data-raw/metron-table1/results-500-500-pow-lit-summary.csv")
add("both readings, the unit-weight bootstrap test rejected only 28.0% and", "28.0",
    pct(mt_pl$rej_boot_w1[mt_pl$label == "(2,3,4)_n100"]),
    "data-raw/metron-table1/results-500-500-pow-lit-summary.csv")
add("42.0% for $(2,3,4)$ at 100 and 200 subjects", "42.0",
    pct(mt_pl$rej_boot_w1[mt_pl$label == "(2,3,4)_n200"]),
    "data-raw/metron-table1/results-500-500-pow-lit-summary.csv")
add_range("all methods rejected 99%–100% of", "99", "100",
          pct(unlist(mt[!grepl("^\\(1,1,1\\)", mt$label),
                        c("rej_boot_w1", "rej_boot_wF", "rej_jk_w1", "rej_jk_wF")])),
          mt_f)

## Item R: confidence intervals and dense-data structures
f_ci <- "data-raw/ci-coverage-extra/results-2000-499-summary.csv"
ci <- csv(f_ci)
ci_wc <- ci[ci$estimator == "wc" & ci$target == "wc_marginal", ]
ci_slice <- function(fun, interval = NULL, quantity = NULL) {
  z <- ci_wc[ci_wc$fun == fun, ]
  if (!is.null(interval)) z <- z[z$interval == interval, ]
  if (!is.null(quantity)) z <- z[z$quantity == quantity, ]
  stopifnot(nrow(z) > 0L)
  z
}
ci_point <- ci_slice("contrast", "pointwise")
ci_point <- ci_point[ci_point$quantity != "joint", ]
ci_band <- ci_slice("contrast", "simultaneous", "joint")
ci_rmst <- ci_slice("rmst")
ci_quant <- ci_slice("quantile")
add("simultaneous contrast band covered all three times jointly", "three",
    length(unique(ci_band$quantity)), f_ci,
    ok = all(ci_band$quantity == "joint") &&
      length(unique(ci_point$quantity)) == 3L)
add("In 2,000 datasets per cell with 499 subject-bootstrap draws", "2,000",
    unique(ci$reps), f_ci, ok = all(ci$reps == 2000))
add("In 2,000 datasets per cell with 499 subject-bootstrap draws", "499",
    499, "data-raw/ci-coverage-extra/simulate.sbatch",
    ok = any(grepl("simulate.R 2000 499", readLines("data-raw/ci-coverage-extra/simulate.sbatch"), fixed = TRUE)))
add_range("survival contrasts covered their targets in 92.3%–95.2%", "92.3", "95.2",
          pct(ci_point$coverage), f_ci)
add_range("simultaneous contrast band covered all three times jointly in 92.2%–96.2%",
          "92.2", "96.2", pct(ci_band$coverage), f_ci)
add_range("WC restricted mean gap-time and quantile intervals covered in 91.8%–95.3%",
          "91.8", "95.3", pct(ci_rmst$coverage), f_ci)
add_range("and 91.6%–95.2%, respectively", "91.6", "95.2",
          pct(ci_quant$coverage), f_ci)
add("Monte Carlo SE at most 0.7 percentage", "0.7",
    max(pct(c(ci_point$coverage_se, ci_band$coverage_se,
              ci_rmst$coverage_se, ci_quant$coverage_se))), f_ci,
    ok = max(c(ci_point$coverage_se, ci_band$coverage_se,
               ci_rmst$coverage_se, ci_quant$coverage_se)) <= 0.007)
ci_psh <- ci[ci$estimator == "psh" & ci$target == "wc_marginal" & ci$rho == 0.5, ]
add("With informative gap counts (within-subject correlation 0.5)", "0.5",
    unique(ci_psh$rho), f_ci, ok = nrow(ci_psh) > 0L && all(ci_psh$rho == 0.5))
add_range("restricted mean in only 0.7%–60.1%", "0.7", "60.1",
          pct(ci_psh$coverage[ci_psh$fun == "rmst"]), f_ci)
add_range("WC marginal quantile in 1.5%–71.0%", "1.5", "71.0",
          pct(ci_psh$coverage[ci_psh$fun == "quantile"]), f_ci)

f_drift <- "data-raw/dense-structures/drift_window/results-1000-500-999-summary.csv"
dr <- csv(f_drift)
dr_rej <- grep("^rej_all_", names(dr), value = TRUE)
dr_unequal <- dr[dr$drift > 0 & dr$ratio > 1 & dr$frailty_sd == 0, ]
add("In 1,000 simulated datasets per cell with the same time-of-night process",
    "1,000", unique(dr$reps), f_drift, ok = all(dr$reps == 1000))
add_range("reject in 98.3%–100% of datasets without frailty", "98.3", "100",
          pct(unlist(dr_unequal[dr_rej])), f_drift)
add_range("and the 98.3%–100% reported with the Newcastle example come from",
          "98.3", "100", pct(unlist(dr_unequal[dr_rej])), f_drift, "Discussion")
add_range("to 3.8%–7.2% across the simulated designs", "3.8", "7.2",
          pct(dr$rej_trunc_lh_jk), f_drift)

f_alt <- "data-raw/dense-structures/alternating/results-1000-500-999-summary.csv"
al <- csv(f_alt)
al_rej <- grep("^rej_", names(al), value = TRUE)
add_range("3.2%–5.9%. When each subject contributed several nights", "3.2", "5.9",
          pct(unlist(al[al$null, al_rej])), f_alt)
f_night <- "data-raw/dense-structures/multi_night/results-1000-500-999-summary.csv"
ni <- csv(f_night)
night_cols <- function(prefix) grep(paste0("^", prefix), names(ni), value = TRUE)
add("In 1,000 null datasets per cell with alternating sleep and wake bouts",
    "1,000", unique(al$reps[al$null]), f_alt,
    ok = all(al$reps[al$null] == 1000))
add_range("one subject history gave 4.0%–5.8% rejection", "4.0", "5.8",
          pct(unlist(ni[ni$null, night_cols("rej_pooled_")])), f_night)
add_range("night as a separate subject gave 13.3%–20.7%", "13.3", "20.7",
          pct(unlist(ni[ni$null, night_cols("rej_night_")])), f_night)
add("1.3 percentage points). The latter analysis", "1.3",
    max(pct(unlist(ni[ni$null, night_cols("se_night_")]))), f_night,
    ok = max(unlist(ni[ni$null, night_cols("se_night_")])) <= 0.013)

res <- do.call(rbind, claims)
res$problem <- !res$match | !res$tracked
cat(sprintf("Checked %d claims (%d distinct source lines across the manuscript and supplement).\n", nrow(res),
            length(unique(unlist(strsplit(na.omit(res$line), ","))))))
if (any(!res$tracked)) {
  cat("\nSources not tracked by git:\n")
  print(unique(res$source[!res$tracked]))
}
bad <- res[res$problem, ]
if (nrow(bad)) {
  cat(sprintf("\n%d MISMATCH(ES):\n", nrow(bad)))
  for (i in seq_len(nrow(bad))) with(bad[i, ], cat(sprintf(
    "  line %s: stated %s, recomputed %s [%s]%s\n    \"%s\"\n",
    line, stated, recomputed, source,
    if (nzchar(note)) paste0(" (", note, ")") else "", quote)))
} else {
  cat("All claims match their sources.\n")
}
amb <- res[grepl("AMBIGUOUS", res$note), ]
if (nrow(amb)) {
  cat("\nClaims with an ambiguous definition (matched under the stated reading):\n")
  for (i in seq_len(nrow(amb))) cat(sprintf("  line %s: %s\n", amb$line[i], amb$note[i]))
}
if (interactive()) invisible(res) else if (nrow(bad)) quit(status = 1L)
