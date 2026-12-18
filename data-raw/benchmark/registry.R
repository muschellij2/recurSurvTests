# Registry of benchmark studies. Each entry gives:
#   cells     the design grid, built with the same code and row order as the
#             study script (the row number k enters the seed);
#   seed      the study's base seed: replicate r of cell k uses
#             set.seed(seed + 1e6 * k + r) before generating data;
#   reps      replicates per cell in the committed run;
#   generate  function(cell) returning one data set (see generators.R);
#   raw       committed per-replicate results of the package's own methods;
#   columns   how raw columns map to (method, quantity) in the long format.
# Studies whose committed runs used parallel random-number streams
# (data-raw/wc-aft-check, wc-aft-informative-counts, wc-cox-check-hlf,
# wc-ph-two-covariate) are not registered: their data sets cannot be
# regenerated replicate by replicate.

benchmark_studies <- list()

## Cure fraction --------------------------------------------------------------
local({
  scen <- data.frame(
    scenario = c("null0", "null20", "cure", "scale", "both"),
    cure_a = c(0, 0.2, 0.1, 0.2, 0.1), cure_b = c(0, 0.2, 0.3, 0.2, 0.3),
    mult_b = c(1, 1, 1, 1.5, 1.5), stringsAsFactors = FALSE
  )
  cells <- merge(scen, data.frame(n = c(40L, 100L, 200L)))
  cells$cell <- sprintf("%s_n%03d", cells$scenario, cells$n)
  cols <- list()
  for (rr in 0:1) for (m in c("asymptotic", "jackknife", "permutation")) {
    cols[[sprintf("p_%s_r%d", m, rr)]] <-
      c(sprintf("wc_logrank_%s_rho%d", m, rr), "p.value")
  }
  cols$nu_r0 <- c("wc_logrank_jackknife_rho0", "nu_hat")
  cols$nu_r1 <- c("wc_logrank_jackknife_rho1", "nu_hat")
  benchmark_studies$cure <<- list(
    description = paste("Two arms, log-normal gaps with subject frailty,",
                        "cure fractions; n = total subjects"),
    design = "two_group", group = "arm", cells = cells, seed = 20261221L,
    reps = 2000L, generate = sim_cure,
    raw = "data-raw/wc-logrank-cure/results-2000-499-raw.rds",
    columns = cols, script = "data-raw/wc-logrank-cure/simulate.R"
  )
})

## Informative dropout ---------------------------------------------------------
local({
  cells <- merge(
    data.frame(alpha_a = c(0, 0, 0, 0, 1), alpha_b = c(0, 1, 2, -1, 1)),
    merge(data.frame(mult_b = c(1, 1.25)), data.frame(n = c(50L, 100L)))
  )
  cells$cell <- sprintf("aA%+d_aB%+d_m%.2f_n%03d", cells$alpha_a,
                        cells$alpha_b, cells$mult_b, cells$n)
  cols <- list(p_jk_r0 = c("wc_logrank_jackknife_rho0", "p.value"),
               p_jk_r1 = c("wc_logrank_jackknife_rho1", "p.value"))
  for (arm in c("a", "b")) for (q in c("q25", "q50", "q75")) {
    cols[[sprintf("err_%s_%s", arm, q)]] <-
      c("wc_surv", sprintf("error_%s_%s", toupper(arm), q))
    cols[[sprintf("cover_%s_%s", arm, q)]] <-
      c("recurrent_surv_ci_normal", sprintf("cover_%s_%s", toupper(arm), q))
  }
  benchmark_studies$dropout <<- list(
    description = paste("Two arms, frailty-linked dropout (rate u^alpha/60);",
                        "n = subjects per arm. Curve errors are at arm A's",
                        "true 25th/50th/75th percentiles"),
    design = "two_group", group = "arm", cells = cells, seed = 20261222L,
    reps = 1000L, generate = sim_dropout,
    eval_times = exp(2 + stats::qnorm(c(0.25, 0.5, 0.75))),
    raw = "data-raw/wc-dropout/results-1000-raw.rds",
    columns = cols, script = "data-raw/wc-dropout/simulate.R"
  )
})

## Crossing and delayed effects -------------------------------------------------
local({
  cells <- rbind(
    data.frame(shape = "null", s = 1, p_cross = 0.5),
    expand.grid(shape = "cross", s = c(1.3, 1.6),
                p_cross = c(0.25, 0.5, 0.75), stringsAsFactors = FALSE),
    data.frame(shape = "delayed", s = c(1.3, 1.6), p_cross = 0.5)
  )
  cells <- merge(cells, data.frame(n = c(50L, 100L)))
  cells$cell <- sprintf("%s_s%.1f_p%.2f_n%03d", cells$shape, cells$s,
                        cells$p_cross, cells$n)
  benchmark_studies$crossing <<- list(
    description = paste("Two arms with crossing or delayed gap-time effects;",
                        "n = subjects per arm"),
    design = "two_group", group = "arm", cells = cells, seed = 20261223L,
    reps = 1000L, generate = sim_crossing,
    raw = "data-raw/wc-logrank-crossing/results-1000-999-raw.rds",
    columns = list(
      p_lr0 = c("wc_logrank_jackknife_rho0", "p.value"),
      p_lr1 = c("wc_logrank_jackknife_rho1", "p.value"),
      p_maxcombo = c("wc_maxcombo_permutation", "p.value"),
      p_cvm = c("wc_curve_cvm_permutation", "p.value"),
      p_rmst = c("wc_rmst_permutation_tau20", "p.value")
    ),
    script = "data-raw/wc-logrank-crossing/simulate.R"
  )
})

## RCIF cause patterns ------------------------------------------------------------
local({
  scen <- data.frame(scenario = c("equal", "unequal", "rare", "crossing"),
                     b0 = c(0, stats::qlogis(0.6), stats::qlogis(0.1), 0),
                     b1 = c(0, 0, 0, 1.5), stringsAsFactors = FALSE)
  cells <- merge(scen, data.frame(n = c(50L, 100L, 200L)))
  cells$cell <- sprintf("%s_n%03d", cells$scenario, cells$n)
  cols <- list(p_boot = c("ss_rcif_equal_causes_bootstrap", "p.value"),
               p_chisq = c("ss_rcif_equal_causes_chisq", "p.value"))
  for (v in c("shared_paper", "shared_expdec", "literal_paper")) {
    for (cz in c("A", "B")) for (q in c("q25", "q50", "q75", "q90")) {
      cols[[sprintf("err%s_%s_%s", cz, v, q)]] <-
        c(paste0("ss_rcif_", v), sprintf("error_F%s_%s", cz, q))
    }
    cols[[paste0("conserv_", v)]] <- c(paste0("ss_rcif_", v), "conservation_error")
    cols[[paste0("additiv_", v)]] <- c(paste0("ss_rcif_", v), "additivity_error")
  }
  benchmark_studies$rcif_causes <<- list(
    description = paste("One sample, two causes whose probabilities depend",
                        "on gap length; n = subjects"),
    design = "competing_causes", cells = cells, seed = 20261224L,
    reps = 1000L, generate = sim_rcif_causes,
    eval_times = exp(2 + stats::qnorm(c(0.25, 0.5, 0.75, 0.9))),
    raw = "data-raw/ss-rcif-causes/results-1000-499-raw.rds",
    columns = cols, script = "data-raw/ss-rcif-causes/simulate.R"
  )
})
