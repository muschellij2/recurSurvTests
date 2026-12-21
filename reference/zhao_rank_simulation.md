# Simulate Zhao et al. null-size experiments

Generates recurrent gap-time data under the simulation design in Section
3 of Zhao et al. (2020) and repeatedly applies
[`zhao_rank_test()`](https://johnmuschelli.com/recurSurvTests/reference/zhao_rank_test.md).
This is a compact, reproducible diagnostic for nominal type-I-error
calibration; it is not intended to reproduce the paper's
100,000-replicate tables during a routine package test.

## Usage

``` r
zhao_rank_simulation(
  n_sim = 1000,
  n_per_group = 100,
  scenario = c("paper", "psg_200"),
  distribution = c("exponential", "weibull", "lognormal", "loglogistic"),
  heterogeneity = NULL,
  followup = NULL,
  target_events = 200,
  time_resolution = NULL,
  alpha = 0.05,
  test = c("logrank", "gehan_breslow", "peto_prentice"),
  variance_method = c("zhao_eq6", "pooled_risk"),
  alternative = c("two.sided", "greater", "less"),
  treatment_time_multiplier = 1,
  seed = NULL
)
```

## Arguments

- n_sim:

  Number of simulated datasets.

- n_per_group:

  Subjects per group.

- scenario:

  `"paper"` reproduces the broad design choices in Zhao et al.'s
  Section 3. `"psg_200"` represents a fixed 8-hour PSG recording in
  minutes, calibrated for approximately `target_events` completed events
  per participant.

- distribution:

  Baseline gap-time distribution used in Zhao et al.'s Table 1. The
  paper's parameterization is used: exponential rate `exp(-4)`; Weibull
  shape 2 and scale `exp(4)` (equivalent to `lambda = exp(-8)` in
  `exp(-lambda * t^2)`); log-normal `meanlog = 4`, `sdlog = 0.5`; and
  log-logistic `lambda = exp(-4)`, `gamma = 0.5`.

- heterogeneity:

  Two endpoints of the subject multiplier `Z ~ U(a, b)`.

- followup:

  Administrative study end time.

- target_events:

  Target mean number of completed events per participant for
  `scenario = "psg_200"`.

- time_resolution:

  Optional gap-time discretization. The PSG default is 0.5 minutes
  (30-second scoring epochs); leave `NULL` for continuous times.

- alpha:

  Nominal test level.

- test:

  Passed to
  [`zhao_rank_test()`](https://johnmuschelli.com/recurSurvTests/reference/zhao_rank_test.md).

- variance_method:

  Passed to
  [`zhao_rank_test()`](https://johnmuschelli.com/recurSurvTests/reference/zhao_rank_test.md).

- alternative:

  Passed to
  [`zhao_rank_test()`](https://johnmuschelli.com/recurSurvTests/reference/zhao_rank_test.md).
  Zhao et al.'s Tables 2–3 use the one-sided `"less"` alternative when
  `group = "treatment"` has longer gaps (a lower recurrent-event
  hazard).

- treatment_time_multiplier:

  Multiplicative factor applied to treatment gap times. The default `1`
  generates the null; values above one generate longer treatment gaps
  for power simulations.

- seed:

  Optional random seed.

## Value

A list containing the empirical rejection rate, its Monte-Carlo standard
error, normal-score moments, p-values, and simulation settings.

## References

Zhao et al. (2020), Section 3 and Tables 1–3.

## Examples

``` r
# \donttest{
zhao_rank_simulation(n_sim = 100, n_per_group = 50,
                     variance_method = "zhao_eq6", seed = 1)
#> $method
#> [1] "Zhao et al. recurrent gap-time null simulation"
#> 
#> $empirical_type1_error
#> [1] 0
#> 
#> $monte_carlo_se
#> [1] 0
#> 
#> $mean_z
#> [1] -0.008859711
#> 
#> $sd_z
#> [1] 0.498709
#> 
#> $mean_completed_events
#> [1] 2.6862
#> 
#> $completed_events
#>   [1] 2.34 2.44 2.53 2.48 2.75 2.53 2.05 2.49 2.43 2.85 2.56 2.73 2.88 2.65 3.23
#>  [16] 3.16 2.08 2.74 2.74 2.18 2.74 2.65 2.46 2.71 2.53 2.38 2.67 3.37 2.48 2.36
#>  [31] 2.43 2.57 3.02 2.78 2.18 2.39 2.62 2.35 2.48 2.98 2.49 2.96 2.44 2.64 3.28
#>  [46] 2.90 2.21 3.63 2.32 2.68 2.29 2.97 3.24 3.15 2.65 2.84 2.75 2.95 2.49 3.01
#>  [61] 2.09 2.51 2.87 3.31 2.21 2.70 2.64 2.55 2.82 2.07 2.86 3.30 2.50 2.00 2.38
#>  [76] 2.72 2.29 2.48 2.77 3.05 2.94 2.65 3.06 3.32 2.42 2.54 3.10 2.80 2.63 2.95
#>  [91] 2.98 2.35 3.37 2.55 3.64 2.33 2.57 3.24 2.36 2.82
#> 
#> $p.value
#>   [1] 0.6675557 0.5449214 0.9401760 0.8447280 0.8678850 0.6979428 0.3571126
#>   [8] 0.5831992 0.7646752 0.6658657 0.6905476 0.9570104 0.4552086 0.6432789
#>  [15] 0.3513596 0.6962804 0.6940226 0.3673509 0.5713050 0.6098147 0.6032669
#>  [22] 0.4952899 0.8094120 0.3721119 0.8842760 0.8822960 0.9597878 0.6409054
#>  [29] 0.5549482 0.6569221 0.9889744 0.7230044 0.9121421 0.7267125 0.8375533
#>  [36] 0.5922466 0.3672467 0.4002495 0.5080249 0.9182835 0.8613607 0.7893779
#>  [43] 0.6419938 0.9833662 0.8047106 0.7169884 0.9035881 0.5138287 0.8263234
#>  [50] 0.8922839 0.5994166 0.8511470 0.4862894 0.6263244 0.8283889 0.8193326
#>  [57] 0.5933854 0.7881064 0.7003650 0.6122032 0.8762156 0.4651540 0.5301445
#>  [64] 0.8928372 0.2011931 0.6365272 0.9765913 0.8102166 0.7894045 0.6103157
#>  [71] 0.3817714 0.9529792 0.7570694 0.3785488 0.4747911 0.3906300 0.7975834
#>  [78] 0.2917031 0.9958981 0.7712000 0.7090682 0.8820104 0.5248950 0.5021658
#>  [85] 0.7082751 0.9970868 0.5583280 0.8936601 0.5653094 0.8651506 0.9155786
#>  [92] 0.9621065 0.4267034 0.7026109 0.7316484 0.7119948 0.9607599 0.6504271
#>  [99] 0.7399122 0.5003057
#> 
#> $z
#>   [1]  0.429505067 -0.605387800 -0.075048615 -0.195849485 -0.166345633
#>   [6] -0.388098950  0.920880946  0.548717720  0.299347080  0.431829009
#>  [11] -0.398112054 -0.053905562 -0.746759784 -0.463119209 -0.931955353
#>  [16] -0.390346400  0.393401936 -0.901446568  0.566130627  0.510337971
#>  [21]  0.519708319 -0.681919365  0.241184707 -0.892524372  0.145550797
#>  [26] -0.148059205 -0.050419830  0.466433294  0.590361741 -0.444166679
#>  [31]  0.013818967 -0.354446306 -0.110337030 -0.349501919  0.205024049
#>  [36]  0.535583257  0.901642751  0.841175778  0.661916253 -0.102596161
#>  [41]  0.174642326  0.267118569 -0.464912965 -0.020848912 -0.247255331
#>  [46]  0.362486706 -0.121129992  0.652887726 -0.219419401  0.135414875
#>  [51]  0.525239681 -0.187655101 -0.696222667 -0.486906711  0.216768362
#>  [56] -0.228403483  0.533936669  0.268770395 -0.384827775  0.506931098
#>  [61]  0.155768351 -0.730386430 -0.627785435  0.134714985  1.278159755
#>  [66] -0.472559900 -0.029342636 -0.240146594 -0.267084005 -0.509622919
#>  [71]  0.874637093 -0.058966017 -0.309331492  0.880573376  0.714705481
#>  [76]  0.858475333 -0.256475850 -1.054392741  0.005141034 -0.290805659
#>  [81] -0.373107850  0.148421197 -0.635818030 -0.671085972 -0.374173735
#>  [86] -0.003651119 -0.585326837 -0.133674352  0.574973235  0.169821383
#>  [91] -0.106004717  0.047510298  0.794845381  0.381798432  0.342933680
#>  [96] -0.369178379 -0.049200033 -0.453168981 -0.331969672 -0.674008773
#> 
#> $settings
#> $settings$n_sim
#> [1] 100
#> 
#> $settings$n_per_group
#> [1] 50
#> 
#> $settings$scenario
#> [1] "paper"
#> 
#> $settings$distribution
#> [1] "exponential"
#> 
#> $settings$heterogeneity
#> [1] 0.1 1.9
#> 
#> $settings$followup
#> [1] 180
#> 
#> $settings$target_events
#> NULL
#> 
#> $settings$mean_gap
#> NULL
#> 
#> $settings$time_resolution
#> NULL
#> 
#> $settings$alpha
#> [1] 0.05
#> 
#> $settings$test
#> [1] "logrank"
#> 
#> $settings$variance_method
#> [1] "zhao_eq6"
#> 
#> $settings$alternative
#> [1] "two.sided"
#> 
#> $settings$treatment_time_multiplier
#> [1] 1
#> 
#> 
# }
```
