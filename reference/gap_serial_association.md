# Serial association between successive completed gaps

Estimates the lag-`k` association, `k` in `lags`, between a subject's
completed gaps `Y_j` and `Y_{j+k}`, pooling the within-subject pairs
over subjects, and compares each with its distribution under
within-subject exchangeability.

## Usage

``` r
gap_serial_association(
  data,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  lags = 1:3,
  method = c("spearman", "kendall"),
  B = 999,
  seed = NULL
)
```

## Arguments

- data:

  A data frame in long gap-time format with one row per observed gap.

- id:

  Character scalar naming the subject identifier column.

- gap:

  Character scalar naming the gap-duration column.

- status:

  Character scalar naming the event indicator column. Completed
  recurrent gaps are coded `1`; the final censored gap is coded `0`.

- episode:

  Optional character scalar naming the within-subject episode order
  column.

- lags:

  Positive integer lags.

- method:

  Either `"spearman"` (default) or `"kendall"`. Pooled Kendall's tau is
  computed with [`stats::cor()`](https://rdrr.io/r/stats/cor.html),
  which is quadratic in the number of pairs and becomes slow for dense
  data.

- B:

  Number of within-subject permutations (at least 19).

- seed:

  Optional random-number seed.

## Value

A list of class `"wc_diagnostic"` whose `results` data frame has one row
per lag (`"lag_k"`) and, when at least two lags are requested, a
`"lag_decay"` row. Columns are the observed association (`estimate`),
its mean under the permutation null (`null_mean`), the excess
`estimate - null_mean`, the permutation p-value, and the number of
pairs. `lag_decay` is the lag-1 association minus the mean association
at the remaining lags; it is zero in expectation under exchangeability
and positive under decaying serial dependence.

## Details

Under the Wang-Chang working model (renewal given frailty), pooled
association between gaps of the same subject arises only from frailty
and is the same at every lag. Association that is elevated at lag 1 and
decays with lag indicates Markov-type serial dependence (for example
persistent burst and recovery states), which violates the Wang-Chang
assumptions.

Only completed gaps are used. The pooled correlation mixes within-pair
and between-subject comparisons, so frailty produces a positive
association at every lag even under exchangeability. Rather than
comparing with zero, each lag is compared with its permutation
distribution: each subject's completed gaps are permuted uniformly and
independently across subjects, which keeps the frailty-induced component
and the window-induced dependence. As argued in
[`gap_order_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_order_test.md),
this permutation null is exact under exchangeability; p-values are
two-sided with centring at the mean of the observed and permuted
statistics, which keeps them exactly valid. The same permutation draws
are used for all lags, so `lag_decay` is a valid joint contrast.

Censoring-adjusted estimators of serial Kendall's tau that target the
association of the underlying (uncensored) gap pairs are given by
Lakhal-Chaieb, Cook and Lin (2010) and Fu, Su and Chang (2016). This
function does not estimate that population quantity; it is a test of
exchangeability that conditions on the observed completed gaps.

## References

Lakhal-Chaieb L, Cook RJ, Lin X (2010). Inverse probability of censoring
weighted estimates of Kendall's tau for gap time analyses. *Biometrics*,
66, 1145-1152.
[doi:10.1111/j.1541-0420.2010.01404.x](https://doi.org/10.1111/j.1541-0420.2010.01404.x)
.

Fu TC, Su DH, Chang SH (2016). Serial association analyses of recurrent
gap time data via Kendall's tau. *Biostatistics*, 17, 188-202.

Wang MC, Chang SH (1999). Nonparametric estimation of a recurrent
survival function. *Journal of the American Statistical Association*,
94, 146-153.
[doi:10.1080/01621459.1999.10473831](https://doi.org/10.1080/01621459.1999.10473831)
.

## See also

[`gap_order_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_order_test.md),
[`wc_diagnostics()`](https://johnmuschelli.com/recurSurvTests/reference/wc_diagnostics.md)

## Examples

``` r
set.seed(5)
sim <- do.call(rbind, lapply(1:12, function(i) {
  g <- rexp(40, exp(rnorm(1, 0, 0.5)))
  k <- sum(cumsum(g) < 15) + 1
  g <- g[seq_len(k)]
  g[k] <- 15 - sum(g[-k])
  data.frame(id = i, gap = g, status = c(rep(1, k - 1), 0))
}))
gap_serial_association(sim, lags = 1:2, B = 199, seed = 6)$results
#>   statistic    estimate   null_mean       excess p.value n_pairs   method
#> 1     lag_1  0.04922861 0.058028200 -0.008799587   0.905     227 spearman
#> 2     lag_2  0.07880050 0.056633375  0.022167128   0.705     215 spearman
#> 3 lag_decay -0.02957189 0.001394825 -0.030966714   0.715      NA spearman
#>                                                null
#> 1 within-subject permutation of completed-gap order
#> 2 within-subject permutation of completed-gap order
#> 3 within-subject permutation of completed-gap order
```
