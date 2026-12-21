# Sleep-bout durations in the Newcastle polysomnography data

``` r

library(recurSurvTests)
```

## Data

`newcastle_bouts` holds the sleep bouts of 28 sleep-clinic patients,
each recorded for one night by polysomnography and scored in 30-second
epochs (van Hees et al. 2015; data on Zenodo,
<doi:10.5281/zenodo.1160410>, CC BY 4.0). A sleep bout runs from falling
asleep to the next awakening of at least two wake epochs (1 minute); the
window runs from sleep onset to the final awakening. Each night is one
subject’s sequence of gap times.

``` r

d <- newcastle_bouts
head(d)
#>   id episode   gap status disorder              diagnosis    sex age
#> 1  1       1  15.5      1 disorder idiopathic hypersomnia female  25
#> 2  1       2 253.0      1 disorder idiopathic hypersomnia female  25
#> 3  1       3  45.5      1 disorder idiopathic hypersomnia female  25
#> 4  1       4  24.5      1 disorder idiopathic hypersomnia female  25
#> 5  1       5  12.5      1 disorder idiopathic hypersomnia female  25
#> 6  1       6  18.0      1 disorder idiopathic hypersomnia female  25
n_bouts <- tapply(d$status, d$id, sum)
summary(as.vector(n_bouts))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>    7.00   15.50   19.00   20.39   21.25   57.00
table(unique(d[, c("id", "disorder")])$disorder)
#> 
#>     none disorder 
#>        8       20
```

The number of bouts per night ranges from 7 to 57. Fragmented sleepers
contribute many short bouts, so a curve that pools every bout weights
them heavily.

## Wang-Chang versus pooled bout survival

``` r

wc <- wc_surv(d, episode = "episode")
pooled <- psh_surv(d, episode = "episode")
med <- function(s) min(s$time[s$surv <= 0.5])
c(wang_chang = med(wc), pooled = med(pooled))
#> wang_chang     pooled 
#>       13.0        9.5
```

The Wang-Chang curve gives each night total weight one. Its median sleep
bout is 13 minutes; the pooled product-limit curve, which weights each
night by its number of bouts, gives 9.5 minutes.
[`gap_frailty_test()`](https://johnmuschelli.com/recurSurvTests/reference/gap_frailty_test.md)
asks whether the difference exceeds what a renewal process with no
between-night heterogeneity would produce:

``` r

fr <- gap_frailty_test(d, episode = "episode", B = 999, seed = 1)
fr
#> Renewal-null test for between-subject heterogeneity (frailty) 
#> 
#>       statistic estimate   null_mean p.value alternative
#>  overdispersion 4.597206  0.90451224   0.001     greater
#>       wc_vs_psh 2.397110 -0.07275798   0.003   two.sided
#>                                         null
#>  renewal simulation from pooled Kaplan-Meier
#>  renewal simulation from pooled Kaplan-Meier
```

Both statistics reject the renewal null, so the choice of weighting
matters here: the pooled curve describes a typical bout, the Wang-Chang
curve a typical night.

``` r

plot(wc$time, wc$surv, type = "s", log = "x", xlab = "Sleep-bout duration (min)",
     ylab = "Survival", ylim = c(0, 1))
lines(pooled$time, pooled$surv, type = "s", lty = 2)
legend("topright", c("Wang-Chang (per night)", "Pooled (per bout)"),
       lty = 1:2, bty = "n")
```

![](newcastle-psg_files/figure-html/plot-1.png)

## Comparing patients with and without a sleep disorder

``` r

by_group <- sapply(c("none", "disorder"), function(g) {
  med(wc_surv(d[d$disorder == g, ], episode = "episode"))
})
by_group
#>     none disorder 
#>     20.5     11.5
```

The no-disorder group has only 8 participants. The jackknife reference
of
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md)
has few effective degrees of freedom here:

``` r

jk <- wc_logrank(d, "disorder", episode = "episode", rho = 0)
c(p.value = jk$p.value, nu_hat = jk$nu_hat)
#>   p.value    nu_hat 
#> 0.1838435 6.4766283
```

With `nu_hat` near 6.5 the analytic reference is not trustworthy, so we
use studentized permutation references:

``` r

set.seed(1)
tests <- c(
  logrank_rho0 = wc_logrank(d, "disorder", episode = "episode", rho = 0,
                            inference = "permutation", B = 999, seed = 1)$p.value,
  logrank_rho1 = wc_logrank(d, "disorder", episode = "episode", rho = 1,
                            inference = "permutation", B = 999, seed = 1)$p.value,
  maxcombo = wc_maxcombo_test(d, "disorder", episode = "episode", B = 999,
                              seed = 1)$p.value,
  cramer_von_mises = wc_curve_test(d, "disorder", episode = "episode",
                                   B = 999, seed = 1)$p.value
)
round(tests, 3)
#>     logrank_rho0     logrank_rho1         maxcombo cramer_von_mises 
#>            0.136            0.051            0.155            0.048
```

Bouts are shorter in the disorder group (median 11.5 versus 20.5
minutes), but with 8 and 20 nights the evidence is weak. This vignette
reports several tests to show how they behave; an analysis should
pre-specify one, for example MaxCombo, which was the most powerful test
in most of our crossing and delayed-effect simulations.

## Regression on age, sex and disorder

``` r

cox <- wc_coxph(~ disorder + age + sex, d, episode = "episode")
cox
#> Wang-Chang-weighted marginal Cox model for recurrent gap times
#> Estimand: hazard ratio of the WC-type marginal gap hazard (not conditional/frailty, not calendar time)
#> Subjects: 28   used gaps: 571   events: 571   ties: breslow
#> 
#>                  estimate hazard_ratio robust_se       z p.value
#> disorderdisorder  0.19030       1.2096  0.142130  1.3389  0.1806
#> age               0.01032       1.0104  0.006458  1.5986  0.1099
#> sexmale          -0.10784       0.8978  0.173773 -0.6206  0.5349
#> 
#> Robust score test = 6.696 on 3 df, p = 0.08226
aft <- wc_aft(~ disorder + age + sex, d, episode = "episode", B = 200, seed = 1)
aft
#> Wang-Chang-weighted (1/m*) Gehan AFT model for recurrent gap times
#> Subjects: 28, used gaps: 571, events: 571
#> Standard errors: subject-weighted bootstrap, B = 200
#> Positive coefficients mean longer gaps (time ratio = exp(coef)).
#> 
#>              term estimate std.error statistic p.value time.ratio conf.low
#>  disorderdisorder -0.32803  0.200178   -1.6387 0.10127     0.7203 -0.72037
#>               age -0.02187  0.009069   -2.4115 0.01589     0.9784 -0.03964
#>           sexmale  0.16705  0.257310    0.6492 0.51621     1.1818 -0.33727
#>  conf.high
#>   0.064308
#>  -0.004095
#>   0.671366
```

Both models target the Wang-Chang marginal bout distribution. In the
accelerated failure time model each year of age multiplies a typical
bout’s length by 0.978.

## Caveats

- The window is defined from the data (sleep onset and final awakening),
  and sleep and wake bouts alternate; bout counts therefore depend on
  the bouts themselves. The Wang-Chang weighting assumes a night’s bouts
  are exchangeable.
- Scoring is at 30-second resolution, so bout durations are tied at
  multiples of 0.5 minutes.
- The 28 patients have a range of diagnoses; `disorder` pools them.

## References

van Hees VT, Sabia S, Anderson KN, et al. (2015). A novel, open access
method to assess sleep duration using a wrist-worn accelerometer. *PLOS
ONE*, 10(11), e0142533. <doi:10.1371/journal.pone.0142533>.

van Hees VT, Charman S, Anderson K (2018). Newcastle polysomnography and
accelerometer data (version 1.0). Zenodo. <doi:10.5281/zenodo.1160410>.
