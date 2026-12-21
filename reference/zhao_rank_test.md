# Zhao et al. extended recurrent gap-time rank test

Tests equality of two Wang–Chang marginal recurrent gap-time survival
distributions using the extended rank-test construction of Zhao et al.
(2020). Unlike
[`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md),
this function uses Zhao et al.'s adjusted subject-level residuals (their
Equation 6) to estimate the robust variance.

## Usage

``` r
zhao_rank_test(
  data,
  group,
  id = "id",
  gap = "gap",
  status = "status",
  episode = NULL,
  test = c("logrank", "gehan_breslow", "peto_prentice"),
  variance_method = c("zhao_eq6", "pooled_risk"),
  alternative = c("two.sided", "greater", "less"),
  tau = Inf
)
```

## Arguments

- data:

  A data frame in long recurrent gap-time format.

- group:

  Character scalar naming a subject-level two-group variable.

- id, gap, status, episode:

  See
  [`wc_logrank()`](https://johnmuschelli.com/recurSurvTests/reference/wc_logrank.md).

- test:

  Rank weight: `"logrank"` (LR), `"gehan_breslow"` (GB), or
  `"peto_prentice"` (PP).

- variance_method:

  Robust variance residual. The default `"zhao_eq6"` follows the
  group-specific denominator printed in Zhao et al.'s Equation 6.
  `"pooled_risk"` is a package-added sensitivity option that uses the
  pooled risk-set denominator; its subject residuals sum exactly to the
  score.

- alternative:

  Alternative for the normal-score p-value.

- tau:

  Optional upper truncation time.

## Value

An object of class `zhao_rank_test`, containing the unstandardized score
`W`, robust variance `variance`, standard error, normal score `z`,
p-value, subject residuals, and event-time details. `group1` is the
treatment group, determined by second appearance among subjects; a
positive score corresponds to more events in `group1`.

## Details

The default variance implementation follows the printed group-specific
denominator in Equation 6 of Zhao et al. (2020). The alternative
`"pooled_risk"` denominator is package-added and is not specified by the
paper. Neither option has been validated against author code.

The implementation follows Equations 3, 6, and 7 of Zhao et al. (2020).
The paper presents its calculation without tied observed times. Here,
tied events are handled by aggregating their Wang–Chang weighted
increments at a common time; this is a natural extension, but is not
separately derived in that paper. Peto–Prentice weights use the pooled
Wang–Chang survival estimate `exp(-cumulative hazard)`, as defined in
the paper.

## References

Zhao Q, Zhang B, LaValley MP, Massaro JM, Lunetta KL, Chang M (2020).
Extended rank tests for analyzing recurrent event data. *Statistics in
Biopharmaceutical Research*, 12(1), 90-98.
[doi:10.1080/19466315.2019.1601596](https://doi.org/10.1080/19466315.2019.1601596)
.

## Examples

``` r
dat <- data.frame(
  id = rep(1:4, each = 3), episode = rep(1:3, 4),
  gap = c(2, 3, 4, 1, 4, 3, 2, 2, 5, 1, 3, 4),
  status = rep(c(1, 1, 0), 4),
  arm = rep(c("A", "A", "B", "B"), each = 3)
)
zhao_rank_test(dat, group = "arm", episode = "episode",
               variance_method = "zhao_eq6")
#> 
#>  Zhao et al. extended logrank rank test
#> 
#> data:  recurrent gap times in B and A 
#> logrank score = 0.4167 , z = 0.4583 , p-value = 0.6467 
#> alternative hypothesis: two.sided 
#> sample estimates:
#> score (W) 0.4167
#> standard error 0.9091
#> variance method zhao_eq6
#> 
```
