# Draft report for quantreg: `coef.crq()` mislabels columns

Checked against quantreg 5.99.1 (installed) and the source of 6.1 (current
CRAN release, 2025-03-10). The DESCRIPTION has no `BugReports` field, so the
report goes to the maintainer (`maintainer("quantreg")`).

`wc_quantreg()` no longer depends on this: it reads `fit$sol` directly
(`.wcq_coef()` in `R/wc_quantreg.R`).

## 1. Bug: wrong labels when a requested tau is below the solved range

For a right-censored fit, `coef.crq()` drops requested taus outside
`(min(r), max(r))`. It then pads with `NA` **on the right**
(`cbind(coef, matrix(NA, ...))`) but labels the columns with all requested
taus in sorted order. A tau below the solved range therefore shifts every
later coefficient one column to the left, under the wrong label. Nothing
warns.

```r
library(quantreg); library(survival)
set.seed(3); n <- 200; x <- rbinom(n, 1, .5)
y <- rexp(n, exp(-.5 * x)); cc <- rexp(n, .3)
t <- pmin(y, cc); d <- as.integer(y <= cc)
f <- crq(Surv(t, d) ~ x, method = "PengHuang", grid = seq(.05, .5, by = .05))
f$sol[, 1:2]                  # tau 0.05: (0.0591, 0.0495); tau 0.10: (0.1545, -0.0053)
coef(f, c(.05, .10, .449))
#             tau= 0.050  tau= 0.100 tau= 0.449
# (Intercept)  0.1545      0.6024        NA      <- the tau = 0.10 and 0.449 values
# x           -0.0053      0.4164        NA         under the wrong labels
```

Suggested fix: compute the in-range mask, fill an `NA` matrix with one
column per requested tau, and assign the interpolated coefficients to the
in-range columns. This handles both censoring types without relying on
which side the `NA` columns fall.

## 2. Boundary: a tau equal to the first or last solved tau returns NA

`ts <- taus[taus > min(r) & taus < max(r)]` uses strict inequalities, so a
tau equal to the first or last solved tau is reported as `NA` although `sol`
contains it. In the example above, `coef(f, .45)` is `NA` but `f$sol[, 9]`
is the tau = 0.45 solution. Using `>=` and `<=` would fix it, with an exact
match returning the stored column.

## 3. Question: the Peng–Huang solution drops the last grid point

`crq.fit.pen()` keeps `J <- z$m - 1` columns, so the last requested grid
point never appears in `sol`. With `grid = seq(.05, .5, by = .05)`, `sol`
ends at 0.45. The help page describes `grid` as the "vector of quantiles at
which the solution is desired". Either the last point is not estimable by
construction, in which case the help should say so, or it is being dropped
unintentionally.

## Not a bug: case weights

`crq.fit.pen()` multiplies `x` and `y` by `weights`. With a fixed grid, this
reproduced row duplication exactly (max difference 3e-10) and is invariant to
rescaling the weights (6e-11). So `weights` gives a correct weighted
Peng–Huang fit, and `wc_quantreg()` relies on that.
