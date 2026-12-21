# Plot a Wang-Chang PH check

For the score-process test, draws the standardized observed cumulative
score process (black) over gap time with simulated null processes
(grey). For the Schoenfeld test, plots weighted Schoenfeld residuals
against gap time with a lowess smooth.

## Usage

``` r
# S3 method for class 'wc_ph_test'
plot(x, which = NULL, ...)
```

## Arguments

- x:

  A `wc_ph_test` object.

- which:

  Covariate indices or names to plot. Defaults to all.

- ...:

  Further graphical arguments passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

`x`, invisibly.
