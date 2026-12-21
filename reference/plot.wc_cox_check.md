# Plot an averaged-residual model check

Draws the observed cumulative residual process (black) against the
covariate or linear predictor, with simulated null processes (grey).

## Usage

``` r
# S3 method for class 'wc_cox_check'
plot(x, which = NULL, ...)
```

## Arguments

- x:

  A `wc_cox_check` object of type `"functional_form"` or `"link"`.

- which:

  Process indices or names to plot. Defaults to all.

- ...:

  Further graphical arguments passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

`x`, invisibly.
