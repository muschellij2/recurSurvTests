# Tidy a `wc_quantreg` fit

Tidy a `wc_quantreg` fit

## Usage

``` r
# S3 method for class 'wc_quantreg'
tidy(x, ...)
```

## Arguments

- x:

  A `wc_quantreg` object.

- ...:

  Unused.

## Value

A data frame with one row per term and quantile level: `term`, `tau`,
`estimate`, `std.error`, `conf.low`, `conf.high`.
