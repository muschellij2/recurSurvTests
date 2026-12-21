# Tidy a Wang-Chang-weighted Cox model

Returns one row per coefficient with the robust standard error. Follows
the `broom::tidy()` convention and is registered for use with
`broom::tidy()`.

## Usage

``` r
# S3 method for class 'wc_coxph'
tidy(x, exponentiate = FALSE, conf.int = FALSE, conf.level = 0.95, ...)
```

## Arguments

- x:

  A `wc_coxph` object.

- exponentiate:

  Logical; report hazard ratios instead of log hazard ratios.

- conf.int:

  Logical; include confidence limits.

- conf.level:

  Confidence level.

- ...:

  Unused.

## Value

A data frame with columns `term`, `estimate`, `std.error`, `robust.se`,
`statistic`, `p.value`, and optionally `conf.low` and `conf.high`.
