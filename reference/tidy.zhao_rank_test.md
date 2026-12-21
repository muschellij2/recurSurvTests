# Tidy a Zhao recurrent gap-time rank test

Returns a one-row data frame with the test result. This method follows
the `broom::tidy()` convention and is registered for use with
`broom::tidy()`.

## Usage

``` r
# S3 method for class 'zhao_rank_test'
tidy(x, ...)
```

## Arguments

- x:

  An object returned by
  [`zhao_rank_test()`](https://johnmuschelli.com/recurSurvTests/reference/zhao_rank_test.md).

- ...:

  Further arguments, currently ignored.

## Value

A one-row data frame with `estimate`, `statistic`, `p.value`,
`parameter`, `conf.low`, `conf.high`, `method`, `alternative`, and Zhao
specific columns `variance`, `variance_method`, `group0`, `group1`, and
`n_subjects`.
