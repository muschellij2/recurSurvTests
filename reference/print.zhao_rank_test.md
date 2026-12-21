# Print a Zhao recurrent gap-time rank test

Prints the test method, alternative, group comparison, test statistic,
estimated standard error, and p-value in the style of base R hypothesis
test output.

## Usage

``` r
# S3 method for class 'zhao_rank_test'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- x:

  An object returned by
  [`zhao_rank_test()`](https://johnmuschelli.com/recurSurvTests/reference/zhao_rank_test.md).

- digits:

  Number of significant digits to display.

- ...:

  Further arguments, currently ignored.
