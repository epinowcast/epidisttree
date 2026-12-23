# The true values a user has to give, with their meanings

Group effects and the coefficients of smooths and Gaussian processes are
drawn. The root curve is a share of each day, so its intercept has no
effect.

## Usage

``` r
.edt_needed_values(fit)
```

## Arguments

- fit:

  Output of
  [`.edt_unsampled_fit()`](https://epidisttree.epinowcast.org/reference/dot-edt_unsampled_fit.md).

## Value

A data frame with `variable` and `description`. It aborts on a term with
a hidden value for each row, such as `me()`.
