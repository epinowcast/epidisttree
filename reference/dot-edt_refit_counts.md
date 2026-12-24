# Fit again with other counts

The Stan data of the rows are those of the fit, as only their counts
change.

## Usage

``` r
.edt_refit_counts(x, n, ...)
```

## Arguments

- x:

  A fit.

- n:

  The count of each row of the fit's data.

- ...:

  Arguments for
  [`stats::update()`](https://rdrr.io/r/stats/update.html).

## Value

The refit.
