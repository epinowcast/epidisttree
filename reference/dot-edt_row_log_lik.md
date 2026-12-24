# Log-likelihood of one person of each row

Log-likelihood of one person of each row

## Usage

``` r
.edt_row_log_lik(fit, n, rows, args)
```

## Arguments

- fit:

  A fit, or a refit with other counts.

- n:

  The counts that say which rows hold people.

- rows:

  The rows to return, among those.

- args:

  Arguments for
  [`brms::log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html).

## Value

A draw by row matrix.
