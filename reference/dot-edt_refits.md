# Refit with other counts and predict people of some rows

Refits with the same counts are the same, so they are done once.

## Usage

``` r
.edt_refits(x, counts, rows, ..., keep = FALSE)
```

## Arguments

- x:

  A fit.

- counts:

  A list with the `n` of every row for each refit.

- rows:

  A list with the rows to predict for each refit, among those with
  people in `x`.

- ...:

  Arguments for the refits and
  [`brms::log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html).

- keep:

  Whether to return the refits.

## Value

A list for each refit with `log_lik`, a draw by row matrix of the
log-likelihood of one person, the `chain` of each draw, and the `fit`.
