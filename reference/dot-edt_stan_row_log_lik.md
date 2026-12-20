# One row of the log-likelihood from the Stan program

The first row computes every row for every draw and keeps them in
`cache`, which the rows that follow read. A `prep` the program cannot
handle, or a failure, is remembered, so the R likelihood takes every
row.

## Usage

``` r
.edt_stan_row_log_lik(i, prep, cache)
```

## Arguments

- i:

  Row of the fitted data.

- prep:

  A `brmsprep` object.

- cache:

  An environment from
  [`.edt_cache_of()`](https://epidisttree.epinowcast.org/reference/dot-edt_cache_of.md),
  or `NULL`.

## Value

A vector with one value per draw, or `NULL` for the R likelihood.
