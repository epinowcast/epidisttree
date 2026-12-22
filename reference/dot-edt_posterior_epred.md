# Expected number of recorded dates for `brms`

The `posterior_epred` of the custom family: the expectation of the count
`posterior_predict` replicates, exact for every row. It is that of each
possible pathway (see
[`.edt_epred_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_epred_row.md)),
averaged over the posterior of the pathway given the row's dates.

## Usage

``` r
.edt_posterior_epred(prep)
```

## Arguments

- prep:

  A `brmsprep` object.

## Value

A matrix with one row per draw and one column per row of `prep`.
