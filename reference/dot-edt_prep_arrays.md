# The Stan arrays for the rows of a `brmsprep`

Rows are grouped into strata by the draws of their parameters, as the
covariates are not in `prep`. A stratum is a run of rows, so rows in any
order can be used.

## Usage

``` r
.edt_prep_arrays(prep)
```

## Arguments

- prep:

  A `brmsprep` object.

## Value

The arrays of
[`.edt_row_arrays()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_arrays.md),
with the stratum of each row under the name `brms` gives it.
