# The strata columns of draws for individuals

A covariate derived from the pathway is left out, as it follows the
pathway each draw samples, which has its own column.

## Usage

``` r
.edt_individual_strata(object, newdata)
```

## Arguments

- object:

  A fit.

- newdata:

  The rows of the draws.

## Value

A data frame of the other strata columns, or `NULL` without any.
