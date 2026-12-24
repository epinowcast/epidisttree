# Stop when a refit leaves a coefficient with neither data nor a prior

A coefficient with a flat prior needs data. It has them when its value
can be told from the predictor on the rows with people, together with
the intercept and the other coefficients with flat priors. The rows of a
parameter are those that can say something about it (see
[`.edt_informed_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_informed_rows.md)).

## Usage

``` r
.edt_check_informed(x, counts)
```

## Arguments

- x:

  A fit.

- counts:

  A list with the `n` of every row for each refit.

## Value

`NULL`, invisibly, or an error that names the coefficients.
