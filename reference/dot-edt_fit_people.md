# The row that each person of a fit is counted on

The row that each person of a fit is counted on

## Usage

``` r
.edt_fit_people(x, newdata = NULL)
```

## Arguments

- x:

  A fit of an `epidisttree` model.

- newdata:

  Rows to use in place of those of the fit, or `NULL`.

## Value

As
[`.edt_people()`](https://epidisttree.epinowcast.org/reference/dot-edt_people.md).
People are in the order of the rows for `newdata`, and for a fit that
did not keep their order.
