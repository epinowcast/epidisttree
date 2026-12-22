# The rows of a `brmsprep` as model data

`brms` keeps the arrays of the Stan data that the fit was given when it
prepares other rows, so whatever depends on the rows is built from this.

## Usage

``` r
.edt_prep_data(prep)
```

## Arguments

- prep:

  A `brmsprep` object.

## Value

An `epidist_tree_model` with the columns of
[`.edt_vint_cols()`](https://epidisttree.epinowcast.org/reference/dot-edt_vint_cols.md),
`y` and `n`, and the settings of the fit.
