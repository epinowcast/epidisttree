# One row of a `brmsprep` for the `epidisttree` likelihood

One row of a `brmsprep` for the `epidisttree` likelihood

## Usage

``` r
.edt_prep_row(i, prep, cache = .edt_cache_of(prep))
```

## Arguments

- i:

  Row of the fitted data.

- prep:

  A `brmsprep` object.

- cache:

  An environment of delay pmfs, as in
  [`.edt_row_pars()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_pars.md).

## Value

The row under its own pathway, from
[`.edt_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_row.md).
Its dates are relative to the anchor.
