# The possible pathways of an individual and its parameters under each

The possible pathways of an individual and its parameters under each

## Usage

``` r
.edt_row_pathways(prep, i, rw, cache = .edt_cache_of(prep))
```

## Arguments

- prep:

  A `brmsprep` object.

- i:

  Row of the fitted data.

- rw:

  Output of
  [`.edt_prep_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_prep_row.md)
  for the individual's row.

- cache:

  An environment from
  [`.edt_cache_of()`](https://epidisttree.epinowcast.org/reference/dot-edt_cache_of.md),
  or `NULL`.

## Value

A list with the possible pathways `set`, the parameters under each
pathway of the model `pars`, and `lpp`, from
[`.edt_row_lpp()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_lpp.md).
