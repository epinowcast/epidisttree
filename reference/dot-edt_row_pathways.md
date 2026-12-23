# An individual's row under each pathway

An individual's row under each pathway

## Usage

``` r
.edt_row_pathways(rw, prep, cache = .edt_cache_of(prep))
```

## Arguments

- rw:

  The individual's row, from
  [`.edt_prep_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_prep_row.md).

- prep:

  A `brmsprep` object.

- cache:

  An environment from
  [`.edt_cache_of()`](https://epidisttree.epinowcast.org/reference/dot-edt_cache_of.md),
  or `NULL`.

## Value

A list with `rows`, the individual's row under each pathway of the
model, `set`, the indices of its possible pathways, and `lpp`, from
[`.edt_row_lpp()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_lpp.md).
A pathway whose parameters are on another row of the data takes them
from there. The others keep the parameters of `rw`.
