# The rows of a context of [`.edt_row_patterns()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_patterns.md) in `keep`

The rows of a context of
[`.edt_row_patterns()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_patterns.md)
in `keep`

## Usage

``` r
.edt_ctx_rows(ctx, keep)
```

## Arguments

- ctx:

  The list
  [`.edt_row_index()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_index.md)
  passes to its helpers, with the dates, pathway, observation time,
  `far`, stratum, `late`, `tref`, `ewin` and `scoped` of each row, and
  the rest as given to it.

- keep:

  Logical or integer index of the rows.

## Value

`ctx` with only those rows.
