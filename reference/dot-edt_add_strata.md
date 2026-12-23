# Put the strata columns before the columns of draws

The draws keep their own columns. A strata column with the name of one
of them is left out, and a message names it.

## Usage

``` r
.edt_add_strata(out, strata, at = out$.row)
```

## Arguments

- out:

  A data frame of draws.

- strata:

  `NULL` or the strata columns, with a row for each row of the data.

- at:

  The row of `strata` for each row of `out`.

## Value

`out` with the other strata columns first.
