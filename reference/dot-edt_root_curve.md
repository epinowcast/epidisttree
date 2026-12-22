# The log root curve of a row of a `brmsprep`

The curve is the `lroot` distributional parameter on the rows that hold
the days of the row's root curve, which have an `edt_unit` of zero (see
[`.edt_window_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_window_rows.md)).
It is normalised over the window for each draw.

## Usage

``` r
.edt_root_curve(prep, cache = .edt_cache_of(prep), i = 1L)
```

## Arguments

- prep:

  A `brmsprep` object.

- cache:

  An environment that keeps each curve of the last `prep`, as rows of
  one curve share it.

- i:

  The row.

## Value

A draw by day matrix of the log root prior over the root window.
