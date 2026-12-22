# The rows of a `brmsprep` that hold the days of a root curve

Other rows can hold no individuals too, such as those of an individual
under another pathway and the padding of
[`.edt_block_layout()`](https://epidisttree.epinowcast.org/reference/dot-edt_block_layout.md).

## Usage

``` r
.edt_window_days(prep, curve)
```

## Arguments

- prep:

  A `brmsprep` object.

- curve:

  The number of the curve, its `edt_curve`.

## Value

The rows in the order of the days (see
[`.edt_window_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_window_rows.md)).
