# Drop the rows that hold the days of the root window

A fit with a smooth root curve has one row per day of the root window,
with no individuals (see
[`.edt_window_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_window_rows.md)).
They are dropped when such data, for example `fit$data`, are passed to
the functions that return draws.

## Usage

``` r
.edt_drop_window_rows(data)
```

## Arguments

- data:

  An `epidist_tree_model`.

## Value

`data` without rows whose weight `n` is zero.
