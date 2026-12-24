# Which rows hold the days of the root window

They hold no individuals and belong to none (see
[`.edt_window_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_window_rows.md)).
New data for a prediction may have no `edt_unit`.

## Usage

``` r
.edt_in_window(data)
```

## Arguments

- data:

  Rows of an `epidist_tree_model`, or new data with `n`.

## Value

A logical vector over the rows.
