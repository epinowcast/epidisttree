# Add the rows of the root window to those of individuals

The day of an individual's row is not used in the likelihood, but `brms`
builds the terms of the curve, and `mgcv` scales a smooth, from every
row. So these days are spread evenly over the window. The terms, and
with them the growth prior, then hardly depend on the number of
individuals. The days are set once identical rows are merged, as they
would keep them apart.

## Usage

``` r
.edt_add_window_rows(data, W)
```

## Arguments

- data:

  Rows of an `epidist_tree_model`, with `edt_curve`.

- W:

  Number of days in the root window.

## Value

`data` with `root_day` set and the rows of
[`.edt_window_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_window_rows.md).
