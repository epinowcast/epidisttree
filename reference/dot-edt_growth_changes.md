# Change of each column from day to day of the root window

Change of each column from day to day of the root window

## Usage

``` r
.edt_growth_changes(x, days)
```

## Arguments

- x:

  A matrix with a row for each row of the data.

- days:

  Output of
  [`.edt_window_grid()`](https://epidisttree.epinowcast.org/reference/dot-edt_window_grid.md).

## Value

A matrix with a row for each pair of days next to each other in a curve,
and the columns of `x`. A column that only changes by rounding has
zeros.
