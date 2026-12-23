# Largest shift of an error kernel in each row

Largest shift of an error kernel in each row

## Usage

``` r
.edt_row_max_shift(max_shift, ewin)
```

## Arguments

- max_shift:

  Largest shift of the kernels, `0` without one.

- ewin:

  Number of days from the start of each row's root window a wrong date
  can fall on. A shift is less than it.

## Value

The largest shift of each row, as in `epidisttree_row_max_shift()`.
