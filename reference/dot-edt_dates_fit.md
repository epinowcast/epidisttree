# Whether some true dates fit the range of each event

Every delay is from `0` to its maximum delay less one. On a tree this is
checked leaf to root: each event's feasible true dates are an interval,
narrowed by its own range and by its children.

## Usage

``` r
.edt_dates_fit(lo, hi, paths, st, max_delay, root_lo = -Inf, root_hi = Inf)
```

## Arguments

- lo, hi:

  Matrices of the first and last day each event can fall on, a row for
  each individual and a column for each event, infinite where there is
  no limit.

- paths:

  The possible pathways of each row, as a bit for each. A row fits when
  any of them does.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- max_delay:

  Maximum delay of each delay.

- root_lo, root_hi:

  First and last day of each row's root window.

## Value

A logical vector over the rows.
