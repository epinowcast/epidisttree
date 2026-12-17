# First day a row's root can fall on

A row with a recorded root can have it on that day. A row without one
has its root at or after each recorded event's date less the longest
path from the root to that event, so on or after the latest of these. A
row with several possible pathways takes the earliest over them.

## Usage

``` r
.edt_root_first(date_mat, paths, st, max_delay)
```

## Arguments

- date_mat:

  Matrix of recorded dates, one column per event.

- paths:

  Possible pathways of each row, as a bit mask.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- max_delay:

  The maximum delay of each delay.

## Value

A numeric vector with one day per row.
