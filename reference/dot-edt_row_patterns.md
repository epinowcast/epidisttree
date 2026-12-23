# Rows that share their messages below the root

The messages to the root depend only on a row's stratum and pathway, on
its dates below the root relative to the earliest of them, and on its
observation time relative to that date where the row is pending. They do
not depend on the root's own date or on where the row's root window
falls. Rows of a closed-form pathway that share these form a *pattern*,
and the Stan likelihood builds each pattern's messages once per stratum
(`epidisttree_closed_msgs()`). Each row then sums them over its own root
window. A row whose events have all occurred ignores its observation
time. A range of days for the root's date does not enter its messages
either, so only the row's own sum depends on that range. The messages do
depend on the ranges of the events below the root, so rows share a
pattern only when those ranges have the same widths. A row that has a
range and does not use the closed form builds its own messages in Stan.

## Usage

``` r
.edt_row_patterns(rows)
```

## Arguments

- rows:

  Output of
  [`.edt_index_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_index_rows.md).
  Rows of different strata never share a pattern. With a root curve less
  is stored per pattern.

## Value

An integer matrix with one row per row of data and three columns: the
pattern of the row, then the first position before and the last position
of its messages in the Stan store. Positions do not overlap between
patterns, and those of a stratum's patterns are contiguous when rows are
sorted by stratum.

## Details

Rows of other pathways share their grid of messages to the root in the
same way (`epidisttree_grid_msgs()`). The grid's messages stop changing
once its observation time is past the grid and every delay from it.
