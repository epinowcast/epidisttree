# Rows with an event integrated over its time within the day

A row is a within-day row if an event of its pathway is unrecorded,
shares its time between two or more delays (a parent and children, or a
root with two children) and has recorded dates on two sides of it. The
sides are the part of the tree outside its subtree and each child's
subtree. This is `epidisttree_within_day()` in Stan.

## Usage

``` r
.edt_row_within_day(dates, g, st, nodes)
```

## Arguments

- dates:

  Integer matrix of recorded dates, one row per row of data and one
  column per event, `.edt_missing_date` or `NA` where unrecorded.

- g:

  Pathway of each row.

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- nodes:

  Number of nodes. With `1` there are no within-day rows.

## Value

An integer vector, `1` for a within-day row and `0` otherwise.
