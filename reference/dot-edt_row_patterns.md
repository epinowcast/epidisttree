# Rows that share their messages below the root

The messages to the root depend only on a row's stratum and pathway, on
its dates below the root relative to the earliest of them, and on its
observation time relative to that date where it is near enough to censor
them. They do not depend on the root's own date or on where the row's
root window falls. Rows of a closed-form pathway that share these form a
*pattern*, and the Stan likelihood builds each pattern's messages once
per stratum (`epidisttree_closed_msgs()`). Each row then sums them over
its own root window. A row far from its observation time ignores it.

## Usage

``` r
.edt_row_patterns(
  dates,
  g,
  tobs,
  far,
  st,
  D,
  pairs = .edt_pairs(st),
  stratum = rep(1L, nrow(dates)),
  curve = FALSE,
  late = rep(0L, nrow(dates)),
  kw = 0L,
  tref = rep(0L, nrow(dates)),
  ewin = rep(.edt_inf_time, nrow(dates)),
  scoped = rep(0L, nrow(dates))
)
```

## Arguments

- dates:

  Integer matrix of recorded dates, one row per row of data and one
  column per event, `.edt_missing_date` or `NA` where unrecorded.

- g:

  Pathway of each row.

- tobs:

  Observation time of each row.

- far:

  Output of
  [`.edt_row_far()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_far.md).

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- D:

  Maximum delay, one for every delay or one per delay.

- pairs:

  Output of
  [`.edt_pairs()`](https://epidisttree.epinowcast.org/reference/dot-edt_pairs.md).

- stratum:

  Stratum of each row. Rows of different strata are never in one
  pattern.

- curve:

  Whether the root prior is a curve, which stores less per pattern.

- late:

  The `late` index of
  [`.edt_row_index()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_index.md).

- kw:

  Largest shift of an error kernel (see
  [`.edt_error_reach_of()`](https://epidisttree.epinowcast.org/reference/dot-edt_error_reach_of.md)).
  A row is far only when its latest record is also more than this before
  its observation time.

- tref, ewin:

  First day of each row's root window and the number of days from it a
  wrong date can fall on, as in
  [`.edt_closed()`](https://epidisttree.epinowcast.org/reference/dot-edt_closed.md).
  They are only used with a kernel (`kw > 0`), whose cut at the window's
  ends makes messages depend on them (see
  [`.edt_kernel_offsets()`](https://epidisttree.epinowcast.org/reference/dot-edt_kernel_offsets.md)).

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
