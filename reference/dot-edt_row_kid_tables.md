# Tables of the messages of the children of the root that rows share

The message to the root from a child of the root and the leaf below it
depends on the root's day only through the days to their records and to
the observation time. It depends on the child's delays, the leaf's
delay, which of the two are recorded, the days between their records,
and the days from the first of them to the observation time. It does not
depend on the other events of the row or the pathway. Rows of a stratum
with the same child share one table of that message
(`epidisttree_kid_table()`), and each pattern's messages to the root are
the product of its children's tables (`epidisttree_closed_msgs()`). A
row far from its observation time has no such time in its key.

## Usage

``` r
.edt_row_kid_tables(
  dates,
  g,
  tobs,
  far,
  st,
  D,
  stratum,
  pairs = .edt_pairs(st),
  kw = 0L,
  tref = rep(0L, nrow(dates)),
  ewin = rep(.edt_inf_time, nrow(dates)),
  scoped = rep(0L, nrow(dates)),
  nodes = 1L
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

- stratum:

  Stratum of each row. Rows of different strata never share a table.

- pairs:

  Output of
  [`.edt_pairs()`](https://epidisttree.epinowcast.org/reference/dot-edt_pairs.md).

- kw, tref, ewin:

  As in
  [`.edt_row_index()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_index.md).

- scoped:

  Output of
  [`.edt_row_scope()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_scope.md).

- nodes:

  Number of nodes of the time within the day. A table of a scoped root
  has one column for each.

## Value

An integer matrix with one row per row of data and three columns for
each child of the root of the pathway with the most: the number of the
child's table, `0` for none, the position before it in the Stan store
and its length. Tables do not overlap, and those of a stratum are
contiguous when rows are sorted by stratum.

## Details

A table runs from one day more than the delays can reach before the
first of the records and the observation time, to one day after the last
of them. With no record and no observation time it holds the one value
of a constant message. With no record and an observation time it is
centred on that time. With a kernel error the table also depends on how
far each record is from the ends of the root window and from the
observation time, up to the reach of the kernel (see
[`.edt_kernel_offsets()`](https://epidisttree.epinowcast.org/reference/dot-edt_kernel_offsets.md)),
and runs the kernel's largest shift further each way.
