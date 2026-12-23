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
.edt_row_kid_tables(ctx)
```

## Arguments

- ctx:

  The list
  [`.edt_row_index()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_index.md)
  builds for its helpers (see
  [`.edt_row_patterns()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_patterns.md)).
  Rows of different strata never share a table. `nodes` is the number of
  nodes of the time within the day, and a table of a scoped root has one
  column for each.

## Value

An integer matrix with one row per row of data and three columns for
each child of the root of the pathway with the most: the number of the
child's table, `0` for none, the position before it in the Stan store
and its length. Tables do not overlap, and those of a stratum are
contiguous when rows are sorted by stratum.

## Details

A table runs from one day more than the delays can reach before the
first of the records and the observation time, to one day after the last
of them. A date known to a range of days counts by its first day at the
start and its last at the end, and the widths of the ranges of the child
and the leaf are part of the table's key. With no record and no
observation time it holds the one value of a constant message. With no
record and an observation time it is centred on that time. With a kernel
error the table also depends on how far each record is from the ends of
the root window and from the observation time, up to the reach of the
kernel (see
[`.edt_kernel_offsets()`](https://epidisttree.epinowcast.org/reference/dot-edt_kernel_offsets.md)),
and runs the kernel's largest shift further each way.
