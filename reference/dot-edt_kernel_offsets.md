# Distances from a record to what cuts its error kernel

The evidence a record gives about the true date `u` of its event is cut
by the ends of the root window and by the observation time (see
`epidisttree_kernel_ev()`). It depends on the distances from the record
to each, which stop mattering at the kernel's reach: twice the largest
shift for the ends of the window, and the largest shift for the
observation time. Rows with the same capped distances have the same
evidence.

## Usage

``` r
.edt_kernel_offsets(y, tref, ewin, tl, max_shift, last = y)
```

## Arguments

- y:

  Recorded dates.

- tref, ewin:

  First day of the root window and number of days from it a wrong date
  can fall on.

- tl:

  Observation time, `NA` or infinite for none.

- max_shift:

  Largest shift of the kernels.

- last:

  Last day of each record, `y` for a single day. The kernels of the days
  of a range are cut alike when its ends are, so the first day gives the
  distance to the start of the window and the last day the others.

## Value

An integer matrix with a column for the capped distance to the first day
of the window, to its last day and to the observation time. A record
outside the window has no kernel, so its distances to the ends stop at
minus its number of days, where a range has left it.
