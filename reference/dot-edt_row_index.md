# Closed-form indices of each row

Everything the closed-form likelihood needs from a row that does not
depend on parameters, built once in R rather than in every gradient. As
in epidist's marginal model, Stan then only looks these up.

## Usage

``` r
.edt_row_index(
  dates,
  g,
  tobs,
  st,
  D,
  n_k,
  pairs = .edt_pairs(st),
  far = .edt_row_far(upper, g, tobs, st, D, kw),
  split = TRUE,
  stratum = rep(1L, nrow(dates)),
  curve = FALSE,
  kw = 0L,
  tref = rep(0L, nrow(dates)),
  ewin = rep(.edt_inf_time, nrow(dates)),
  nodes = 1L,
  upper = dates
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

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- D:

  Maximum delay, one for every delay or one per delay.

- n_k:

  Number of delays.

- pairs:

  Output of
  [`.edt_pairs()`](https://epidisttree.epinowcast.org/reference/dot-edt_pairs.md).

- far:

  Output of
  [`.edt_row_far()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_far.md).
  Rows far from their observation time are indexed as if it were
  infinite.

- split:

  Whether rows near their observation time sum their roots up to their
  latest recorded date and look the later roots up. `FALSE` sums every
  root of a near row, which the tests use as the reference. The lookup
  assumes each row's root window ends at its observation time, as
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
  builds it.

- stratum:

  Stratum of each row, as in
  [`.edt_row_patterns()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_patterns.md).

- curve:

  Whether the root prior is a curve, as in
  [`.edt_row_patterns()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_patterns.md).

- kw:

  Largest shift of an error kernel (see
  [`.edt_error_reach_of()`](https://epidisttree.epinowcast.org/reference/dot-edt_error_reach_of.md)).
  A row is far only when its latest record is also more than this before
  its observation time.

- tref, ewin:

  First day of each row's root window and the number of days from it a
  wrong date can fall on. They are only used with a kernel (`kw > 0`),
  whose cut at the window's ends makes messages depend on them (see
  [`.edt_kernel_offsets()`](https://epidisttree.epinowcast.org/reference/dot-edt_kernel_offsets.md)).

- upper:

  Last day of each recorded date, as `dates`. It is after the first day
  of a date known only to a range of days.

## Value

A list of integer arrays, each with one row per row of data:

- `cfcol`, by event: the column of the event's evidence coefficients in
  Stan, `kind * E + e` for event `e` of `E` with a record of kind `0`
  (unrecorded), `1` (recorded by the observation time) or `2` (recorded
  after it), so above `E` means recorded;

- `root`: the earliest and the latest recorded day;

- `basis` and `offset`, by child of the root (up to two) and term
  (five): the basis function (`-1` for no term, `0` for a constant) and
  offset of each term of the child's message to the root. Basis
  functions are numbered as in
  [`.edt_tables()`](https://epidisttree.epinowcast.org/reference/dot-edt_tables.md);

- `far`: as `far`;

- `late`: the pathway and recorded pattern of each row with a finite
  observation time, and `0` for every other row. A root after a row's
  latest recorded date, or after its reach (see
  [`.edt_row_far()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_far.md))
  before its observation time if far, makes every record wrong. So the
  likelihood of those roots depends only on the pathway, the pattern and
  how far the observation time is from the cut. The Stan likelihood
  builds it once per stratum, pathway and pattern and looks each row's
  value up. A row without an observation time sums every root, as none
  is cut.

- `mpat`: the output of
  [`.edt_row_patterns()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_patterns.md).

- `kmsg`: the output of
  [`.edt_row_kid_tables()`](https://epidisttree.epinowcast.org/reference/dot-edt_row_kid_tables.md).
