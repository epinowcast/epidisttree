# Closed-form indices of each row

Everything the closed-form likelihood needs from a row that does not
depend on parameters, built once in R rather than in every gradient. As
in epidist's marginal model, Stan then only looks these up.

## Usage

``` r
.edt_data_index(data, rows = .edt_index_rows(data))
```

## Arguments

- data:

  An `epidist_tree_model`.

- rows:

  Output of
  [`.edt_index_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_index_rows.md).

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

## Details

A row near its observation time sums its roots up to its latest recorded
date and looks the later roots up. The lookup assumes each row's root
window ends at its observation time, as
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
builds it. Rows far from their observation time are indexed as if it
were infinite.
