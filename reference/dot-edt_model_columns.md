# Model columns of a line list

Dates become days since each row's earliest recorded date (its anchor),
with `.edt_missing_date` where unrecorded.

## Usage

``` r
.edt_model_columns(
  data,
  date_mat,
  g,
  win,
  smooth,
  upper_mat = date_mat,
  upper = NULL
)
```

## Arguments

- data:

  The line list, rows with no recorded date dropped.

- date_mat:

  Matrix of recorded dates from
  [`.edt_date_matrix()`](https://epidisttree.epinowcast.org/reference/dot-edt_date_matrix.md).

- g:

  Pathway index of each row.

- win:

  The root window from
  [`.edt_root_window()`](https://epidisttree.epinowcast.org/reference/dot-edt_root_window.md).

- smooth:

  Whether the root prior is a smooth curve.

- upper_mat, upper:

  The last day of each recorded date from
  [`.edt_upper_matrix()`](https://epidisttree.epinowcast.org/reference/dot-edt_upper_matrix.md),
  and the `upper` argument of
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
  whose columns are not kept.

## Value

A data frame with the columns of `data` that are not event dates, and
the model's columns.
