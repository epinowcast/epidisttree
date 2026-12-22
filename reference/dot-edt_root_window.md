# Observation times and root window of a line list

The window runs from `date_min` to the latest finite observation time,
or to the latest recorded date if that is later. Wrong dates can fall on
any day of it. A row's root window ends at its observation time. Without
censoring it ends at the latest first recorded date that another date of
its row supports (see
[`.edt_supported_first()`](https://epidisttree.epinowcast.org/reference/dot-edt_supported_first.md)),
or at the latest first recorded date when no row has one. A root falls
on or before its row's first recorded date unless that date is wrong.
Later days hold few roots, and a growing root prior puts its most mass
there, so a late date that is its row's only one does not move the end.

## Usage

``` r
.edt_root_window(
  data,
  date_mat,
  obs_date,
  date_min,
  start,
  paths,
  st,
  max_delay,
  upper_mat = date_mat
)
```

## Arguments

- data:

  The line list, rows with no recorded date dropped.

- date_mat:

  Matrix of recorded dates from
  [`.edt_date_matrix()`](https://epidisttree.epinowcast.org/reference/dot-edt_date_matrix.md).

- obs_date, date_min:

  As in
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

- start:

  The first day of the window when `date_min` is `NULL`, from
  [`.edt_root_first()`](https://epidisttree.epinowcast.org/reference/dot-edt_root_first.md).
  It is the earliest day any row's root can fall on, or the earliest
  recorded date if that is earlier.

- paths, st, max_delay:

  As in
  [`.edt_supported_first()`](https://epidisttree.epinowcast.org/reference/dot-edt_supported_first.md).

- upper_mat:

  Matrix of the last day of each recorded date, from
  [`.edt_upper_matrix()`](https://epidisttree.epinowcast.org/reference/dot-edt_upper_matrix.md).

## Value

A list with `row_obs`, each row's observation time (`Inf` for no
censoring), `inf`, whether it is `Inf`, `row_end`, the last day a row's
wrong dates can fall on, `row_root_end`, the end of each row's root
window, `start` and `end`, the first and last days of the whole window,
and `root_end`, the last day of any root window. Days are integers since
the epoch.
