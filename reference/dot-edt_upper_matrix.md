# The last day of each recorded date of a line list

A date that is a single day ends on itself. An interval ends on the day
given in the column of its event in `upper`. A last day after the
observation time is set to it.

## Usage

``` r
.edt_upper_matrix(data, upper, date_mat, obs_date)
```

## Arguments

- data:

  The line list.

- upper:

  Output of
  [`.edt_upper_columns()`](https://epidisttree.epinowcast.org/reference/dot-edt_upper_columns.md).

- date_mat:

  Matrix of first days from
  [`.edt_date_matrix()`](https://epidisttree.epinowcast.org/reference/dot-edt_date_matrix.md).

- obs_date:

  The `obs_date` of
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

## Value

An integer matrix like `date_mat` with the last day of each recorded
date.
