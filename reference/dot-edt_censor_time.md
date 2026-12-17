# Censoring time of each row of a line list

Censoring time of each row of a line list

## Usage

``` r
.edt_censor_time(last_contact, data, date_mat, win, out, st, entry)
```

## Arguments

- last_contact:

  `NULL` or the name of a column of `data` of last contact dates, `NA`
  for the row's observation time.

- data:

  The line list.

- date_mat:

  Matrix of recorded dates as integers.

- win:

  The root window from
  [`.edt_root_window()`](https://epidisttree.epinowcast.org/reference/dot-edt_root_window.md).

- out:

  The model columns from
  [`.edt_model_columns()`](https://epidisttree.epinowcast.org/reference/dot-edt_model_columns.md).

- st:

  The tree structure from
  [`.edt_delay_structure()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_structure.md).

- entry:

  `NULL` or an event name.

## Value

An integer vector of censoring times in days from each row's anchor, the
row's `edt_tobs` where there is no last contact date.
