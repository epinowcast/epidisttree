# Observation time of each row of a line list

Observation time of each row of a line list

## Usage

``` r
.edt_obs_time(obs_date, data, date_mat)
```

## Arguments

- obs_date:

  `NULL`, a date, `Inf`, or the name of a column of `data`.

- data:

  The line list.

- date_mat:

  Matrix of the last day of each recorded date, as integers.

## Value

A numeric vector with one observation time per row, as days since the
epoch, `Inf` for no censoring. With `obs_date = NULL` every row gets the
latest recorded date.
