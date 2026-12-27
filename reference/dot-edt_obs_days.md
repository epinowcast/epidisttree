# Read an observation date

Every function with an `obs_date` argument reads it with this, so they
take the same values and stop with the same messages.

## Usage

``` r
.edt_obs_days(obs_date, data = NULL)
```

## Arguments

- obs_date:

  A date, as a `Date`, a time or text such as `"2025-01-31"`, or `Inf`
  for none. With `data` it can also be the name of a column of dates.

- data:

  `NULL`, or a data frame that can hold a date for each row.

## Value

Days since the epoch, `Inf` for no date. There is one value, or one for
each row of `data` when `obs_date` names a column.
