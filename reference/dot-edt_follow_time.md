# Time each row was followed

A row is followed to its last contact date, or to its observation time
where it has none.

## Usage

``` r
.edt_follow_time(last_contact, data, row_obs)
```

## Arguments

- last_contact:

  `NULL` or the name of a column of `data` of last contact dates, `NA`
  for the row's observation time. A column that is not valid is left for
  [`.edt_censor_time()`](https://epidisttree.epinowcast.org/reference/dot-edt_censor_time.md)
  to report.

- data:

  The line list.

- row_obs:

  Observation time of each row, from
  [`.edt_obs_time()`](https://epidisttree.epinowcast.org/reference/dot-edt_obs_time.md).

## Value

A numeric vector of times, as days since the epoch.
