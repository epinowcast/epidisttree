# Key of the kernel cuts of the records of each row

Key of the kernel cuts of the records of each row

## Usage

``` r
.edt_kernel_key(
  dates,
  obs,
  tref,
  ewin,
  tl,
  kw,
  skip,
  cols = NULL,
  upper = dates
)
```

## Arguments

- dates:

  Matrix of dates, one column per event.

- obs:

  Logical matrix of recorded dates.

- tref, ewin:

  First day of the root window and number of days from it a wrong date
  can fall on.

- tl:

  Observation time, `NA` or infinite for none.

- kw:

  Largest shift of the kernels.

- skip:

  Column of each row to leave out, `0` for none. The root's record has
  no kernel in the messages below it.

- cols:

  Optionally a matrix with the columns to use for each row, `0` for
  none. Otherwise every column but `skip`.

- upper:

  Matrix of the last day of each date, as `dates`.

## Value

A character vector, one key per row.
