# Mark observation dates in a plot with a row for each individual

Mark observation dates in a plot with a row for each individual

## Usage

``` r
.edt_obs_marks(obs, y = NULL)
```

## Arguments

- obs:

  Observation dates as days since the epoch, `Inf` for none.

- y:

  The position of the individual of each date, or `NULL` for one date
  shared by everyone.

## Value

A layer, or `NULL` without a date.
