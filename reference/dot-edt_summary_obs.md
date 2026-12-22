# Observation date of each row of draws of the true dates

Observation date of each row of draws of the true dates

## Usage

``` r
.edt_summary_obs(draws, obs_date)
```

## Arguments

- draws:

  Output of
  [`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md).

- obs_date:

  The date the line list was extracted, or the name of a column of
  `draws` with a date for each person. `NULL`, the default, and `Inf`
  set no date, so an event in the future counts as happened.

## Value

Days since 1970-01-01, `Inf` for none, with one value or one for each
row of `draws`.
