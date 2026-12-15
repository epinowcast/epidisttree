# Summarise one row's true dates

Summarise one row's true dates

## Usage

``` r
.edt_row_summary(s)
```

## Arguments

- s:

  One row's samples, as passed to `fun` by
  [`.edt_date_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_date_rows.md).

## Value

A data frame as returned by
[`.edt_summarise_draws()`](https://epidisttree.epinowcast.org/reference/dot-edt_summarise_draws.md),
without `status`.
