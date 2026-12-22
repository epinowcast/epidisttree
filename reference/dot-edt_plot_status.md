# How each date is drawn

How each date is drawn

## Usage

``` r
.edt_plot_status(dates, threshold)
```

## Arguments

- dates:

  Output of
  [`epidisttree_summarise_dates()`](https://epidisttree.epinowcast.org/reference/epidisttree_summarise_dates.md).

- threshold:

  The probability of error at or above which a recorded date is drawn as
  a likely error.

## Value

A character vector: `"Recorded"`, `"Likely error"`, `"Imputed"` or
`"Not yet happened"`.
