# Upward pass of the `epidisttree` likelihood for one individual

An R version of the Stan likelihood on a daily grid that spans the whole
root window, vectorised over draws. Every node, leaves included, is
convolved on the grid, which makes it an independent check of the closed
forms used in Stan. The beliefs it returns are used to sample the true
dates.

## Usage

``` r
.edt_upward(rw)
```

## Arguments

- rw:

  A row, from
  [`.edt_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_row.md).

## Value

A list with the log-likelihood per draw, the log normalising constant it
was divided by (see
[`.edt_cond_lnorm()`](https://epidisttree.epinowcast.org/reference/dot-edt_cond_lnorm.md)),
the grid, the beliefs and `p_error`. That holds, for each recorded
event, a draw by day matrix over the days of its record, with the
probability that the record is wrong when the true date is that day.
