# Long projected draws of one row's reports

Long projected draws of one row's reports

## Usage

``` r
.edt_row_projection(s, index, obs_date, date_min)
```

## Arguments

- s:

  One row's samples, as passed to `fun` by
  [`.edt_date_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_date_rows.md).

- index:

  The `index` of
  [`.edt_prepare()`](https://epidisttree.epinowcast.org/reference/dot-edt_prepare.md)
  for the draws.

- obs_date:

  The date to project to.

- date_min:

  The first day a wrong date can fall on.

## Value

A data frame as returned by
[`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md).
