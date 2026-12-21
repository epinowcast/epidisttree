# Draw wrong dates for newly reported events

Draw wrong dates for newly reported events

## Usage

``` r
.edt_project_wrong(s, draw, true, first, last)
```

## Arguments

- s:

  One row's samples, as passed to `fun` by
  [`.edt_date_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_date_rows.md).

- draw:

  The draw of each wrong date.

- true:

  The true dates, as days since 1970-01-01.

- first, last:

  First and last day a wrong date can take.

## Value

Wrong dates, as days since 1970-01-01.
