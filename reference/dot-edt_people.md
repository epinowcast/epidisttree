# The row that each person is counted on

The row that each person is counted on

## Usage

``` r
.edt_people(data, rows, by_cols = NULL)
```

## Arguments

- data:

  The model data that were transformed, one row for each person or for
  `n` identical people.

- rows:

  The transformed rows.

- by_cols:

  The columns that people in one row share.

## Value

A list with `row`, the position of each person's row among the `rows`
with people, and `hash`, a hash of everyone's recorded dates.
