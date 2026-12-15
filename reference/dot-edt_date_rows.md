# Sample the true dates of every row and apply a function to each

[`.edt_date_summary()`](https://epidisttree.epinowcast.org/reference/dot-edt_date_summary.md)
summarises each row as it goes rather than building the long draws of
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md).

## Usage

``` r
.edt_date_rows(prep, data, fun)
```

## Arguments

- prep:

  A `brmsprep` object for the rows of `data`.

- data:

  An `epidist_tree_model`.

- fun:

  A function of one row's samples, a list with `row`, `id`, `pathway`
  (the pathway of each draw), `events`, `recorded` (dates), `tobs` (the
  row's observation time as days since 1970-01-01), `true` (a draws by
  events matrix of true dates as days since 1970-01-01, `NA` for an
  event the draw's pathway does not have) and `error` (a draws by events
  logical matrix, `NA` for unrecorded events). It returns a data frame.
  A row with more than one possible pathway samples a pathway for each
  draw from its posterior, and its events are those of every possible
  pathway.

## Value

The row-bound output of `fun`.
