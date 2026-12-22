# Sample the true dates of every row and apply a function to each

Sample the true dates of every row and apply a function to each

## Usage

``` r
.edt_date_rows(prep, data, fun, strata = NULL)
```

## Arguments

- prep:

  A `brmsprep` object for the rows of `data`.

- data:

  An `epidist_tree_model`.

- fun:

  A function of one row's samples, a list with `row`, `id`, `pathway`
  (the pathway of each draw), `events`, `recorded` (dates), `tobs` (the
  row's observation time as days since 1970-01-01), `tcens` (the last
  day the row's events could be recorded, on the same scale, which is
  `tobs` without a last contact date), `true` (a draws by events matrix
  of true dates as days since 1970-01-01, `NA` for an event the draw's
  pathway does not have) and `error` (a draws by events logical matrix,
  `NA` for unrecorded events), `pars` (the parameters of each possible
  pathway), `pick` (each draw's position in the possible pathways), `ev`
  (the indices of the events) and `n_events` (the number of events in
  the structure). It returns a data frame. A row with more than one
  possible pathway samples a pathway for each draw from its posterior,
  and its events are those of every possible pathway.

- strata:

  `NULL` or the strata columns of `data`, put first.

## Value

The row-bound output of `fun`.
