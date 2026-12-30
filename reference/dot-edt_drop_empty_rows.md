# Drop the rows that hold no individuals

These are the days of the root window (see
[`.edt_window_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_window_rows.md))
and, when a parameter uses a covariate derived from the pathway, each
individual's rows for its other pathways (see
[`.edt_pathway_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_rows.md)).
They are dropped where each row is taken as an individual.

## Usage

``` r
.edt_drop_empty_rows(data)
```

## Arguments

- data:

  An `epidist_tree_model`.

## Value

`data` without rows whose weight `n` is zero.
