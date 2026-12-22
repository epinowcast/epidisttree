# Sort aggregated rows into strata

Rows sharing covariates share every distributional parameter, so the
delay distributions are computed once per stratum. The normaliser and
the range of wrong dates also depend on the row's root window, and on
whether it is censored. Rows are sorted by stratum, so a threaded slice
touches few strata. Strata are ordered by each delay's pmf, fewest pmfs
first, so neighbouring strata share most of them and the lpmf rebuilds a
delay's pmf only when it changes.

## Usage

``` r
.edt_order_strata(agg, data, formula, covs, blocks = NULL)
```

## Arguments

- agg:

  Aggregated rows from
  [`.edt_aggregate()`](https://epidisttree.epinowcast.org/reference/dot-edt_aggregate.md).

- data:

  The `epidist_tree_model` behind them.

- formula:

  The model formula.

- covs:

  The covariates that split rows into strata.

## Value

`agg` sorted, with `edt_stratum` and the attributes `edt_srow`, the
first row of each stratum, and `edt_spmf`, the pmf of each delay in each
stratum.
