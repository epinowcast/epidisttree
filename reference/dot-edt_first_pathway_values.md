# Give rows their first possible pathway's value of each covariate

Only rows with several possible pathways, or with no value, change.

## Usage

``` r
.edt_first_pathway_values(data, derived)
```

## Arguments

- data:

  An `epidist_tree_model`.

- derived:

  The covariates derived from the pathway, from
  [`.edt_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_covariates.md).
  Those not in `data` are left out.

## Value

`data` with these values.
