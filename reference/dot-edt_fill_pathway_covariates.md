# Fill in the pathway covariates of rows with several possible pathways

A covariate derived from the pathway (see
[`.edt_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_covariates.md))
is unknown for a row with more than one possible pathway. The row takes
the value of its first possible pathway, which is the pathway of its own
row in
[`.edt_pathway_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_rows.md).
A row with one possible pathway and no recorded value takes that
pathway's value.

## Usage

``` r
.edt_fill_pathway_covariates(data, covs)
```

## Arguments

- data:

  An `epidist_tree_model`.

- covs:

  The covariates the model uses.

## Value

`data` with the derived covariates of these rows filled in.
