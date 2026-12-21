# Stop when a formula covariate is missing

`brms` drops rows with a missing covariate without a message. A fit that
leaves out rows leaves out the people the model is meant to describe,
and biases it.

## Usage

``` r
.edt_check_covariates(data, covs)
```

## Arguments

- data:

  An `epidist_tree_model`, after
  [`.edt_fill_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_fill_pathway_covariates.md).

- covs:

  The formula covariates that are columns of `data`.

## Value

`NULL`, invisibly, or an error naming each covariate and the number of
rows it is missing for.
