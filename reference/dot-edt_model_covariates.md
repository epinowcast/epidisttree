# Model data with the settings of a fit, and its covariates

The delay families are resolved with the family, and the prior and Stan
code read them from the data, so they are copied to it. The Stan code
takes a fixed parameter as one value, so the data also hold those.

## Usage

``` r
.edt_model_covariates(data, family, formula)
```

## Arguments

- data:

  An `epidist_tree_model`.

- family:

  The model's family.

- formula:

  The model formula.

## Value

A list with the `data`, the covariates `covs` the formula uses, checked
and filled in where the pathway gives them, and those `derived` from the
pathway, from
[`.edt_used_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_used_pathway_covariates.md).
The attribute `edt_named_values` of `data` holds the values taken from
the name of a pathway, for
[`.edt_inform_named_values()`](https://epidisttree.epinowcast.org/reference/dot-edt_inform_named_values.md).
