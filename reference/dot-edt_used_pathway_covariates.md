# Covariates derived from the pathway that the parameters use

Only parameters other than the pathway probabilities count, as the
pathway probabilities are those of a row before its pathway is known.
Without a pathway probability to estimate, each individual has one row
and its covariates are those of that row, so none is derived.

## Usage

``` r
.edt_used_pathway_covariates(
  data,
  formula,
  pathways = attr(data, "structure")$pathways,
  ...
)
```

## Arguments

- data:

  An `epidist_tree_model`.

- formula:

  The model formula, with the parameters the model fixes.

- pathways:

  The pathway names.

- ...:

  `pathways` and `known`, passed to
  [`.edt_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_covariates.md).

## Value

As
[`.edt_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_covariates.md),
or an empty vector when no parameter mixes over pathways.
