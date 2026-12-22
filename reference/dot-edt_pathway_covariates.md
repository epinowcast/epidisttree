# Covariates derived from the pathway

A covariate is derived from the pathway when it is the pathway column,
or when it is constant within each pathway among rows with one possible
pathway where it is recorded, and differs between pathways. A row with
one possible pathway whose value is unknown is then taken to have its
pathway's value (see
[`.edt_fill_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_fill_pathway_covariates.md)).

## Usage

``` r
.edt_pathway_covariates(
  data,
  vars,
  pathways = attr(data, "structure")$pathways,
  known = bitwAnd(data$edt_paths, data$edt_paths - 1L) == 0L
)
```

## Arguments

- data:

  An `epidist_tree_model`.

- vars:

  Covariate names to check.

- pathways:

  The pathway names.

- known:

  Whether each row's covariates are those of its `edt_pathway`.

## Value

The derived covariates, with attribute `values`, a list with each
derived covariate's value for each pathway, named by pathway.
