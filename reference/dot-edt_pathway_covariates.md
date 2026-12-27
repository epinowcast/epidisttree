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
  known = !.edt_is_open(data$edt_paths)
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

The derived covariates, with two attributes. `values` is a list with
each derived covariate's value for each pathway, named by pathway.
`named` holds those of them taken from the pathway's name (see
[`.edt_value_from_name()`](https://epidisttree.epinowcast.org/reference/dot-edt_value_from_name.md)),
for the covariates with any.
