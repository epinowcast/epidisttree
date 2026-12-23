# Warn about missingness that depends on a covariate open rows do not know

A missingness parameter (`pmiss`, `pmiss<event>`) that uses a covariate
derived from the pathway has a different value for each possible pathway
of an open row. The row's likelihood then mixes these over its pathways,
so the data inform only their weighted average, not each value, and the
pathway probabilities can rest on the priors when a pathway has no
outcome event.

## Usage

``` r
.edt_warn_unknown_missingness(data, formula, derived)
```

## Arguments

- data:

  An `epidist_tree_model`.

- formula:

  The model formula.

- derived:

  Output of
  [`.edt_used_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_used_pathway_covariates.md).

## Value

`NULL`, invisibly, after any warning.
