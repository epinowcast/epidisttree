# Default rows to evaluate a fit at

One row per stratum, from
[`epidist::epidist_strata()`](https://epidist.epinowcast.org/reference/epidist_strata.html).
A fit whose parameters use covariates derived from the pathway (see
[`.edt_fit_pathway_covariates()`](https://epidisttree.epinowcast.org/reference/dot-edt_fit_pathway_covariates.md))
also holds a row for each pathway of each individual, with a count of 0
for the pathways the individual does not follow. Those rows keep the
individual's other covariates, so they can combine a covariate of one
pathway with one of another, such as `outcome = "dead"` with
`place = "hospitalised"` for survivors. The strata are then those of the
rows with individuals, which hold combinations that occur.

## Usage

``` r
.edt_default_newdata(object, vars = NULL)
```

## Arguments

- object:

  A fit, or a list with its `data` and `formula`.

- vars:

  Variables to stratify by, or `NULL` for those of the model's formulas.

## Value

A data frame with the strata variables first.
