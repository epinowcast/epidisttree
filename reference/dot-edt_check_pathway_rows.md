# Stop when an individual lacks a row for one of the pathways

A fit with a covariate that follows the pathway needs each individual's
covariates under every pathway.

## Usage

``` r
.edt_check_pathway_rows(prep, data)
```

## Arguments

- prep:

  A `brmsprep` object.

- data:

  Output of
  [`.edt_prep_data()`](https://epidisttree.epinowcast.org/reference/dot-edt_prep_data.md).

## Value

`NULL`, invisibly, or an error.
