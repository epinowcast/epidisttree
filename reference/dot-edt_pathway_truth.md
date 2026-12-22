# True values for the pathways of one panel's delay

Delays between the same events share a label, so their true values are
told apart by `delay_pathways`. A label that is one delay in both the
draws and the true values needs no match on the pathways, which can then
differ between the simulation and the fit.

## Usage

``` r
.edt_pathway_truth(true_values, d, draws)
```

## Arguments

- true_values:

  `NULL` or a data frame, as in
  [`.edt_delay_truth()`](https://epidisttree.epinowcast.org/reference/dot-edt_delay_truth.md).

- d:

  Draws of the panel's delay.

- draws:

  Draws of every delay.

## Value

The rows of `true_values` that the panel can use.
