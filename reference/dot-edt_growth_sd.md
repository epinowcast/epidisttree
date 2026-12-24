# Standard deviation of each root curve coefficient's growth prior

A coefficient adds itself times its column to the log curve, so its
growth per day is itself times the column's change in a day. Each column
is scaled by its largest change, so all count the same. One number then
scales them together, so that the standard deviation of the curve's
growth on its steepest day is `lroot_growth` of
[`.edt_priors()`](https://epidisttree.epinowcast.org/reference/dot-edt_priors.md),
however many columns there are. With a curve per group it is that of the
steepest curve.

## Usage

``` r
.edt_growth_sd(data, formula)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

- formula:

  The model formula.

## Value

The standard deviation of the prior of each coefficient, named by
coefficient. A column that does not follow the day only needs it if it
followed the day in the data of a fit being updated. The attribute
`follows` says which do.
