# Standard deviation and mean of each root curve coefficient's growth prior

A coefficient adds itself times its column to the log curve, so its
growth per day is itself times the column's change in a day. Each column
is scaled by its largest change, so all count the same, and the prior is
made the same forwards and backwards in time (see
[`.edt_growth_root()`](https://epidisttree.epinowcast.org/reference/dot-edt_growth_root.md)).
One number then scales them together, so that the standard deviation of
the curve's growth on its steepest day is `lroot_growth` of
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

The standard deviation of the prior of each coefficient given those
before it, named by coefficient. A column that does not follow the day
only needs it if it followed the day in the data of a fit being updated.
The attribute `follows` says which do. The mean of each is a weighted
sum of the vector of coefficients it is in. The attribute `on` is a list
of the weights, and `vector` and `size` are the vector and its length in
Stan.
