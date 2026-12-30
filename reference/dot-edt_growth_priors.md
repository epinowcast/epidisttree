# Priors on how fast each term of the root curve grows

The terms that follow the day share a normal prior on the growth per day
of the log curve, on the day where that is most uncertain. Without a
prior the posterior is improper when every root can be on the first day
of the window, or on the last, as the likelihood then does not fall to
zero as growth gets steeper.

## Usage

``` r
.edt_growth_priors(data, formula)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

- formula:

  The model formula.

## Value

A list of `brmsprior` objects, empty when `data` have no rows for the
days of the window.

## Details

The columns of a smooth, of
[`poly()`](https://rdrr.io/r/stats/poly.html) and of `root_day` itself
have different scales, so each prior reads its numbers from the Stan
data by the name of the term (see
[`.edt_growth_sd()`](https://epidisttree.epinowcast.org/reference/dot-edt_growth_sd.md)).
[`update()`](https://rdrr.io/r/stats/update.html) rebuilds those data,
so the prior stays right when the columns change. The coefficients of a
smooth are correlated, so the mean of each depends on those before it.

A term that does not follow the day only moves the level of a curve,
which normalising removes. It is fixed at zero, as the intercept is,
since it has no effect on the likelihood.

Terms `brms` does not build as columns, such as `mo()` and non-linear
formulas, get no prior here, nor do the columns of `decomp = "QR"`,
whose coefficients are not those of the terms.
