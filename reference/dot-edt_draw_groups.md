# Draw group effects from their standard deviations and correlations

`brms` can draw them for new levels, but afresh for each prediction, so
a person's delays and the true values would not share them. A known
covariance of the levels is applied where the Stan code of `brms` does.
That is before the standard deviations of `by`, unless the effects of a
level are correlated.

## Usage

``` r
.edt_draw_groups(ranef, values, variables, known = NULL)
```

## Arguments

- ranef:

  The table of group effects of a `brmsfit`.

- values:

  True values, by name. Those of the group effects and basis
  coefficients it has are kept.

- variables:

  Names of the group effects.

- known:

  A list with the Cholesky factor of each known covariance, named
  `Lcov_` and the `id` of its effects, such as the Stan data.

## Value

A named vector of `variables`.
