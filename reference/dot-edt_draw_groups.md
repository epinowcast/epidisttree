# Draw group effects from their standard deviations and correlations

`brms` can draw them for new levels, but afresh for each prediction, so
a person's delays and the true values would not share them.

## Usage

``` r
.edt_draw_groups(ranef, values, variables)
```

## Arguments

- ranef:

  The table of group effects of a `brmsfit`.

- values:

  True values, by name. Those of the group effects and basis
  coefficients it has are kept.

- variables:

  Names of the group effects.

## Value

A named vector of `variables`.
