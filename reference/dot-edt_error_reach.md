# Largest shift of an error kernel

Where each kernel falls below 1% of its peak: `s log(100)` for a Laplace
kernel of scale `s` and `sd sqrt(2 log(100))` for a normal kernel,
rounded up, with the scale at a high quantile of its prior (see
[`.edt_scale_bound()`](https://epidisttree.epinowcast.org/reference/dot-edt_scale_bound.md)).
A mixture takes the largest. The reach is Stan data, set from the prior
the fit uses, so the Stan code does not depend on it. Without one it
uses the default priors. If the shift is longer than the days from
`date_min` to the observation time, it is cut to that length, with a
warning.

## Usage

``` r
.edt_error_reach(error, prior = NULL, data = NULL, formula = NULL)
```

## Arguments

- error:

  The error family, as in
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md).

- prior:

  A `brmsprior` of the fit, or `NULL` for the default priors.

- data, formula:

  The transformed data and the formula, used to bound a scale that has
  predictors. `NULL` without a prior.

## Value

The reach in days, `0` without a kernel.
