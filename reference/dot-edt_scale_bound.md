# High quantile of a kernel scale's prior, on the log scale

The
[`.edt_reach_quantile()`](https://epidisttree.epinowcast.org/reference/dot-edt_reach_quantile.md)
quantile of the intercept prior of `dpar`. With predictors, each fixed
effect adds the same quantile of the size of its coefficient times its
largest centred value in `data`, as `brms` centres the predictors of the
intercept. With `center = FALSE`, the intercept is a coefficient at zero
of the predictors, so their largest values are not centred. A
coefficient with a flat prior, or a term that is not a fixed effect,
cannot be bounded this way, so it is left out with a warning, as is a
non-linear formula. A scale the formula fixes, such as
`errorscale = 10`, is that value.

## Usage

``` r
.edt_scale_bound(dpar, prior = NULL, data = NULL, formula = NULL)
```

## Arguments

- dpar:

  `errorscale` or `errorsd`.

- prior:

  A `brmsprior` of the fit, or `NULL` for the default priors.

- data, formula:

  The transformed data and the formula, used to bound a scale that has
  predictors. `NULL` without a prior.

## Value

The bound on the log scale.
