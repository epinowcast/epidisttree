# Whether the package fixes the root curve's intercept at zero

Whether the package fixes the root curve's intercept at zero

## Usage

``` r
.edt_fixed_level(prior)
```

## Arguments

- prior:

  The prior of a fit.

## Value

`TRUE` with the prior of
[`.edt_curve_priors()`](https://epidisttree.epinowcast.org/reference/dot-edt_curve_priors.md),
and `FALSE` when the user gives one, whatever its value, or there is no
root curve.
