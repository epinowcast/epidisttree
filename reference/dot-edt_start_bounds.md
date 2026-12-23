# Bounds on the starting values of the delay intercepts

The bounds of the prior, and those of the parameter itself when its link
does not keep it within them.

## Usage

``` r
.edt_start_bounds(dpars, prior, family)
```

## Arguments

- dpars:

  Parameter names, `""` for the `mu` of the first delay.

- prior:

  The row of the prior for each of `dpars`.

- family:

  The model's family.

## Value

A list with `lb` and `ub`, `NA` for a bound that R cannot evaluate.
