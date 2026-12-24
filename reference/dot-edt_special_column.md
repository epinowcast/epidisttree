# What the coefficient of a special term is multiplied by on each row

The Stan data do not have the terms of functions such as
[`brms::mo()`](https://paulbuerkner.com/brms/reference/mo.html) as
columns. This is how much the linear predictor changes when 1 is added
to the coefficient, with the other parameters at the first draw. `brms`
draws the values of
[`brms::me()`](https://paulbuerkner.com/brms/reference/me.html) in each
call when the fit did not keep them, so both predictors use one seed.

## Usage

``` r
.edt_special_column(x, coef, dpar, nlpar)
```

## Arguments

- x:

  A fit.

- coef:

  The name of the coefficient in the prior of the fit.

- dpar, nlpar:

  The parameter it is of, with `""` for the main one.

## Value

A vector with a value for each row, or `NULL` when it cannot be worked
out.
