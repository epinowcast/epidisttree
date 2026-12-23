# Names of the variables an unsampled fit would have

[`brms::rename_pars()`](https://paulbuerkner.com/brms/reference/rename_pars.html)
gives the variables of the Stan code the names they have in a fit, so
these follow `brms` for every term.

## Usage

``` r
.edt_fit_variables(object)
```

## Arguments

- object:

  An unsampled fit.

## Value

The names, without the parameters of the model fixed at zero.
