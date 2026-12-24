# Parameters with an intercept

Parameters with an intercept

## Usage

``` r
.edt_with_intercept(prior)
```

## Arguments

- prior:

  The default priors of the model, from `brms`.

## Value

A list with the names `dpars` of the distributional parameters, with
`""` for the `mu` of the first delay, and `nlpars` of the non-linear
ones.
