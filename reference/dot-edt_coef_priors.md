# Prior and bounds of each coefficient

Prior and bounds of each coefficient

## Usage

``` r
.edt_coef_priors(rows, coefs)
```

## Arguments

- rows:

  The rows of the prior for the coefficients of a parameter.

- coefs:

  Names of the coefficients, in the order of the Stan code.

## Value

A data frame with `prior`, `lb` and `ub` for each of `coefs`.
