# Dimensions of the variables in the Stan code of an unsampled fit

Reads the declarations of the parameters and of what is computed from
them, with sizes from the Stan data.

## Usage

``` r
.edt_stan_dims(object)
```

## Arguments

- object:

  An unsampled fit.

## Value

A list named by variable of its dimensions, empty for a scalar.
