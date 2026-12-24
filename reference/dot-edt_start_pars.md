# Parameters that give each delay parameter its starts

Parameters that give each delay parameter its starts

## Usage

``` r
.edt_start_pars(dpars, formula)
```

## Arguments

- dpars:

  Names of the delay parameters, `""` for the `mu` of the first delay.

- formula:

  The model's formula.

## Value

A list with a `dpar` and an `nlpar` for each parameter, one of them
`""`. A delay parameter with a non-linear formula is replaced by the
parameters in it, and in the formulas of those.
