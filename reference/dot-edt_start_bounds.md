# Bounds on the starting values of a delay parameter

The bounds of the prior, and those of the parameter itself when its link
does not keep it within them.

## Usage

``` r
.edt_start_bounds(rows, dpar, family)
```

## Arguments

- rows:

  The `prior`, `lb` and `ub` of each value.

- dpar:

  The parameter they belong to, `""` for the `mu` of the first delay.
  `NULL` for a non-linear parameter.

- family:

  The model's family.

## Value

A list with `lb` and `ub`, `NA` for a bound that R cannot evaluate.
