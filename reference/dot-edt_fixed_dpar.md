# Whether a distributional parameter of a `brmsprep` is fixed

`brms` gives a parameter the formula fixes as a plain vector, with one
value for each draw. A parameter with a formula is a list or a matrix
with a column for each row.

## Usage

``` r
.edt_fixed_dpar(x)
```

## Arguments

- x:

  One element of `prep$dpars`.

## Value

`TRUE` or `FALSE`.
