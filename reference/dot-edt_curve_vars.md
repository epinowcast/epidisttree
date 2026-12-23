# Variables the root curve's formula reads other than the day

Variables the root curve's formula reads other than the day

## Usage

``` r
.edt_curve_vars(formula, data)
```

## Arguments

- formula:

  The model formula.

- data:

  The rows the variables are looked up in.

## Value

The names of the columns of `data` that the `lroot` formula, or that of
a parameter it uses, reads, other than `root_day`.
