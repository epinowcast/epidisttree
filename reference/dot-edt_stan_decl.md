# The Stan declaration and data of one variable

Integers are `int`, arrays of integers and numbers have their dimensions
as data named `<name>_d1`, and a number matrix is a `matrix`.

## Usage

``` r
.edt_stan_decl(name, x)
```

## Arguments

- name:

  The Stan name.

- x:

  The value, as in the data `brms` gives the likelihood.

## Value

A list with `decl`, the declarations, and `data`.
