# Parameters of a fit that the model fixed, not the user

[`update()`](https://rdrr.io/r/stats/update.html) with a formula drops
the `edt_defaults` attribute of
[`.edt_fix_dpars()`](https://epidisttree.epinowcast.org/reference/dot-edt_fix_dpars.md),
so they are then read from the family's store.

## Usage

``` r
.edt_default_dpars(object)
```

## Arguments

- object:

  A fit, or a list with its `formula` and `family`.

## Value

The names of the parameters, or `NULL`.
