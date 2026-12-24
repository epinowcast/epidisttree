# Name of a growth prior's standard deviation in the Stan data

A Stan name can only have letters, digits and `_`, so any other
character becomes its Unicode code point between `_u` and `_`. An
underscore is kept unless it could be read as part of a code or ends the
name, so two terms never share a name, and the name of a term depends on
that term alone.

## Usage

``` r
.edt_growth_name(coef)
```

## Arguments

- coef:

  Names of coefficients of `lroot`.

## Value

A Stan name for each.
