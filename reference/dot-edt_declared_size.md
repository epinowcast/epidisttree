# Number of unconstrained values in a declared Stan parameter

A simplex has one fewer than its length, as it sums to one, and a
correlation matrix has one for each pair.

## Usage

``` r
.edt_declared_size(declaration, sdata)
```

## Arguments

- declaration:

  An element of
  [`.edt_parameter_declarations()`](https://epidisttree.epinowcast.org/reference/dot-edt_parameter_declarations.md).

- sdata:

  The Stan data, which hold the sizes.

## Value

A number, or an error for a type that is not known.
