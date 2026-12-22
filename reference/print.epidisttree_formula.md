# Print the formula of an `epidisttree` model without what the package adds

Print the formula of an `epidisttree` model without what the package
adds

## Usage

``` r
# S3 method for class 'epidisttree_formula'
print(x, ...)
```

## Arguments

- x:

  The formula of a fit, with the names of the parameters fixed by
  [`.edt_fix_dpars()`](https://epidisttree.epinowcast.org/reference/dot-edt_fix_dpars.md)
  in its `edt_defaults` attribute.

- ...:

  Passed to the [`print()`](https://rdrr.io/r/base/print.html) method of
  `brmsformula` objects.

## Value

`x`, invisibly.
