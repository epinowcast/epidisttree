# Parameters an `epidisttree` model fixes

Parameters an `epidisttree` model fixes

## Usage

``` r
.edt_fixed(data)
```

## Arguments

- data:

  An `epidist_tree_model`. Its `edt_fixed` attribute, set by
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html)
  from the formula, holds the parameters fixed and their values. Without
  it, the defaults of
  [`.edt_fixed_dpars()`](https://epidisttree.epinowcast.org/reference/dot-edt_fixed_dpars.md)
  are used, as for a formula that frees none.

## Value

A named list of fixed values.
