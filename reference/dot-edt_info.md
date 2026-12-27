# The settings of an `epidisttree` model

The settings are the attributes named in
[`.edt_attrs()`](https://epidisttree.epinowcast.org/reference/dot-edt_attrs.md).
Data keep them as attributes. The family keeps them in `epidisttree`, as
do a fit and a `brmsprep` through their family.

## Usage

``` r
.edt_info(x, fit = NULL)
```

## Arguments

- x:

  An `epidist_tree_model`, or anything
  [`.edt_family_info()`](https://epidisttree.epinowcast.org/reference/dot-edt_family_info.md)
  takes.

- fit:

  `NULL`, or anything
  [`.edt_family_info()`](https://epidisttree.epinowcast.org/reference/dot-edt_family_info.md)
  takes. Its delays, which carry the fitted families, replace those of
  `x`.

## Value

A named list.
