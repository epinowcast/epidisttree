# Stan code of a family in terms of the model's parameters

Stan code of a family in terms of the model's parameters

## Usage

``` r
.edt_with_refs(code, fam, refs)
```

## Arguments

- code:

  Stan code that uses the family's own parameter names.

- fam:

  The delay's family.

- refs:

  The Stan reference of each parameter, from
  [`.edt_dpar_ref()`](https://epidisttree.epinowcast.org/reference/dot-edt_dpar_ref.md).

## Value

`code` with each parameter name replaced by its reference.
