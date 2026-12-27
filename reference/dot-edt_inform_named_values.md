# Say which covariate values are taken from the name of a pathway

No row gives these values, so the user is told what they are (see
[`.edt_value_from_name()`](https://epidisttree.epinowcast.org/reference/dot-edt_value_from_name.md)).

## Usage

``` r
.edt_inform_named_values(data, args)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

- args:

  The `...` of the method. Nothing is said when it has no `prior`, as
  the prior of the fit is then not known.

## Value

`NULL`, called for its message, which has the class
`epidisttree_named_value`.
