# Distributional parameters of an `epidisttree` model

Distributional parameters of an `epidisttree` model

## Usage

``` r
.edt_dpar_spec(data)
```

## Arguments

- data:

  An `epidist_tree_model`.

## Value

A list with `dpars`, `links`, `lb`, `ub`, `delay` (the parameter names
of each delay) and `offsets` (the per-event offsets of `perror` and
`pmiss`, from
[`.edt_offset_dpars()`](https://epidisttree.epinowcast.org/reference/dot-edt_offset_dpars.md)).
