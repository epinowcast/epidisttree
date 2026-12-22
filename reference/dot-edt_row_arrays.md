# The Stan arrays that depend on the rows of the data

[`.edt_prep_arrays()`](https://epidisttree.epinowcast.org/reference/dot-edt_prep_arrays.md)
builds them again for the rows predictions are made for, as `brms` keeps
those of the fitted rows.

## Usage

``` r
.edt_row_arrays(data, seq_pairs)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data_model()`](https://epidist.epinowcast.org/reference/epidist_transform_data_model.html).

- seq_pairs:

  Output of
  [`.edt_pairs()`](https://epidisttree.epinowcast.org/reference/dot-edt_pairs.md).

## Value

A named list of integer arrays.
