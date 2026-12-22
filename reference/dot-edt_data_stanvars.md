# The Stan functions and integer data of a model

The Stan functions and integer data of a model

## Usage

``` r
.edt_data_stanvars(data, scalars, arrays)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data_model()`](https://epidist.epinowcast.org/reference/epidist_transform_data_model.html).

- scalars:

  A named list of integers.

- arrays:

  A named list. Each element is a list of an integer array and its Stan
  dimensions, in terms of `N`, the number of rows, and the names of
  `scalars`.

## Value

A `stanvars` object with the functions, then `scalars` and `arrays` in
their order.
