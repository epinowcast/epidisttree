# Set the reach of the error kernels from the prior of the fit

[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
passes the prior the fit will use, so the reach, which sizes Stan
arrays, follows it. The family's store keeps both, and the parameters
the model fixes, for a refit.

## Usage

``` r
.edt_set_reach(data, family, formula, prior = NULL)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

- family:

  The model's family.

- formula:

  The model formula.

- prior:

  A `brmsprior`, or `NULL` to keep the reach `data` has.

## Value

`data` with the attribute `error_reach`. It errors when some individuals
cannot be explained within it.
