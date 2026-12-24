# Set the reach of the error kernels from the prior of the fit

[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
passes the prior the fit will use, so the reach, which sizes Stan
arrays, follows it. The store of the formula's family keeps both, and
the parameters the model fixes, for a refit. It also keeps the row of
each person for
[epidisttree-loo](https://epidisttree.epinowcast.org/reference/epidisttree-loo.md).

## Usage

``` r
.edt_set_reach(data, formula, prior = NULL)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

- formula:

  The model formula.

- prior:

  A `brmsprior`, or `NULL` to keep the reach `data` has.

## Value

`data` with the attribute `error_reach`. It errors when some individuals
cannot be explained within it.
