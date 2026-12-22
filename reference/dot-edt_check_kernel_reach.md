# Stop when a kernel-only error family cannot explain some individuals

A Laplace or normal kernel gives no probability to a wrong date beyond
its reach (see
[`.edt_error_reach()`](https://epidisttree.epinowcast.org/reference/dot-edt_error_reach.md)).
Without a uniform component, an individual whose recorded dates need
such a wrong date has a likelihood of zero for every parameter value, so
sampling cannot start. A root that would fall outside the root window
needs one too. This stops before fitting, naming how many individuals,
their first recorded dates and the remedies.

## Usage

``` r
.edt_check_kernel_reach(data, reach)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

- reach:

  The kernel's reach in days, from the prior the fit uses.

## Value

`NULL`, invisibly. It errors when some individuals cannot be explained.
