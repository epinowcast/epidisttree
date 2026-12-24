# Prior medians of the delay parameters that start a `epidisttree` fit

From the prior the fit uses, which the formula's family keeps. The
intercept of each delay parameter starts at its median. A parameter
without an intercept starts each coefficient at the median of its prior,
and a non-linear one does so for the parameters of its formula. Stan
takes the coefficients of a parameter together, so they are left out
when one of them has no start (see
[`.edt_start_range()`](https://epidisttree.epinowcast.org/reference/dot-edt_start_range.md)).

## Usage

``` r
.edt_init_delays(data, family, formula, data2 = NULL, ...)
```

## Arguments

- data:

  The transformed data, the output of
  [`epidist_transform_data_model()`](https://epidist.epinowcast.org/reference/epidist_transform_data_model.html).

- family:

  The model's family, from
  [`epidist::epidist_family()`](https://epidist.epinowcast.org/reference/epidist_family.html).

- formula:

  The model's formula, from
  [`epidist::epidist_formula()`](https://epidist.epinowcast.org/reference/epidist_formula.html).

- data2:

  The `data2` given to
  [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html), or
  `NULL`.

- ...:

  Passed to
  [`brms::make_standata()`](https://paulbuerkner.com/brms/reference/standata.html),
  such as `drop_unused_levels`.

## Value

A list with an element for each start, named as in the Stan code. Each
has `median`, and `spread`, how far from it the first and last chains
start.
