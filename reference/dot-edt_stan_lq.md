# The root curve as Stan code

The log root curves `edt_lq`, one column per curve, each normalised over
the root window, are computed once per log density evaluation and passed
to every slice of the likelihood, so they work with `reduce_sum`
threading. A fixed curve is data. A curve with a formula is the `lroot`
predictor on the rows that hold the days of the window, computed by the
code `brms` writes for it (see
[`.edt_lroot_code()`](https://epidisttree.epinowcast.org/reference/dot-edt_lroot_code.md)),
so the `lroot` formula can use `brms` terms. Its intercept is fixed at
zero, as normalising removes it.

## Usage

``` r
.edt_stan_lq(data, formula, family, data2 = NULL)
```

## Arguments

- data:

  An `epidist_tree_model` after
  [`epidist::epidist_transform_data()`](https://epidist.epinowcast.org/reference/epidist_transform_data.html).

- formula:

  The model formula.

- family:

  The model family.

- data2:

  The `data2` given to
  [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html), or
  `NULL`.

## Value

A `stanvars` object.
