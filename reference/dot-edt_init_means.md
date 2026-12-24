# Prior means of the intercepts that start a `epidisttree` fit

The intercepts of `perror` and `pmiss` and of their per-event offsets,
named as in the Stan code, for those the model estimates.

## Usage

``` r
.edt_init_means(data, family, formula, data2 = NULL)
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

## Value

A named numeric vector.
