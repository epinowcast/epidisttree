# Prior means of the intercepts that start an `epidisttree` fit

The intercepts of `perror` and `pmiss` and of their per-event offsets,
named as in the Stan code, for those the model estimates.

## Usage

``` r
.edt_init_means(
  data,
  family,
  formula,
  model = .edt_brms_model(data, family, formula)
)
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

- model:

  Output of
  [`.edt_brms_model()`](https://epidisttree.epinowcast.org/reference/dot-edt_brms_model.md).

## Value

A named numeric vector.
