# Parameters with an intercept

Parameters with an intercept

## Usage

``` r
.edt_with_intercept(data, family, formula, data2 = NULL)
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

A list with the names `dpars` of the distributional parameters, with
`""` for the `mu` of the first delay, and `nlpars` of the non-linear
ones.
