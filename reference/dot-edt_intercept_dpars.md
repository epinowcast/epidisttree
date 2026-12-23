# Distributional parameters with an intercept

Distributional parameters with an intercept

## Usage

``` r
.edt_intercept_dpars(data, family, formula)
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

## Value

Their names, `""` for the `mu` of the first delay.
