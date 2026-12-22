# Rows of the data of a fit as model data

The rows without individuals are dropped, as the transform adds them.

## Usage

``` r
.edt_fit_rows(data, family, formula)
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

An `epidist_tree_model` with the settings of the fit.
