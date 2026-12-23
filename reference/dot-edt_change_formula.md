# The formula of a fit with the changes given to `update()`

The parameters the model fixes unless a formula names them are fixed
again for the new formula, as in a first fit.

## Usage

``` r
.edt_change_formula(formula, change, data, family, kept)
```

## Arguments

- formula:

  The model's formula, from
  [`epidist::epidist_formula()`](https://epidist.epinowcast.org/reference/epidist_formula.html).

- change:

  The formula given to
  [`update()`](https://rdrr.io/r/stats/update.html).

- data:

  The transformed data, the output of
  [`epidist_transform_data_model()`](https://epidist.epinowcast.org/reference/epidist_transform_data_model.html).

- family:

  The model's family, from
  [`epidist::epidist_family()`](https://epidist.epinowcast.org/reference/epidist_family.html).

- kept:

  Whether `data` are the rows of the fit, which have only the columns
  its formula uses.

## Value

A `brmsformula`.
