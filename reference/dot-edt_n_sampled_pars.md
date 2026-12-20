# Count the parameters the sampler draws

Counts the parameters of the `brms` model from its Stan data: the
population-level coefficients and intercepts of every parameter, the
coefficients of smooth terms and their standard deviations, and the
coefficients, standard deviations and correlations of random effects.

## Usage

``` r
.edt_n_sampled_pars(data, family, formula)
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

The number of parameters, or `NA` if it could not be counted.
