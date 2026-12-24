# Count the parameters the sampler draws

Read from the parameters that the `brms` model declares in Stan, with
their sizes from its Stan data, so every term of a formula counts. The
priors are those of `brms`, as a method for
[`epidist::epidist_fit_args()`](https://epidist.epinowcast.org/reference/epidist_fit_args.html)
is not given the prior.

## Usage

``` r
.edt_n_sampled_pars(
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

The number of parameters, or `NA` with a warning if they could not be
counted.
