# Set the sampler's metric when the user has not

The metric is `"dense_e"` when the model has at most
`.edt_dense_max_pars` sampled parameters, and the diagonal one of `brms`
otherwise, with a message. The latent time model sets its own metric
before this is called.

## Usage

``` r
.edt_default_metric(
  data,
  args,
  family,
  formula,
  model = .edt_brms_model(data, family, formula, args$data2)
)
```

## Arguments

- data:

  The transformed data, the output of
  [`epidist_transform_data_model()`](https://epidist.epinowcast.org/reference/epidist_transform_data_model.html).

- args:

  A named list of the arguments given to
  [`epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  in `...`, which are passed on to `fn`.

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

`args`, with `metric`, or `control$metric` for the `rstan` backend, set
when the user gave none and the model is small enough.
