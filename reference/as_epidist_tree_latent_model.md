# Prepare a line list for the latent time model

The model of
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
sums every event's time within its day out of the likelihood. This model
instead gives each recorded event a time within its day as a parameter,
and sums out the unrecorded events and the dates that are wrong. It
takes the same arguments as
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

## Usage

``` r
as_epidist_tree_latent_model(
  data,
  delays,
  primary = c("curve", "uniform", "expgrowth"),
  quad_nodes = 5L,
  ...
)
```

## Arguments

- data:

  A data frame with one row per individual.

- delays:

  A
  [`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md)
  object.

- primary:

  The root prior, `"curve"` (the default), `"uniform"` or `"expgrowth"`,
  as in
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

- quad_nodes:

  Gauss-Legendre nodes a day for the events summed out that have
  children, 2 or more.

- ...:

  Arguments passed to the method for `data`.

## Value

An `epidist_tree_latent_model`, which is an `epidist_tree_model`.

## Details

[`brms::log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html)
and [`loo::loo()`](https://mc-stan.org/loo/reference/loo.html) of a fit
use the 5-node marginal likelihood of the rows, whatever `quad_nodes`
is. `posterior_predict()` and `posterior_epred()` are not yet supported.

## See also

Other epidisttree_model:
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
[`as_epidist_tree_sampled_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_sampled_model.md),
[`assert_epidist.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/assert_epidist.epidist_tree_model.md),
[`epidist_family_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_family_model.epidist_tree_model.md),
[`epidist_fit_args.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_fit_args.epidist_tree_model.md),
[`epidist_formula_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_formula_model.epidist_tree_model.md),
[`epidist_model_prior.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_model_prior.epidist_tree_model.md),
[`epidist_newdata.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_newdata.epidist_tree_model.md),
[`epidist_stancode.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_stancode.epidist_tree_model.md),
[`epidist_transform_data_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_transform_data_model.epidist_tree_model.md),
[`epidisttree-model`](https://epidisttree.epinowcast.org/reference/epidisttree-model.md),
[`is_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_model.md),
[`new_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_model.md)
