# Prepare a line list for the latent time model

The model of
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
sums every event's time within its day out of the likelihood. This model
instead gives each recorded event a time within its day as a parameter,
and sums out the unrecorded events and the dates that are wrong. It
takes the same arguments as
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
other than the root prior, which is flat or exponential growth.

## Usage

``` r
as_epidist_tree_latent_model(
  data,
  delays,
  primary = c("uniform", "expgrowth", "curve"),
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

  The root prior, `"uniform"`, `"expgrowth"` or `"curve"` with a fixed
  `root_curve`.

- quad_nodes:

  Gauss-Legendre nodes a day for the events summed out that have
  children, 2 or more.

- ...:

  Arguments passed to the method for `data`.

## Value

An `epidist_tree_latent_model`, which is an `epidist_tree_model`.

## See also

Other epidisttree_model:
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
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
