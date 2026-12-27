# The `epidisttree` model as an `epidist` model type

`epidisttree` registers a model for line lists with several event dates
per individual as an
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
model type. True event dates are linked by delays on a tree. A recorded
date is wrong with probability `perror`, in which case its error family
sets where it falls (see
[`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md)).
Dates may be missing. Rather than sampling the true dates and error
indicators, the likelihood sums over them, so the model can be fitted by
`brms` with Hamiltonian Monte Carlo.

## Details

The distributional parameters are:

- the location and second parameter of each delay (see
  [`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md)).

- `perror` and `pmiss` (logit link).

- an offset to each for every event, `perror<event>` and `pmiss<event>`
  (identity link, on the logit scale).

- the parameters of the error family, `errorscale`, `errorsd` and the
  mixing weights `errortheta<family>` (see
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md)).

- `pgrowth` (identity link, with `primary = "expgrowth"`).

- `lroot`, the log root curve (with `primary = "curve"`).

Each takes a `brms` formula, for example
`brms::bf(mu ~ 1, muhospdeath ~ age, perror ~ site)`. The `perror` and
`pmiss` formulas apply to every event. An offset's formula adds terms
for its event alone, for example
`brms::bf(mu ~ 1, pmiss ~ site, pmisshosp ~ age)`. That age effect needs
a prior from you (see
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)).
An offset is fixed at `0` unless the formula names it.

Every delay is discretised to daily dates with the double censored
distributions of `primarycensored`, truncated at `max_delay`. With
`quad_nodes = 1`, the delays on either side of an unrecorded event each
have their own time within its day.

## See also

Other epidisttree_model:
[`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md),
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
[`assert_epidist.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/assert_epidist.epidist_tree_model.md),
[`epidist_family_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_family_model.epidist_tree_model.md),
[`epidist_fit_args.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_fit_args.epidist_tree_model.md),
[`epidist_formula_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_formula_model.epidist_tree_model.md),
[`epidist_model_prior.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_model_prior.epidist_tree_model.md),
[`epidist_newdata.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_newdata.epidist_tree_model.md),
[`epidist_stancode.epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/epidist_stancode.epidist_tree_model.md),
[`epidist_transform_data_model.epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/epidist_transform_data_model.epidist_tree_model.md),
[`epidisttree-kfold`](https://epidisttree.epinowcast.org/reference/epidisttree-kfold.md),
[`epidisttree-loo`](https://epidisttree.epinowcast.org/reference/epidisttree-loo.md),
[`is_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_latent_model.md),
[`is_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_model.md),
[`new_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_latent_model.md),
[`new_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_model.md),
[`summary.epidist_fit()`](https://epidisttree.epinowcast.org/reference/summary.epidist_fit.md)
