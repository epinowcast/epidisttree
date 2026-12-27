# Default starting values and sampler settings for an `epidisttree` fit

A chain that starts with a high probability of wrong dates or of missing
events can stay where every recorded date is wrong, or every event is
missing, as `brms` starts each parameter uniformly between `-2` and `2`
on the unconstrained scale. So the intercepts of `perror` and `pmiss`
and of their per-event offsets start within `0.5` of their prior means,
each chain at a different value. A chain can also get there from delays
that start far too long or too short. So the delay parameters start near
the medians of the prior the fit uses, within half a standard deviation
and at most `0.5`. For a parameter without an intercept, such as
`mu ~ 0 + group`, these are its coefficients. For a non-linear one, they
are those of the parameters in its formula. Every other parameter starts
as `brms` sets it. So does a delay parameter whose prior is not a normal
or Student t that R can evaluate, or whose starts would be out of
bounds. An `init` given to
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
is kept. Variational inference and the Laplace method take a single
start, which is left to `brms`.

## Usage

``` r
# S3 method for class 'epidist_tree_model'
epidist_fit_args(data, args, family, formula, ...)

# S3 method for class 'epidist_tree_latent_model'
epidist_fit_args(data, args, family, formula, ...)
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

- ...:

  Not used.

## Value

`args`, with `init` set to a list with the initial values of each chain
when the user gave none, with the sampler's metric, and `adapt_delta`
when the metric is the default dense one, set when the user gave none,
and with `threads` set to cut whole blocks of rows when the model has
rows per pathway. When `args` has `newdata`, as from
[`update()`](https://rdrr.io/r/stats/update.html), it is transformed for
the model and `stanvars` is set to the Stan data for its rows.

## Details

When a parameter uses a covariate derived from the pathway, each
individual has a row for each pathway (see
[`.edt_pathway_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_rows.md)).
The likelihood of an individual then needs all of its rows, so the rows
are in blocks of whole individuals and `threads` cuts whole blocks (see
[`.edt_block_layout()`](https://epidisttree.epinowcast.org/reference/dot-edt_block_layout.md)).
The data of a fit do not keep the blocks, so
[`update()`](https://rdrr.io/r/stats/update.html) with `threads` drops
them with a message.

The sampler adapts a dense metric, `metric = "dense_e"`, rather than the
diagonal one of `brms`. The parameters of the model are strongly
correlated, for example the delay parameters and the root curve, and a
dense metric takes the correlation into account. The metric is estimated
from the draws of the last slow window of warm-up, which is 500 draws in
the default warm-up of 1000 iterations. Estimating a covariance matrix
needs many more draws than parameters, so the dense metric is only the
default when the model has at most 50 sampled parameters, counted as
`brms` counts them, with their random effects and spline coefficients. A
larger model keeps the diagonal metric and says how to change it. A user
with more parameters, such as a district random effect on every delay,
can still pass `metric = "dense_e"` and check the divergences. A
`metric` the user gives, or a `metric` in the `control` of the `rstan`
backend, is always kept. The default applies to the model at any
`quad_nodes`. The latent time model keeps the diagonal metric.

When the dense metric is the default and no `adapt_delta` is given, the
sampler uses `adapt_delta = 0.9` rather than the `0.8` of `brms`. The
dense metric lets the sampler take longer steps, and the higher target
acceptance rate keeps the steps small enough in the narrow parts of the
posterior. An `adapt_delta` the user gives, as an argument or in
`control`, is always kept. A fit with a `metric` the user gives, and the
latent time model, keep the `adapt_delta` of `brms`.

## See also

Other epidisttree_model:
[`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md),
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
[`assert_epidist.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/assert_epidist.epidist_tree_model.md),
[`epidist_family_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_family_model.epidist_tree_model.md),
[`epidist_formula_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_formula_model.epidist_tree_model.md),
[`epidist_model_prior.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_model_prior.epidist_tree_model.md),
[`epidist_newdata.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_newdata.epidist_tree_model.md),
[`epidist_stancode.epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/epidist_stancode.epidist_tree_model.md),
[`epidist_transform_data_model.epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/epidist_transform_data_model.epidist_tree_model.md),
[`epidisttree-kfold`](https://epidisttree.epinowcast.org/reference/epidisttree-kfold.md),
[`epidisttree-loo`](https://epidisttree.epinowcast.org/reference/epidisttree-loo.md),
[`epidisttree-model`](https://epidisttree.epinowcast.org/reference/epidisttree-model.md),
[`is_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_latent_model.md),
[`is_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_model.md),
[`new_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_latent_model.md),
[`new_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_model.md),
[`summary.epidist_fit()`](https://epidisttree.epinowcast.org/reference/summary.epidist_fit.md)
