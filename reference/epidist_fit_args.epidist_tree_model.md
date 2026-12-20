# Default initial values for a `epidisttree` fit

A chain that starts with a high probability of wrong dates or of missing
events can stay where every recorded date is wrong, or every event is
missing, as `brms` starts each parameter uniformly between `-2` and `2`
on the unconstrained scale. So the intercepts of `perror` and `pmiss`
and of their per-event offsets start within `0.5` of their prior means,
each chain at a different value. Every other parameter starts as `brms`
sets it. An `init` given to
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
is kept.

## Usage

``` r
# S3 method for class 'epidist_tree_model'
epidist_fit_args(data, args, family, formula, ...)

# S3 method for class 'epidist_tree_latent_model'
epidist_fit_args(data, args, family, formula, ...)

# S3 method for class 'epidist_tree_sampled_model'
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
when the user gave none, and without `threads` when the model has rows
per pathway.

## Details

When a parameter uses a covariate derived from the pathway, each
individual has a row for each pathway (see
[`.edt_pathway_rows()`](https://epidisttree.epinowcast.org/reference/dot-edt_pathway_rows.md)).
The likelihood of an individual then needs all of its rows, which
threading can split, so `threads` is dropped with a message and the
chains still run in parallel.

## See also

Other epidisttree_model:
[`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md),
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
[`as_epidist_tree_sampled_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_sampled_model.md),
[`assert_epidist.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/assert_epidist.epidist_tree_model.md),
[`epidist_family_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_family_model.epidist_tree_model.md),
[`epidist_formula_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_formula_model.epidist_tree_model.md),
[`epidist_model_prior.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_model_prior.epidist_tree_model.md),
[`epidist_newdata.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_newdata.epidist_tree_model.md),
[`epidist_stancode.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_stancode.epidist_tree_model.md),
[`epidist_transform_data_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_transform_data_model.epidist_tree_model.md),
[`epidisttree-model`](https://epidisttree.epinowcast.org/reference/epidisttree-model.md),
[`is_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_model.md),
[`new_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_model.md)
