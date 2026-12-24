# Check an `epidist_tree_model` object

Checks that the columns the likelihood reads, `y` and `n` are present,
that the columns the likelihood reads are whole numbers without missing
values, and that `n` is not negative.

## Usage

``` r
# S3 method for class 'epidist_tree_model'
assert_epidist(data, ...)
```

## Arguments

- data:

  Object to validate

- ...:

  Not used.

## Value

`NULL`, invisibly, or an error.

## See also

Other epidisttree_model:
[`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md),
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
[`epidist_family_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_family_model.epidist_tree_model.md),
[`epidist_fit_args.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_fit_args.epidist_tree_model.md),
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
