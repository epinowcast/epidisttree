# Check if an object is an `epidist_tree_latent_model`

Check if an object is an `epidist_tree_latent_model`

## Usage

``` r
is_epidist_tree_latent_model(data)
```

## Arguments

- data:

  An object.

## Value

A logical.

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
[`epidisttree-model`](https://epidisttree.epinowcast.org/reference/epidisttree-model.md),
[`is_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_model.md),
[`new_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_latent_model.md),
[`new_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_model.md),
[`summary.epidist_fit()`](https://epidisttree.epinowcast.org/reference/summary.epidist_fit.md)

## Examples

``` r
delays <- epidisttree_delays("onset", "report")
ll <- data.frame(
  onset = as.Date(c("2025-01-01", "2025-01-03")),
  report = as.Date(c("2025-01-04", "2025-01-06"))
)
is_epidist_tree_latent_model(
  as_epidist_tree_latent_model(ll, delays, max_delay = 10)
)
#> Starting the root window and the range of wrong dates on 2025-01-01, the
#> earliest day a root can fall on.
#> ℹ Give `date_min` to start it on another day.
#> [1] TRUE
is_epidist_tree_latent_model(
  as_epidist_tree_model(ll, delays, max_delay = 10)
)
#> Starting the root window and the range of wrong dates on 2025-01-01, the
#> earliest day a root can fall on.
#> ℹ Give `date_min` to start it on another day.
#> [1] FALSE
```
