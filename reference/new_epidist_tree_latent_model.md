# Class constructor for `epidist_tree_latent_model` objects

Sets the class only, as
[`new_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_model.md)
does. Use
[`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md)
to prepare a line list.

## Usage

``` r
new_epidist_tree_latent_model(data)
```

## Arguments

- data:

  A data frame with the columns and attributes made by
  [`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md).

## Value

`data` with class `epidist_tree_latent_model`.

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
[`is_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_latent_model.md),
[`is_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_model.md),
[`new_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_model.md),
[`summary.epidist_fit()`](https://epidisttree.epinowcast.org/reference/summary.epidist_fit.md)

## Examples

``` r
delays <- epidisttree_delays("onset", "report")
ll <- data.frame(
  onset = as.Date(c("2025-01-01", "2025-01-03")),
  report = as.Date(c("2025-01-04", "2025-01-06"))
)
data <- as_epidist_tree_latent_model(ll, delays, max_delay = 10)
#> Starting the root window and the range of wrong dates on 2025-01-01, the
#> earliest day a root can fall on.
#> ℹ Give `date_min` to start it on another day.
# Restore the class after an operation that drops it
new_epidist_tree_latent_model(as.data.frame(data))
#>      .anchor  .obs_date edt_pathway edt_tobs edt_tcens edt_tref edt_win
#> 1 2025-01-01 2025-01-06           1        5         5        0       6
#> 2 2025-01-03 2025-01-06           1        3         3       -2       6
#>   edt_ewin root_day edt_d1 edt_u1 edt_d2 edt_u2 edt_stratum edt_curve y n
#> 1        6        0      0      0      3      3           1         1 2 1
#> 2        6        0      0      0      3      3           1         1 2 1
#>   edt_paths edt_unit
#> 1         1        1
#> 2         1        2
```
