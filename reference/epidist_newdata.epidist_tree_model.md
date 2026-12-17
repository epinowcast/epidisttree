# Build `newdata` for the `epidisttree` model

The `epidisttree` method of
[`epidist::epidist_newdata()`](https://epidist.epinowcast.org/reference/epidist_newdata.html).
It expands the variables given in `...` into a grid, as
[`tidyr::expand()`](https://tidyr.tidyverse.org/reference/expand.html)
does, and copies the model's own columns from the first row of `data`,
with a weight `n` of one. Pass the result as `newdata` to
[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md).

## Usage

``` r
# S3 method for class 'epidist_tree_model'
epidist_newdata(data, ...)
```

## Arguments

- data:

  An `epidist_tree_model` from
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

- ...:

  Variables to expand into a grid, passed to
  [`tidyr::expand()`](https://tidyr.tidyverse.org/reference/expand.html).
  Supply the variables used in the model's formulas. Supply none for an
  intercept-only model.

## Value

A `tibble` of `newdata` ready to predict from.

## See also

Other epidisttree_model:
[`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md),
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
[`assert_epidist.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/assert_epidist.epidist_tree_model.md),
[`epidist_family_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_family_model.epidist_tree_model.md),
[`epidist_fit_args.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_fit_args.epidist_tree_model.md),
[`epidist_formula_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_formula_model.epidist_tree_model.md),
[`epidist_model_prior.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_model_prior.epidist_tree_model.md),
[`epidist_stancode.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_stancode.epidist_tree_model.md),
[`epidist_transform_data_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_transform_data_model.epidist_tree_model.md),
[`epidisttree-model`](https://epidisttree.epinowcast.org/reference/epidisttree-model.md),
[`is_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_model.md),
[`new_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_model.md)

## Examples

``` r
delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
ll <- data.frame(
  onset = as.Date(c("2025-01-01", NA)),
  report = as.Date(c("2025-01-04", "2025-01-06")),
  hosp = as.Date(c(NA, "2025-01-05")),
  site = c("a", "b")
)
data <- as_epidist_tree_model(ll, delays)
#> Using `max_delay` of onsetreport = 7, onsethosp = 7 days, set from the recorded
#> delays. Give `max_delay` to change them, and lower them to fit faster.
#> ℹ No pair of dates is recorded for "onsethosp", so it takes the largest of the
#>   others.
#> Starting the root window and the range of wrong dates on 2024-12-30, the
#> earliest day a root can fall on.
#> ℹ Give `date_min` to start it on another day.
epidist::epidist_newdata(data)
#> # A tibble: 1 × 17
#>   .anchor    .obs_date  edt_pathway edt_tobs edt_tcens edt_tref edt_win edt_ewin
#>   <date>     <date>           <int>    <int>     <int>    <int>   <int>    <int>
#> 1 2025-01-01 2025-01-06           1        5         5       -2       8        8
#> # ℹ 9 more variables: edt_d1 <int>, edt_d2 <int>, edt_d3 <int>,
#> #   edt_stratum <int>, edt_curve <int>, edt_paths <int>, root_day <int>,
#> #   y <int>, n <dbl>
epidist::epidist_newdata(data, site)
#> # A tibble: 2 × 18
#>   site  .anchor    .obs_date  edt_pathway edt_tobs edt_tcens edt_tref edt_win
#>   <chr> <date>     <date>           <int>    <int>     <int>    <int>   <int>
#> 1 a     2025-01-01 2025-01-06           1        5         5       -2       8
#> 2 b     2025-01-01 2025-01-06           1        5         5       -2       8
#> # ℹ 10 more variables: edt_ewin <int>, edt_d1 <int>, edt_d2 <int>,
#> #   edt_d3 <int>, edt_stratum <int>, edt_curve <int>, edt_paths <int>,
#> #   root_day <int>, y <int>, n <dbl>
```
