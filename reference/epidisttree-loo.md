# Compare fits by leaving out one person at a time

[`loo::loo()`](https://mc-stan.org/loo/reference/loo.html) and
[`loo::waic()`](https://mc-stan.org/loo/reference/waic.html) of an
`epidisttree` fit have one value for each person of the line list, in
the order of the data from
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).
[`loo::loo_compare()`](https://mc-stan.org/loo/reference/loo_compare.html)
pairs the values of two fits by their position, so its standard error is
only right when both have the same people in the same order. The model
puts people in an order of its own, which depends on the formula, and
gives identical people one row with their number, `n`.
[`brms::log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html)
keeps those rows.

## Usage

``` r
# S3 method for class 'epidist_fit'
loo(
  x,
  ...,
  compare = TRUE,
  moment_match = FALSE,
  reloo = FALSE,
  k_threshold = 0.7,
  moment_match_args = list(),
  reloo_args = list(),
  model_names = NULL
)

# S3 method for class 'epidist_fit'
waic(x, ..., compare = TRUE, model_names = NULL)

# S3 method for class 'epidist_fit'
loo_moment_match(
  x,
  loo = NULL,
  k_threshold = 0.7,
  newdata = NULL,
  check = TRUE,
  ...
)

# S3 method for class 'epidist_fit'
loo_model_weights(x, ..., model_names = NULL)
```

## Arguments

- x:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).

- ...:

  More fits, and arguments for the method of `brms` fits.
  `loo_model_weights()` also takes those of
  [`loo::loo_model_weights()`](https://mc-stan.org/loo/reference/loo_model_weights.html).

- compare:

  Whether to compare the fits when there are several.

- moment_match, reloo:

  Whether to use moment matching for the people with a Pareto k over
  `k_threshold`, or to refit without them, as
  [`reloo()`](https://epidisttree.epinowcast.org/reference/epidisttree-kfold.md)
  does.

- k_threshold:

  The largest Pareto k to leave as it is.

- moment_match_args, reloo_args:

  Lists of arguments for `loo_moment_match()` and `reloo()`.

- model_names:

  Names for the fits, or `NULL` for those in the call.

- loo:

  A `loo` object of the fit, or `NULL` for the one kept with the fit or
  a new one.

- newdata:

  Rows of `fit$data` to use in place of all of them, or `NULL`.

- check:

  Whether to stop when `loo` is not of the people of the fit.

## Value

As the method of `brms` fits: a `loo` or `waic` object, a `loolist` with
several fits, or the weight of each fit.

## Details

Fits can be compared when they are of the same people in the same order.
[`loo::loo_compare()`](https://mc-stan.org/loo/reference/loo_compare.html)
warns that the `yhash` attributes do not match when they are not. That
is also the case for a fit from
[`stats::update()`](https://rdrr.io/r/stats/update.html) with rows of
`fit$data` as its `newdata`, as those rows are not in the order of the
line list.

[`brms::add_criterion()`](https://paulbuerkner.com/brms/reference/add_criterion.html)
keeps these values with the fit.
[`loo::loo_model_weights()`](https://mc-stan.org/loo/reference/loo_model_weights.html)
and
[`brms::model_weights()`](https://paulbuerkner.com/brms/reference/model_weights.brmsfit.html)
pair the people of the fits, and stop when they are not the same people
in the same order.

Moment matching needs a fit with
`save_pars = brms::save_pars(all = TRUE)`.

[`loo::loo_subsample()`](https://mc-stan.org/loo/reference/loo_subsample.html)
works on the rows of the fit and not on people, so its results should
not be compared between fits.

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
[`epidisttree-model`](https://epidisttree.epinowcast.org/reference/epidisttree-model.md),
[`is_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_latent_model.md),
[`is_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_model.md),
[`new_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_latent_model.md),
[`new_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_model.md),
[`summary.epidist_fit()`](https://epidisttree.epinowcast.org/reference/summary.epidist_fit.md)

## Examples

``` r
if (FALSE) { # \dontrun{
delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
sim <- simulate_epidisttree(
  100, delays,
  mean = c(3, 5), sd = c(2, 3),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
)
data <- as_epidist_tree_model(sim$observed, delays)
fit <- epidist::epidist(
  data,
  formula = mu ~ 1, family = brms::lognormal()
)
gamma_fit <- epidist::epidist(
  data,
  formula = mu ~ 1, family = stats::Gamma(link = "log")
)
loo::loo(fit, gamma_fit)
} # }
```
