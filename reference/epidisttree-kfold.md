# Leave people out and refit

[`loo::kfold()`](https://mc-stan.org/loo/reference/kfold-generic.html)
refits the model without some of the people and predicts them, for one
fold of people at a time.
[`brms::reloo()`](https://paulbuerkner.com/brms/reference/reloo.brmsfit.html)
does so for each person with a Pareto k over `k_threshold`. Both work
for every `epidisttree` fit, with one value for each person in the order
of the line list, as in
[epidisttree-loo](https://epidisttree.epinowcast.org/reference/epidisttree-loo.md).

## Usage

``` r
# S3 method for class 'epidist_fit'
kfold(
  x,
  ...,
  K = 10,
  Ksub = NULL,
  folds = NULL,
  group = NULL,
  joint = FALSE,
  compare = TRUE,
  model_names = NULL,
  save_fits = FALSE,
  future_args = NULL
)

# S3 method for class 'epidist_fit'
reloo(x, loo = NULL, k_threshold = 0.7, check = TRUE, future_args = NULL, ...)
```

## Arguments

- x:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).

- ...:

  More fits, for `kfold()`, and arguments for the refits, such as
  `chains`, `iter` and `cores`. `ndraws`, `draw_ids`, `re_formula`,
  `allow_new_levels` and `sample_new_levels` are for
  [`brms::log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html).

- K:

  Number of folds.

- Ksub:

  The folds to evaluate, or `NULL` for all. One number gives that many
  folds at random. Use [`as.array()`](https://rdrr.io/r/base/array.html)
  for a single fold.

- folds:

  How to make the folds. `NULL` splits people at random, or by `group`
  when it is given. `"stratified"` balances `group` over the folds and
  `"grouped"` keeps each `group` whole. `"loo"` leaves out one person at
  a time, with their whole `group` when it is given. A vector gives the
  fold of each person, in the order of the line list.

- group:

  Name of a variable in the data of the fit.

- joint:

  `FALSE` or `"obs"` for a value for each person, `TRUE` or `"fold"` for
  one for each fold, and `"group"` for one for each `group` within each
  fold.

- compare:

  Whether to compare the fits when there are several.

- model_names:

  Names for the fits, or `NULL` for those in the call.

- save_fits:

  Whether to keep the refits, in the element `fits`. It is a matrix with
  a row for each fold, and the `fit`, the people `omitted` from it and
  the people `predicted`.

- future_args:

  Not supported.

- loo:

  The `loo` object of the fit, or `NULL` to work it out.

- k_threshold:

  Pareto k over which a person is left out in a refit.

- check:

  Whether to stop when `loo` is not of this fit.

## Value

`kfold()` returns a `kfold` object, or a `loolist` with several fits.
`reloo()` returns `loo` with new values for the people it left out.

## Details

The root window, `date_min`, `max_delay`, the basis of every smooth, the
priors and the levels of every factor are the same in each refit, and
only the data differ.
[`loo::loo()`](https://mc-stan.org/loo/reference/loo.html) approximates
the same refits. All the rows of a person are left out together when a
covariate follows the pathway. A level of a group effect that is only
held by people left out has its effect drawn from the distribution of
the group.

In the latent time model a person is predicted by the likelihood that
[`brms::log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html)
of the fit uses, which does not depend on anyone's sampled times, so it
can be compared with
[`loo::loo()`](https://mc-stan.org/loo/reference/loo.html) and with the
model of
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

Both stop before any refit when a fold leaves a coefficient with neither
data nor a prior of its own, such as that of a covariate level only held
by people who are left out. Set a prior on the coefficient, or keep the
level in every fold with `folds = "stratified"`. This check also needs
data from people whose pathway is known, so it can refuse a fold that
keeps only a few of them. For a non-linear parameter it looks at the
parameter's own formula, and not at how the parameter enters the main
one. It misses a parameter that is multiplied by 0 for everyone left, so
give non-linear parameters priors. It also misses a fold where everyone
left has the same measured value of a covariate in
[`brms::me()`](https://paulbuerkner.com/brms/reference/me.html), so give
that coefficient a prior there.

To compare fits, give them to one call of `kfold()`, or give each call
the same `folds` vector. Folds made at random differ between calls, and
[`loo::loo_compare()`](https://mc-stan.org/loo/reference/loo_compare.html)
does not warn about that.

Refits run one after another, each with its chains in parallel as
`cores` says. The refits cannot run in parallel through the `future`
package, so `future_args` stops with an error.
[`brms::kfold_predict()`](https://paulbuerkner.com/brms/reference/kfold_predict.html)
does not work with the result. Use the fits that `save_fits = TRUE`
keeps.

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
[`epidisttree-loo`](https://epidisttree.epinowcast.org/reference/epidisttree-loo.md),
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
loo::kfold(fit, K = 5)
brms::reloo(fit)
} # }
```
