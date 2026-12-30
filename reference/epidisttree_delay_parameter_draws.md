# Posterior draws of each delay's parameters

The `epidisttree` version of
[`epidist::delay_parameter_draws()`](https://epidist.epinowcast.org/reference/delay_parameter_draws.html).
Evaluates every delay's distributional parameters for the rows of
`newdata`.

## Usage

``` r
epidisttree_delay_parameter_draws(object, newdata = NULL, ...)

add_epidisttree_delay_parameter_draws(newdata, object, ...)
```

## Arguments

- object:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_tree_model`.

- newdata:

  Rows to evaluate the parameters at. They need only the covariates in
  the model's formulas. Defaults to the rows the model was fitted to, as
  in
  [`epidist::delay_parameter_draws()`](https://epidist.epinowcast.org/reference/delay_parameter_draws.html).
  [`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md)
  defaults to one row per stratum. See the section on new data.

- ...:

  Arguments passed to
  [`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html),
  such as `ndraws`, `draw_ids` or `re_formula`. With a subset of draws,
  `.chain` and `.iteration` are `NA`, as in `tidybayes`.

## Value

A `tibble` with the strata columns of `newdata` (the variables in the
model's formulas), then `.row` (the row of `newdata`), `.chain`,
`.iteration`, `.draw`, `delay`, `from`, `to`, `delay_pathways` (the
pathways the delay applies to), `family` and the delay's distributional
parameters in the family's own names (for example `mu` and `sigma`).
Parameters a delay's family does not have are `NA`. A variable with the
name of another column is left out, with a message. With the default
`newdata` the number of rows grows with the fitted data, as there is one
row per draw, fitted row and delay. It has the `epidisttree_delay_draws`
class, which `dplyr` verbs keep and which gives it
[plot()](https://epidisttree.epinowcast.org/reference/plot.epidisttree_delay_draws.md)
and `autoplot()` methods.

## Details

The draws are in the long format of `tidybayes`, with one row per draw,
row of `newdata` and delay, so they work with `tidybayes` and `ggdist`
summaries such as
[`ggdist::median_qi()`](https://mjskay.github.io/ggdist/reference/point_interval.html).
They are not grouped, as each row of `newdata` has one row per delay.

## New data

`epidisttree_delay_parameter_draws()`,
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md),
[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md),
[`epidisttree_pathway_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_pathway_draws.md)
and
[`epidisttree_root_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_root_draws.md)
take rows of covariates as `newdata`. They also take `fit$data` or some
of its rows. Its rows for the days of the root curve hold no individuals
and are left out. When a parameter uses a covariate derived from the
pathway, `fit$data` has a row for each pathway of each individual, and
draws are given at all of them.

[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md)
and
[`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md)
need the recorded dates of each individual, so their `newdata` must be
model data from
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).
Leave it out to use the data of the fit.
[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md)
takes either model data or `fit$data`.

## See also

[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md)
for each delay's mean, standard deviation and quantiles.

Other postprocess:
[`epidist_delay_family.epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidist_delay_family.epidisttree_family.md),
[`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.md),
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md),
[`epidisttree_delay_draws`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md),
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md),
[`epidisttree_pathway_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_pathway_draws.md),
[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md),
[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md),
[`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md),
[`epidisttree_root_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_root_draws.md),
[`epidisttree_summarise_dates()`](https://epidisttree.epinowcast.org/reference/epidisttree_summarise_dates.md)

## Examples

``` r
if (FALSE) { # interactive()
delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
sim <- simulate_epidisttree(
  100, delays,
  mean = c(3, 5), sd = c(2, 3),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
)
data <- as_epidist_tree_model(
  sim$observed, delays,
  obs_date = Inf, date_min = as.Date("2025-01-01")
)
fit <- epidist::epidist(
  data,
  formula = mu ~ 1, family = brms::lognormal(),
  chains = 2, cores = 2, refresh = 0
)
epidisttree_delay_parameter_draws(fit, ndraws = 100)
}
```
