# Posterior draws of the error and missingness probabilities

Also returns the parameters of an error kernel or mixture. The draws are
in the long format of `tidybayes`, with one row per draw and row of
`newdata` and event, and one column per probability. Each event's
probability is the shared one moved by the event's offset on the logit
scale. Without an offset every event has the shared value.

## Usage

``` r
epidisttree_prob_draws(object, newdata = NULL, ndraws = NULL, vars = NULL, ...)
```

## Arguments

- object:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_tree_model`.

- newdata:

  Rows to evaluate the delays at. They need only the covariates in the
  model's formulas. Defaults to one row per stratum of the variables in
  the model's formulas, from
  [`epidist::epidist_strata()`](https://epidist.epinowcast.org/reference/epidist_strata.html).
  The day of the root curve, `root_day`, is left out, as the curve is
  shared by every row. When a parameter uses a covariate derived from
  the pathway, the strata are those of the rows with individuals, so
  they hold only combinations of covariates that occur. Rows of
  `fit$data` for the days of the root curve are left out (see the
  section on new data).

- ndraws:

  Number of posterior draws. `NULL`, the default, uses all of them. With
  a subset, `.chain` and `.iteration` are `NA`, as in `tidybayes`.

- vars:

  Variables to stratify by, passed to
  [`epidist::epidist_strata()`](https://epidist.epinowcast.org/reference/epidist_strata.html).
  Only used when `newdata` is `NULL`. Defaults to the variables in the
  model's formulas.

- ...:

  Arguments passed to
  [`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html),
  such as `draw_ids` or `re_formula`, as in
  [`epidist::delay_parameter_draws()`](https://epidist.epinowcast.org/reference/delay_parameter_draws.html).

## Value

A `tibble` with the strata columns of `newdata`, then `.row`, `.chain`,
`.iteration` and `.draw`, then `event`, then `perror` and `pmiss`. With
an error kernel (see
[`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md))
it also has the kernel's scale, `errorscale` for a Laplace kernel and
`errorsd` for a normal kernel, in days. With a mixture it has the weight
of each error family, such as `errorthetauniform` and
`errorthetalaplace`, which sum to one. These are shared by every event.
When no row is censored `pmiss` is not estimated, unless the formula
names it or one of its offsets, and there is no `pmiss` column. A
`pmiss` fixed in the formula is shown at its value.

## New data

[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md),
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md),
`epidisttree_prob_draws()`,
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

Other postprocess:
[`epidist_delay_family.epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidist_delay_family.epidisttree_family.md),
[`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.md),
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md),
[`epidisttree_delay_draws`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md),
[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md),
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md),
[`epidisttree_pathway_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_pathway_draws.md),
[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md),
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
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
  obs_date = as.Date("2025-03-01")
)
data <- as_epidist_tree_model(
  sim$observed, delays,
  obs_date = as.Date("2025-03-01"), date_min = as.Date("2025-01-01")
)
fit <- epidist::epidist(
  data,
  formula = mu ~ 1, family = brms::lognormal(),
  chains = 2, cores = 2, refresh = 0
)
head(epidisttree_prob_draws(fit))
}
```
