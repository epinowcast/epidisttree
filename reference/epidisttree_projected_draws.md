# Posterior draws of the line list once more dates are reported

Projects the line list to a later observation date, as a nowcast of the
line list at the level of individuals. Each individual already in the
line list keeps the dates they have. For each posterior draw, the true
date of each of their events that is not recorded is drawn given the
dates they do have. An unrecorded event is a candidate if it happens
after the current observation time, or after the individual's last
contact date if they have one. A candidate is reported by `obs_date` if
its true date is on or before `obs_date` and the event is not missing,
which has probability `1 - pmiss`. A newly reported date is wrong with
probability `perror`, as in the model. An unrecorded event that happened
before the candidate time stays unrecorded, as the model treats it as
missing.

## Usage

``` r
epidisttree_projected_draws(
  object,
  newdata = NULL,
  obs_date = Inf,
  ndraws = NULL,
  ...
)
```

## Arguments

- object:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_tree_model`.

- newdata:

  The individuals, an `epidist_tree_model` from
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
  with one row per individual. `NULL`, the default, uses the data the
  model was fitted to. These are aggregated to unique patterns of
  recorded dates, so each row is expanded to one individual per count,
  numbered in order. `fit$data` is not accepted, as it does not hold the
  calendar dates.

- obs_date:

  The date to project the line list to, a `Date`, or `Inf` for the fully
  reported line list. Wrong dates fall between `date_min` and
  `obs_date`, or the latest true date of the individual when `obs_date`
  is `Inf`.

- ndraws:

  Number of posterior draws. `NULL`, the default, uses all of them, as
  in `epidist`. The time taken and the size of the output grow with the
  number of draws times the number of individuals, so give a smaller
  number for a large line list. With a subset, `.chain` and `.iteration`
  are `NA`, as in `tidybayes`.

- ...:

  Arguments passed to
  [`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html),
  such as `draw_ids` or `re_formula`, as in
  [`epidist::delay_parameter_draws()`](https://epidist.epinowcast.org/reference/delay_parameter_draws.html).

## Value

A `tibble` in the long format of `tidybayes`, with one row per
individual, event in their pathway and draw. Columns are the strata
columns, as in
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md),
`.row`, `.chain`, `.iteration`, `.draw`, `id`, `pathway`, `event`, the
`recorded` date now (`NA` if unrecorded), the sampled true `date`, the
`projected` date the event is recorded on by `obs_date` (`NA` if it is
not recorded) and `new`, whether the event is newly recorded. Count the
rows with a `projected` date by report date and event to give the
projected reports in each draw.

## Details

People who are not yet in the line list are not added. This is a
projection of what is still to be reported for the people already in it.
The model must be fitted with an observation date.

## New data

[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md),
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
and `epidisttree_projected_draws()` need the recorded dates of each
individual, so their `newdata` must be model data from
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
[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md),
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
  obs_date = as.Date("2025-02-15")
)
data <- as_epidist_tree_model(
  sim$observed, delays,
  obs_date = as.Date("2025-02-15"), date_min = as.Date("2025-01-01")
)
fit <- epidist::epidist(
  data,
  formula = mu ~ 1, family = brms::lognormal(),
  chains = 2, cores = 2, refresh = 0
)
projected <- epidisttree_projected_draws(
  fit,
  obs_date = as.Date("2025-03-01"), ndraws = 50
)
dplyr::count(
  dplyr::filter(projected, !is.na(projected)),
  .draw, event, projected
)
}
```
