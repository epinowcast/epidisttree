# Imputed line lists

There is no single corrected line list, only a posterior over the true
dates. Each imputed line list is one joint posterior draw of every
person's true dates, so the delays within a person are consistent. Run
the analysis on each imputation and pool the results, for example with
Rubin's rules as in `mice::pool()`.

## Usage

``` r
epidisttree_linelist(
  object,
  newdata = NULL,
  m = 10,
  summary = c("none", "median"),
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
  numbered in order.

- m:

  Number of imputations, each from a different posterior draw. If the
  fit has fewer draws, it warns and uses all of them.

- summary:

  `"none"`, the default, for `m` imputed line lists, or `"median"` for a
  single best guess.

- ...:

  Passed to
  [`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html),
  such as `draw_ids`, or with `summary = "median"` to the date draws,
  such as `ndraws`.

## Value

By default a `tibble` in long format with one row per imputation and
person. Columns are `.imputation`, `.chain`, `.iteration`, `.draw`,
`id`, `pathway` and one date column per event. With `summary = "median"`
a `tibble` with one row per person and, for each event, the corrected
date and its status.

## Details

An unrecorded event that has not happened by the observation time in a
draw stays `NA` in that imputation.

`summary = "median"` instead returns a single best guess in the style of
`chronofix_linelist()`. Recorded dates are kept unless they are highly
likely errors, in which case the posterior median true date replaces
them. Missing dates are imputed with the posterior median when the event
has probably happened. This understates the uncertainty, so it warns.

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
[`epidisttree_root_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_root_draws.md)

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
  formula = mu ~ 1, family = brms::lognormal(),
  chains = 2, cores = 2, refresh = 0
)
head(epidisttree_linelist(fit, data, m = 5))
epidisttree_linelist(fit, data, summary = "median")
} # }
```
