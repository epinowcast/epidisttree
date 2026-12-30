# Posterior draws of each delay, summarised

The `epidisttree` version of
[`epidist::delay_summary_draws()`](https://epidist.epinowcast.org/reference/delay_summary_draws.html).
Builds one row per stratum with
[`epidist::epidist_strata()`](https://epidist.epinowcast.org/reference/epidist_strata.html),
draws each delay's parameters for it as
[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md)
does, and adds the mean and standard deviation of each (untruncated)
delay distribution, and any quantiles asked for, with
[`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).
There is one row per draw, stratum and delay.

## Usage

``` r
epidisttree_delay_summary_draws(
  object,
  newdata = NULL,
  vars = NULL,
  probs = NULL,
  method = c("auto", "analytic", "sample"),
  nsim = 1000,
  ...
)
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

- vars:

  Variables to stratify by, passed to
  [`epidist::epidist_strata()`](https://epidist.epinowcast.org/reference/epidist_strata.html).
  Only used when `newdata` is `NULL`. Defaults to the variables in the
  model's formulas.

- probs:

  Optional quantiles of each delay to add, passed to
  [`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).
  A column `q50` holds the median, for example.

- method:

  Passed to
  [`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).
  `"auto"`, the default, uses the analytic solution when there is one
  and simulates otherwise. `"analytic"` or `"sample"` force one or the
  other.

- nsim:

  Number of delays to simulate per row. Passed to
  [`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html)
  and only used when simulating.

- ...:

  Arguments passed to
  [`brms::prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html),
  such as `ndraws`, `draw_ids` or `re_formula`. With a subset of draws,
  `.chain` and `.iteration` are `NA`, as in `tidybayes`.

## Value

The output of
[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md)
with `mean`, `sd` and one column per element of `probs` added.

## New data

[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md),
`epidisttree_delay_summary_draws()`,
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

[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md)
for the parameters alone.

Other postprocess:
[`epidist_delay_family.epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidist_delay_family.epidisttree_family.md),
[`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.md),
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md),
[`epidisttree_delay_draws`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md),
[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md),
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
epidisttree_delay_summary_draws(fit, probs = c(0.05, 0.95), ndraws = 100)
}
```
