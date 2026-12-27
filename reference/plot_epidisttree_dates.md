# Plot corrected dates against recorded dates

A timeline of the corrected line list, with one row per individual and
points coloured by event. The shape of a point is the `status` that
[`epidisttree_summarise_dates()`](https://epidisttree.epinowcast.org/reference/epidisttree_summarise_dates.md)
gives the date.

## Usage

``` r
plot_epidisttree_dates(
  draws,
  ids = NULL,
  n = 30,
  obs_date = NULL,
  thresholds = c(0.05, 0.5, 0.95)
)
```

## Arguments

- draws:

  Output of
  [`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md).
  The plot summarises them with
  [`epidisttree_summarise_dates()`](https://epidisttree.epinowcast.org/reference/epidisttree_summarise_dates.md).

- ids:

  Individuals to show. Defaults to those with a likely or highly likely
  error.

- n:

  Maximum number of individuals to show.

- obs_date:

  The date the line list was extracted, drawn as a dashed line, or the
  name of a column of `draws` with a date for each person, drawn as a
  short line on each row. An unrecorded event with a true date after it
  has not happened yet. `NULL`, the default, and `Inf` set no date.

- thresholds:

  Three increasing probabilities of error, at or above which a recorded
  date is a possible, a likely and a highly likely error, as in
  [`epidisttree_summarise_dates()`](https://epidisttree.epinowcast.org/reference/epidisttree_summarise_dates.md).
  A date at or above the second is drawn at its posterior median.

## Value

A `ggplot` object.

## Details

Correct dates are filled circles and possible errors are open circles,
both at the recorded date. A likely or highly likely error is a grey
cross at its recorded date, with an arrow to a diamond at the posterior
median of its true date. The diamond is open for a likely error and
filled for a highly likely one. Imputed dates are filled triangles at
their posterior median. Medians have thin 95% intervals. Events that
have probably not happened yet are open triangles at the observation
date, when it is given.

## See also

Other plot:
[`plot.epidisttree_delay_draws()`](https://epidisttree.epinowcast.org/reference/plot.epidisttree_delay_draws.md),
[`plot_epidisttree_events()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_events.md),
[`plot_epidisttree_probs()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_probs.md)

## Examples

``` r
if (FALSE) { # interactive() && requireNamespace("ggplot2", quietly = TRUE)
# Fitting compiles a Stan model, so this only runs interactively.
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
plot_epidisttree_dates(
  epidisttree_date_draws(fit, data, ndraws = 100),
  obs_date = as.Date("2025-03-01")
)
}
```
