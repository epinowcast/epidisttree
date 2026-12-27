# Plot posterior delay draws

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
`autoplot()` methods for the draws from
[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md)
or
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md).
Each delay and pathway gets its own panel, drawn by `epidist`'s
[plot()](https://epidist.epinowcast.org/reference/plot.epidist_delay_draws.html)
method for delay draws in the delay's family, so the plots have the same
style and arguments as other `epidist` models.

## Usage

``` r
# S3 method for class 'epidisttree_delay_draws'
plot(x, ...)

# S3 method for class 'epidisttree_delay_draws'
autoplot(
  object,
  type = c("parameters", "delay"),
  by = NULL,
  true_values = NULL,
  ...
)
```

## Arguments

- x, object:

  Output of
  [`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md)
  or
  [`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md).

- ...:

  Passed to `epidist`'s method, for example `ndraws`, `probs` and
  `max_delay`.

- type:

  `"parameters"` or `"delay"`, as in `epidist`.

- by:

  Optional columns of the draws to colour by. Defaults to `.row` when
  the draws have more than one row of `newdata`.

- true_values:

  Optional data frame with columns `delay`, `mean` and `sd`, such as the
  `true_delays` of
  [`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md).
  They are drawn as dashed lines in the panels of the delays they give,
  one for each row that matches the covariates of the draws. When
  several delays run between the same events, a `delay_pathways` column
  says which one each row is for. `epidist`'s plot takes a named vector
  of parameters for its one delay, while this takes one row per delay.

## Value

A `ggplot` object.

## Details

`type = "parameters"`, the default, draws the posterior density of each
delay's distributional parameters, mean and standard deviation.
`type = "delay"` draws each delay's continuous density, before daily
censoring.

## See also

Other plot:
[`plot_epidisttree_dates()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_dates.md),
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
draws <- epidisttree_delay_summary_draws(fit)
plot(draws)
plot(draws, type = "delay")
}
```
