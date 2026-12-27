# Plot the error and missingness probabilities

Shows the posterior median and credible intervals of the probability
that a recorded date is wrong and that a date is missing, with
[`ggdist::stat_pointinterval()`](https://mjskay.github.io/ggdist/reference/stat_pointinterval.html).
With an error kernel or mixture it also shows the weight of each error
family, as a probability, and the kernel's scale in days in a panel of
its own. The missingness probability is left out when it is not
estimated, as when no row is censored.

## Usage

``` r
plot_epidisttree_probs(draws, true_values = NULL, .width = c(0.5, 0.9))
```

## Arguments

- draws:

  Output of
  [`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md).

- true_values:

  Optional true values, drawn as hollow points. Either a data frame with
  a row per `event` and the columns of `draws`, such as the `true_probs`
  of
  [`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md),
  or a named numeric vector, such as `c(perror = 0.05, pmiss = 0.2)`. In
  a vector, name a value for one event as, for example, `"pmiss:onset"`.
  Error-family parameters take their column names, such as `errorscale`.

- .width:

  Widths of the credible intervals, as in `ggdist`.

## Value

A `ggplot` object.

## See also

Other plot:
[`plot.epidisttree_delay_draws()`](https://epidisttree.epinowcast.org/reference/plot.epidisttree_delay_draws.md),
[`plot_epidisttree_dates()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_dates.md),
[`plot_epidisttree_events()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_events.md)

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
plot_epidisttree_probs(epidisttree_prob_draws(fit))
}
```
