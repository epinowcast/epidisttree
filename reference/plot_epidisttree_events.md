# Plot the recorded dates of each individual

The `epidisttree` version of
[`epidist::plot_events()`](https://epidist.epinowcast.org/reference/plot_events.html),
for a line list with several events. Draws one row per individual,
ordered by their earliest recorded date, with a point for each recorded
date coloured by event and a line from the earliest to the latest.
Missing dates are not drawn. A dashed vertical line marks the
observation date when one is given, or a short line on each row when it
differs between individuals.

## Usage

``` r
plot_epidisttree_events(data, obs_date = NULL, by = NULL, n = 200)
```

## Arguments

- data:

  An `epidist_tree_model` from
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

- obs_date:

  The date the line list was extracted, to mark in the plot, or the name
  of a column of `data` with a date for each individual. `NULL`, the
  default, and `Inf` draw no line.

- by:

  A string naming a column of `data` to colour the individuals by.
  Events then have their own shapes. If `NULL`, the default, events are
  coloured.

- n:

  The maximum number of individuals to draw. Defaults to 200. Use `Inf`
  to draw every individual.

## Value

A `ggplot` object.

## Details

When there are more than `n` individuals, `n` evenly spaced individuals
in that order are drawn, which keeps the shape of the outbreak without
over-plotting. The column named by `by` is kept in the plot data, so the
plot can be faceted by it.

## See also

Other plot:
[`plot.epidisttree_delay_draws()`](https://epidisttree.epinowcast.org/reference/plot.epidisttree_delay_draws.md),
[`plot_epidisttree_dates()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_dates.md),
[`plot_epidisttree_probs()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_probs.md)

## Examples

``` r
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
#> Using `max_delay` of onsetreport = 11, onsethosp = 25 days, set from the
#> recorded delays. Give `max_delay` to change them, and lower them to fit faster.
#> ℹ 3 of the longest recorded delays are left out, as negative delays show that
#>   wrong dates likely give some of them.
#> Some recorded delays are at or over their `max_delay`, so the model takes at
#> least one of the two dates of each to be wrong.
#> • "onsetreport": 2 of 60 recorded, longest 41 days, `max_delay` 11.
#> • "onsethosp": 1 of 65 recorded, longest 25 days, `max_delay` 25.
#> ℹ Raise `max_delay` for a delay that can truly be this long. Judge that from
#>   what is known about the delay, as the longest recorded value may itself come
#>   from a wrong date.
plot_epidisttree_events(data, n = 50)
```
