# Check a fit

Looks for three problems that R-hat and the other diagnostics of `brms`
do not show. It warns about each one it finds and returns what it looked
at.

## Usage

``` r
epidisttree_check_fit(object)
```

## Arguments

- object:

  A fit from
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  with an `epidist_tree_model`.

## Value

A list of three `tibble`s, returned invisibly. The column `flagged` of
each says which rows gave a warning.

- `wrong_dates` has one row per chain and event, with `.chain`, `event`
  (`"perror"` when every event shares one value, and otherwise the
  event's key as in its `perror<event>` offset) and `perror`, the
  chain's mean probability.

- `error_reach` has one row per error kernel, with `parameter`, the name
  of its scale, `reach`, the days the kernel extends to in the fit, and
  `needed`, the days it needs. It has no rows with uniform errors alone.

- `delay_tail` has one row per delay, with `delay`, its name in
  [`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md),
  `max_delay`, `beyond`, the largest share of the delay beyond it over
  the strata, and `.row`, the stratum with that share.

## Details

- `wrong_dates`: a chain can settle where every recorded date is treated
  as wrong. Its error probability, `perror`, is then near 1 and the
  delays are too short. The default starting values make this rare, but
  it can still happen with your own `init`, a wider prior or other data.
  R-hat does not show it when every chain does this.

- `error_reach`: an error kernel (see
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md))
  extends to a distance set by the prior on its scale. When the
  posterior of the scale is higher, the kernel is cut short.

- `delay_tail`: a delay is cut at its `max_delay`, and a recorded delay
  longer than that is read as a wrong date. When more than 0.1% of a
  fitted delay is beyond its `max_delay`, the cut matters.

The checks use one row per stratum of the fit, with the model's
formulas. For `wrong_dates` the error probability of each event, from
the shared `perror` and the event's offset, is averaged over the rows
and then over the draws of each chain. A chain is flagged when it
averages above 0.9 for any event, whether or not the other chains agree.

The warnings have the classes `epidisttree_wrong_mode`,
`epidisttree_error_reach` and `epidisttree_delay_tail`. The same
warnings come from [`summary()`](https://rdrr.io/r/base/summary.html) of
a fit, and from
[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md)
and the other functions that return draws. Muffle one with
[`suppressWarnings()`](https://rdrr.io/r/base/warning.html) using its
class.

## See also

Other postprocess:
[`epidist_delay_family.epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidist_delay_family.epidisttree_family.md),
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md),
[`epidisttree_delay_draws`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md),
[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md),
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md),
[`epidisttree_pathway_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_pathway_draws.md),
[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md),
[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md),
[`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md),
[`epidisttree_root_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_root_draws.md),
[`epidisttree_summarise_dates()`](https://epidisttree.epinowcast.org/reference/epidisttree_summarise_dates.md)

## Examples

``` r
if (FALSE) { # \dontrun{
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
epidisttree_check_fit(fit)
} # }
```
