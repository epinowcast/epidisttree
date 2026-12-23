# Check a fit for a chain that treats every date as wrong

The likelihood has a second mode in which every recorded date is wrong.
A chain that lands there has an error probability, `perror`, near 1, the
root curve collapses and the delays come out short. The default starting
values make this rare, but a user's own `init`, a wider prior or a
different data set can still reach it. R-hat does not catch it when
every chain shares the mode.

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

A `tibble` with one row per chain and event, with columns `.chain`,
`event` (`"perror"` when every event shares one value, and otherwise the
event's key as in its `perror<event>` offset), `perror` (the chain's
mean probability) and `flagged`. It is returned invisibly. `.chain` is
`NA` when the draws are a subset.

## Details

The check evaluates the error probability of each event, from the shared
`perror` and the event's offset, at one row per stratum of the fit, with
the model's formulas. It averages the probability over the rows and then
over the draws of each chain. It warns, with class
`epidisttree_wrong_mode`, when any chain averages above 0.9 for any
event, whether or not the other chains agree. The same warning comes
from [`summary()`](https://rdrr.io/r/base/summary.html) of a fit, and
from
[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md)
and the other functions that return draws. Muffle it with
[`suppressWarnings()`](https://rdrr.io/r/base/warning.html) using that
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
