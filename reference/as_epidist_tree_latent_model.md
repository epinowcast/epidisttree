# Prepare a line list for the latent time model

Every event of every individual has a time as a parameter, whether its
date is recorded or not, and the likelihood has no sum over days, nodes
or the root window. A recorded date puts the time in its day, `date + u`
with `u` in the unit interval. A date known to a range of days puts it
in the range. An unrecorded event has a time after its parent, within
the longest delay. It either happened before the observation date and
was missed, or has not happened yet, and each case has its own time
bounded to its range. A recorded date that may be wrong has a second
time over the whole range that its parent and the observation date
allow. The right or wrong state of each date, and the missed or not yet
happened state of each unrecorded event, is a discrete indicator. Stan
cannot sample discrete parameters, so it is the only quantity that is
summed out, as the log of a sum over its two cases. The model is that of
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
with the times of every event sampled in place of summed out. Each
individual is conditioned on being in the line list, as in
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).
The probability of that is computed here at `quad_nodes` nodes within
each day, and in that model from the daily delay pmfs, whatever its
`quad_nodes`. Each delay's probability of ending on each day after a
node is exact, so the nodes only place an event within its day. Without
an observation date every event has happened, and both use the
probabilities of a missing date only. The root time has the density of
the root prior.

## Usage

``` r
as_epidist_tree_latent_model(data, ...)

# Default S3 method
as_epidist_tree_latent_model(data, ...)

# S3 method for class 'data.frame'
as_epidist_tree_latent_model(
  data,
  delays,
  primary = c("curve", "uniform", "expgrowth"),
  quad_nodes = 5L,
  ...
)
```

## Arguments

- data:

  A data frame with one row per individual.

- ...:

  Arguments passed to the method for `data`. The method for a data frame
  passes them to
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

- delays:

  A
  [`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md)
  object.

- primary:

  The root prior, `"curve"` (the default), `"uniform"` or `"expgrowth"`,
  as in
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

- quad_nodes:

  Gauss-Legendre nodes a day for the probability of being in the line
  list, 2 or more.

## Value

An `epidist_tree_latent_model`, which is an `epidist_tree_model`.

## Details

Each time is sampled as the logit of its position in its range, divided
by the square root of the number of individuals. More individuals narrow
the posterior of the delay parameters but not of the times, so this puts
both on a similar scale and shortens warm-up. It does not change the
model. Reading the time of a single event, from `edt_zu` or `edt_zw`,
can need longer chains than the delay parameters do.

The times start in the middle of their ranges, also when an `init` given
as a list or a function leaves them out. With `init = "random"` or a
number, random starts for the times get more extreme with more
individuals and can stop the fit, so use the default starts or a small
number such as `0.1`.

The model takes the arguments of
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

[`brms::log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html)
and [`loo::loo()`](https://mc-stan.org/loo/reference/loo.html) of a fit
use the 5-node marginal likelihood of the rows, whatever `quad_nodes`
is. That includes its probability of being in the line list from the
daily delay pmfs. The draws of dates use 5 nodes too.
`posterior_predict()` and `posterior_epred()` are not supported.

`max_delay` cuts the time between two events here, and the number of
days between their dates in
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).
Two dates `max_delay` days apart can therefore both be right here, so
the message about recorded delays counts only those longer than
`max_delay`.

## See also

Other epidisttree_model:
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
[`assert_epidist.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/assert_epidist.epidist_tree_model.md),
[`epidist_family_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_family_model.epidist_tree_model.md),
[`epidist_fit_args.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_fit_args.epidist_tree_model.md),
[`epidist_formula_model.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_formula_model.epidist_tree_model.md),
[`epidist_model_prior.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_model_prior.epidist_tree_model.md),
[`epidist_newdata.epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/epidist_newdata.epidist_tree_model.md),
[`epidist_stancode.epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/epidist_stancode.epidist_tree_model.md),
[`epidist_transform_data_model.epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/epidist_transform_data_model.epidist_tree_model.md),
[`epidisttree-kfold`](https://epidisttree.epinowcast.org/reference/epidisttree-kfold.md),
[`epidisttree-loo`](https://epidisttree.epinowcast.org/reference/epidisttree-loo.md),
[`epidisttree-model`](https://epidisttree.epinowcast.org/reference/epidisttree-model.md),
[`is_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_latent_model.md),
[`is_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_model.md),
[`new_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_latent_model.md),
[`new_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_model.md),
[`summary.epidist_fit()`](https://epidisttree.epinowcast.org/reference/summary.epidist_fit.md)

## Examples

``` r
delays <- epidisttree_delays("onset", "report")
ll <- data.frame(
  onset = as.Date(c("2025-01-01", "2025-01-03")),
  report = as.Date(c("2025-01-04", "2025-01-06"))
)
as_epidist_tree_latent_model(ll, delays, max_delay = 10)
#> Starting the root window and the range of wrong dates on 2025-01-01, the
#> earliest day a root can fall on.
#> ℹ Give `date_min` to start it on another day.
#> # A tibble: 2 × 19
#>   .anchor    .obs_date  edt_pathway edt_tobs edt_tcens edt_tref edt_win edt_ewin
#>   <date>     <date>           <int>    <int>     <int>    <int>   <int>    <int>
#> 1 2025-01-01 2025-01-06           1        5         5        0       6        6
#> 2 2025-01-03 2025-01-06           1        3         3       -2       6        6
#> # ℹ 11 more variables: root_day <int>, edt_d1 <int>, edt_u1 <int>,
#> #   edt_d2 <int>, edt_u2 <int>, edt_stratum <int>, edt_curve <int>, y <int>,
#> #   n <dbl>, edt_paths <int>, edt_unit <int>
```
