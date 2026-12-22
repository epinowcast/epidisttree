# epidisttree and chronofix

## 1 Introduction

This page is for users who know `chronofix` and are deciding whether to
use `epidisttree` (for a first fit, see the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.html)).

`chronofix` ([Knock and Nash 2026](#ref-chronofix)), by Ed Knock and
Rebecca Nash, estimates the delays between the events in a line list,
finds the recorded dates that are likely to be wrong and fills in
missing ones. It treats each recorded date as a mixture of right and
wrong, and `epidisttree` does the same. `epidisttree` fits this kind of
line list with two models. The *marginal model*,
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
sums over the true dates. The *latent model*,
[`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md),
samples them, as `chronofix` does.

With the settings of `chronofix`, the marginal model gives nearly the
same delays on an Ebola line list (Section [3](#chronofix-settings)).

## 2 The models side by side

![Three panels, each with a row of days for onset and one for hospital
admission, and the recorded day of each marked. Panel A has one dot in
each row, inside the recorded day where z is 0 and outside it where z
is 1. Panel B has two dots in each row, a filled one inside the recorded
day and an open one outside it. Panel C has a bar on every day, tallest
on the recorded day.](figures/chronofix-epidisttree.svg)

Figure 2.1: One person’s onset and hospital admission in each model. A:
chronofix samples one time for each event and whether its recorded date
is wrong. B: the latent model samples a time for each case, right and
wrong, and sums over the two. C: the marginal model sums over whole
days, and dates are drawn after the fit.

All three models link a person’s true dates by delays, and use each
recorded date to check the others (Figure [2.1](#fig:side-by-side)). The
`chronofix` sampler updates the true times, the error indicators and the
delay parameters in turn.

|  | `chronofix` | `epidisttree` |
|----|----|----|
| True dates | Continuous times, sampled. | Latent model: continuous times, sampled. Marginal model: whole days, summed over. |
| Whether a date is wrong | Sampled. | Summed over. |
| Sampler | Metropolis-Hastings. | Hamiltonian Monte Carlo, in Stan. |
| Wrong dates | Uniform over one range, except the true day. | Uniform over one range, including the true day. |
| Default range | 30 days either side of the recorded dates. | From the earliest day a first event could fall on to the observation time. |
| Missingness probability | Not used. | Only when events may be still to come, a pathway is unknown or a formula asks for it. |
| Events still to come | None: every event has happened. | Allowed, by right censoring. |
| Entry to the line list | Not modelled. | By any recorded date, or by one event such as admission. |
| Pathways | Known. | Known or unknown, with estimated probabilities. |
| Delays across groups | Independent or pooled. | Independent, pooled or partially pooled. |
| Covariates | Through the groups. | In a formula for any parameter. |
| Date of the first event | Flat. | A smooth curve, flat or exponential growth. |
| Delay families | Gamma and lognormal. | Also Weibull, exponential and generalised gamma. |
| Longest delay | No limit. | A maximum for each delay. |

Table 2.1: `chronofix` and `epidisttree`. Only the first row differs
between the two `epidisttree` models. {.table}

## 3 Matching chronofix in epidisttree

This code gives `epidisttree` the assumptions of `chronofix`, for a line
list whose `group` column holds each person’s group.

``` r

model_data <- as_epidist_tree_model(
  linelist, as_epidisttree_delays(delay_map),
  pathway = "group",
  obs_date = Inf,
  primary = "uniform",
  date_min = earliest_date - 30
)
fit <- epidist::epidist(
  model_data,
  formula = brms::bf(mu ~ 0 + group, shape ~ 0 + group),
  family = Gamma(link = "log")
)
```

- [`as_epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/as_epidisttree_delays.md)
  converts a `chronofix` delay map. It drops the distributions, so give
  the families again when fitting.
- `obs_date = Inf` says that every event has happened.
- `primary = "uniform"` makes every date of the first event equally
  likely.
- `date_min` starts the range of wrong dates 30 days before the earliest
  recorded date. The range ends at the latest recorded date, not 30 days
  after it.
- `0 + group` gives each group its own delay. Use `1` for a delay whose
  groups share a row of the delay map. Later delays have their own
  parameters, such as `muonsethosp`.
- The default priors differ, so set them with `prior` if you need them
  to match.

For the latent model, use
[`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md)
with the same settings.

We fitted both to 500 cases from the West African Ebola line list, with
a range that starts 15 days before the earliest date. The marginal model
with these settings and `chronofix` give nearly the same delays. The
exception is the mean of one delay that rests on 27 cases. They agree on
which dates are likely to be wrong for at least 99% of recorded dates
(see the [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.html)).

## 4 Where the models differ

### 4.1 Imputed onsets

`chronofix` has no term for when first events happen, so a missing onset
is equally likely on any day before the delays are taken into account.
This puts imputed onsets too early while cases grow and too late while
they fall. By default `epidisttree` estimates a smooth curve of first
events with the delays, which follows growth and decline. In simulations
the marginal model took 2.7 times as long to fit with the curve as with
a flat prior. The choice moves the delays little, except when cases fall
and delays are long (see the [growth-rates
article](https://epidisttree.epinowcast.org/articles/growth-rates.html)).

### 4.2 Line lists from an ongoing outbreak

During an outbreak some events have not happened yet, and people with
long delays are the ones still waiting. `chronofix` reads those events
as missing dates, which makes the delays too short. `epidisttree` takes
the date the line list was extracted, and allows each unrecorded event
to be missing or still to come (see the [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.html)).
The default is the latest recorded date, so a default fit makes this
correction.

### 4.3 Unknown outcomes

`chronofix` needs to know each person’s group, so a case with no outcome
is left out or given a group. `epidisttree` keeps the case and weighs
each pathway it could be on. With pathways for death and recovery, this
estimates the case fatality ratio (see the [cfrnow
article](https://epidisttree.epinowcast.org/articles/cfrnow.html)). In
the latent model, delays cannot yet differ by pathway when some pathways
are unknown.

### 4.4 Groups and covariates

In `chronofix` a delay is either shared by several groups or separate in
each. `epidisttree` can also partially pool it, with a formula such as
`mu ~ (1 | district)`, so that small groups borrow from the rest.
Formulas also take continuous covariates and smooths (see the articles
on [partial pooling by
district](https://epidisttree.epinowcast.org/articles/ebola-pooling.html)
and [delays over time and by
country](https://epidisttree.epinowcast.org/articles/ebola-covariates.html)).

### 4.5 Times within the day

In `chronofix` and the latent model, two delays that share an event
share its exact time. In the marginal model they share only its day by
default. This makes the standard deviations of short delays too low when
the shared event is often unrecorded, and `quad_nodes = 5` corrects it
(see the [shared events
article](https://epidisttree.epinowcast.org/articles/shared-events.html)).

### 4.6 Speed

The marginal model gives more effective samples per second than
`chronofix` at every size of line list we tried, on real and simulated
data (see the [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.html#speed)
and the [simulation
study](https://epidisttree.epinowcast.org/articles/chronofix-study.html)).

## 5 When to use each

Use `chronofix` when every event has happened, every group is known and
you want a corrected line list as a colour-coded spreadsheet, which
`epidisttree` does not write.

Use `epidisttree` when the outbreak is ongoing, some outcomes are
unknown, incidence changes while many onsets are missing, or delays
depend on covariates. Start with the marginal model. When delays have a
standard deviation of about a day or less and the events they share are
often unrecorded, use the latent model or `quad_nodes = 5`.

## References

Knock, Ed, and Rebecca Nash. 2026. *Chronofix: Probabilistic Line List
Date Correction and Delay Estimation*.
<https://github.com/epic-ic/chronofix>.
