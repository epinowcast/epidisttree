# Simulate a multi-event line list with errors, missingness, censoring and truncation

Simulates true event dates on the delay trees of `delays`, then records
them as `chronofix` does. Each event has one continuous time and its
date is the day it falls on. The root is uniform within its day, or
follows
[`primarycensored::rexpgrowth()`](https://primarycensored.epinowcast.org/reference/expgrowth.html)
at rate `pgrowth`. Each child is its parent's time plus a continuous
delay, so the delays into and out of a middle event share its time
within the day. The daily delay between two events is truncated at
`max_delay`. Each date that has happened by `obs_date` is missing with
probability `pmiss` and otherwise wrong with probability `perror`. A
wrong date is drawn from the error family `error`, as in
[`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md),
between `date_min` and `obs_date`. As in the model, a uniform wrong date
may be the true date, and a kernel moves a date by up to the distance it
extends. Events after `obs_date` have not happened yet and are not
recorded. Individuals whose root event is after `obs_date`, or who have
no recorded date, are not in the line list. With an `entry` event, only
individuals whose entry event is on or before `obs_date` are in the line
list.

## Usage

``` r
simulate_epidisttree(
  n,
  delays,
  mean = NULL,
  sd = NULL,
  dpars = NULL,
  family = brms::lognormal(),
  start,
  end,
  pgrowth = 0,
  pathway_probs = NULL,
  pmiss = 0.2,
  perror = 0.05,
  error = "uniform",
  errorscale = 3,
  errorsd = 3,
  errortheta = NULL,
  obs_date = NULL,
  date_min = start,
  entry = NULL,
  max_delay = 30
)
```

## Arguments

- n:

  Number of individuals before truncation.

- delays:

  A
  [`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md)
  object.

- mean, sd:

  Mean and standard deviation of each delay, for the families they fix:
  lognormal, gamma, Weibull and exponential. A delay given in `dpars`
  can have `NA`.

- dpars:

  Optional parameters of the delays, as a list named by delay with one
  named list of parameters per delay. The names are the family's
  distributional parameters in `epidist`, such as `mu`, `sigma` and `Q`
  for
  [`epidist::gengamma()`](https://epidist.epinowcast.org/reference/gengamma.html).
  The values are before any link, each one finite number. A parameter
  with an identity link can be any number and one with another link,
  such as log, is above zero. A delay named here ignores `mean` and
  `sd`, so this simulates any family `epidist` supports.

- family:

  The family of every delay, as in
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html),
  or the output of
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md)
  to give some delays their own.

- start, end:

  First and last possible dates of the root event.

- pgrowth:

  Daily exponential growth rate of root events. It is also the growth
  rate of the root event within its day, as with `primary = "expgrowth"`
  in
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).

- pathway_probs:

  Probabilities of each pathway in `delays`. Named probabilities are
  matched to the pathways by name, and every pathway needs one. Unnamed
  probabilities follow the order of the pathways in `delays`. Defaults
  to equal probabilities.

- pmiss, perror:

  Probability a date is missing, and that a recorded date is wrong, as
  in the model. Each is one probability shared by every event, or one
  per event, named by event or in the event order of `delays`.

- error:

  The error family, or several for a mixture, as in
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md).

- errorscale, errorsd:

  Scale of the Laplace kernel and standard deviation of the normal
  kernel, in days.

- errortheta:

  Mixing weights of the error families, in the order of `error` and
  summing to one. Defaults to equal weights.

- obs_date:

  The date the line list is extracted. Defaults to the latest true date,
  so every event has happened. `Inf` is the same as `NULL`.

- date_min:

  Earliest date an erroneous date can take. Defaults to `start`.

- entry:

  Optional name of the event that puts an individual in the line list,
  such as hospital admission. It must be in every pathway. `NULL` uses
  the root event.

- max_delay:

  Maximum length of each delay in days, one number or one per delay
  named by delay, as in
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).
  Delays are truncated to `0` to `max_delay - 1` days. `Inf` leaves a
  delay untruncated, for every delay or for some.

## Value

A list of data frames `observed`, `true` and `error`, one row per
individual in the line list, with columns `id`, `pathway` and one per
event.

## Examples

``` r
delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
sim <- simulate_epidisttree(
  50, delays,
  mean = c(3, 5), sd = c(2, 3),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
  obs_date = as.Date("2025-02-20")
)
head(sim$observed)
#>   id pathway      onset     report       hosp
#> 1  1     all 2025-02-16       <NA> 2025-02-19
#> 2  2     all 2025-01-18       <NA> 2025-01-21
#> 3  3     all 2025-02-14 2025-02-17 2025-02-17
#> 4  4     all 2025-01-10 2025-01-17 2025-01-16
#> 5  5     all       <NA>       <NA> 2025-02-19
#> 6  6     all 2025-01-10 2025-01-12 2025-01-11

# A delay given by its parameters, here a generalised gamma
sim <- simulate_epidisttree(
  50, delays,
  mean = c(3, NA), sd = c(2, NA),
  dpars = list(onsethosp = list(mu = 1.5, sigma = 0.5, Q = 1.2)),
  family = epidisttree_family(onsethosp = epidist::gengamma()),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
)
```
