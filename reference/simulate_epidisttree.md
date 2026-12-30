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
  n = nrow(data),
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
  error = NULL,
  errorscale = 3,
  errorsd = 3,
  errortheta = NULL,
  obs_date = NULL,
  date_min = start,
  entry = NULL,
  max_delay = 30,
  data = NULL,
  formula = NULL,
  values = NULL,
  data2 = NULL
)
```

## Arguments

- n:

  Number of individuals before truncation. Defaults to the rows of
  `data`.

- delays:

  A
  [`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md)
  object.

- mean, sd:

  Mean and standard deviation of each delay before truncation, for the
  families they fix: lognormal, gamma, Weibull and exponential. An
  exponential delay uses `mean` alone. Named values are matched to the
  delays by the `name` column of `delays`, and unnamed values follow the
  order of `delays`. A delay given in `dpars` is left out of named
  values and is `NA` in unnamed ones.

- dpars:

  Optional parameters of the delays, as a list named by delay with one
  named list of parameters per delay. The names are the family's
  distributional parameters in `epidist`, such as `mu`, `sigma` and `Q`
  for
  [`epidist::gengamma()`](https://epidist.epinowcast.org/reference/gengamma.html).
  The values are before any link, each one finite number. A parameter
  with an identity link can be any number and one with another link,
  such as log, is above zero. A delay is given here or by `mean` and
  `sd`, not both. This simulates any family `epidist` supports.

- family:

  The family of every delay, as in
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html),
  or the output of
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md)
  to give some delays their own or to set the error family.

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
  `NULL`, the default, uses the error family of `family`, which is
  uniform unless
  [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md)
  sets another. It stops if both are given and differ.

- errorscale, errorsd:

  Scale of the Laplace kernel and standard deviation of the normal
  kernel, in days.

- errortheta:

  Mixing weights of the error families, in the order of `error` and
  summing to one. Defaults to equal weights.

- obs_date:

  The date the line list is extracted. Defaults to the latest true date,
  so every event has happened. `Inf` is the same as `NULL`. It is one
  date for every individual.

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

- data:

  Optional data frame with one row per person, holding the covariates of
  `formula`. Its columns are kept in the line list. A `pathway` column
  sets each person's pathway, and is needed when a covariate depends on
  the pathway. An `id` column names the people.

- formula:

  Optional formula of the model, as in
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).

- values:

  Named vector of the true values of the parameters in `formula`. Leave
  it out to get an error that lists the names to copy.

- data2:

  Optional named list of the objects that terms of `formula` look up, as
  in [`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html),
  such as the matrix `A` of `(1 | gr(district, cov = A))`. The group
  effects are then drawn with that covariance.

## Value

A list of data frames. `observed`, `true` and `error` have one row per
individual in the line list, with columns `id`, `pathway` and one per
event, and the covariates of `data`. The others hold the true values
used, with the columns and labels of the matching draws, so they join to
the draws:

- `true_delays` has one row per delay, with `delay`, `delay_pathways`,
  `mean` and `sd`, as in
  [`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md).
  The mean and standard deviation are of the untruncated delay.

- `true_probs` has one row per event, with `event`, `perror`, `pmiss`
  and the parameters of an error kernel or mixture, as in
  [`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md).

- `true_pathways` has one row per pathway, with `pathway` and `prob`, as
  in
  [`epidisttree_pathway_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_pathway_draws.md).
  It is `NULL` when `data` gives the pathways.

- `true_pars`, with a `formula`, has one row per parameter, with
  `variable` and `value`, including the group effects drawn.

With a `formula` they have a row for each combination of its covariates.
[plot()](https://epidisttree.epinowcast.org/reference/plot.epidisttree_delay_draws.md)
takes `true_delays` as its `true_values`, and
[`plot_epidisttree_probs()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_probs.md)
takes `true_probs`.

## Details

To recover the true values, give the fit the same `date_min` and
`obs_date` in
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
as wrong dates fall between them. Otherwise the range is set from the
recorded dates, and `perror` is a little too low.

## Simulating from a formula

`formula` takes the formula of a fit and `values` the true value of each
of its parameters, by the names a fit gives them. A call without
`values` stops and lists every name with its meaning. Values are on the
scale of the linear predictor, so `b_pmiss_Intercept` is a log-odds.
Group effects are drawn from their standard deviations and correlations,
unless `values` gives them. Smooths and Gaussian processes are drawn in
the same way. Their coefficients depend on the data and the basis, so
compare their curves with a fit and not their coefficients.

The other arguments, such as `mean` and `sd`, give the parameters that
have no formula.

A parameter can depend on any column of `data` and, for `lroot`, on the
root date, as in the model. A delay cannot depend on a person's true
root date, as the model cannot either. Terms with
[`brms::me()`](https://paulbuerkner.com/brms/reference/me.html) and
autocorrelation terms such as `brms::ar()` are not supported.

## Examples

``` r
delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
sim <- simulate_epidisttree(
  50, delays,
  mean = c(onsetreport = 3, onsethosp = 5),
  sd = c(onsetreport = 2, onsethosp = 3),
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
sim$true_delays
#>             delay delay_pathways mean sd
#> 1 onset to report            all    3  2
#> 2   onset to hosp            all    5  3
sim$true_probs
#>    event perror pmiss
#> 1  onset   0.05   0.2
#> 2 report   0.05   0.2
#> 3   hosp   0.05   0.2

# A delay given by its parameters, here a generalised gamma
sim <- simulate_epidisttree(
  50, delays,
  mean = c(onsetreport = 3), sd = c(onsetreport = 2),
  dpars = list(onsethosp = list(mu = 1.5, sigma = 0.5, Q = 1.2)),
  family = epidisttree_family(onsethosp = epidist::gengamma()),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
)

# A delay and missing dates that differ by age, and districts that differ
people <- data.frame(
  age = rep(c("old", "young"), 25), district = rep(letters[1:5], each = 10)
)
sim <- simulate_epidisttree(
  data = people, delays = delays,
  formula = brms::bf(
    mu ~ 1, muonsethosp ~ age + (1 | district), pmiss ~ age
  ),
  values = c(
    b_muonsethosp_Intercept = 1.5, b_muonsethosp_ageyoung = -0.5,
    sd_district__muonsethosp_Intercept = 0.3,
    b_pmiss_Intercept = -2, b_pmiss_ageyoung = 1
  ),
  mean = c(onsetreport = 3), sd = c(onsetreport = 2),
  dpars = list(onsethosp = list(sigma = 0.5)),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
)
sim$true_pars
#>                                variable       value
#> 1               b_muonsethosp_Intercept  1.50000000
#> 2                b_muonsethosp_ageyoung -0.50000000
#> 3    sd_district__muonsethosp_Intercept  0.30000000
#> 4                     b_pmiss_Intercept -2.00000000
#> 5                      b_pmiss_ageyoung  1.00000000
#> 6                           b_Intercept  0.91474990
#> 7                     b_sigma_Intercept -0.50021025
#> 8            b_sigmaonsethosp_Intercept -0.69314718
#> 9                    b_perror_Intercept -2.94443898
#> 10 r_district__muonsethosp[a,Intercept]  0.12476101
#> 11 r_district__muonsethosp[b,Intercept]  0.28421028
#> 12 r_district__muonsethosp[c,Intercept]  0.03082806
#> 13 r_district__muonsethosp[d,Intercept] -0.16471800
#> 14 r_district__muonsethosp[e,Intercept] -0.27665723
```
