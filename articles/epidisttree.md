# Getting started with epidisttree

Line lists record several dates for each person, such as symptom onset,
report, hospital admission and death. Some of these dates are missing
and some are wrong. During an outbreak, some events have not happened by
the extraction date, so delays into them are cut off (*right
censoring*), and people whose entry event is after it are left out
(*right truncation*). `epidisttree` estimates the delays between events
while allowing for all three. It also gives the probability that each
recorded date is wrong and a posterior for every true date.

The [Ebola case
study](https://epidisttree.epinowcast.org/articles/ebola.html) compares
it with `chronofix` ([Knock and Nash 2026](#ref-chronofix)). It is
fitted as an `epidist` ([Howes et al. 2026](#ref-epidist)) model with
`brms` ([Bürkner 2017](#ref-brms)), so every delay, the error
probability and the missingness probability can take a `brms` formula.
For related packages, see the
[README](https://epidisttree.epinowcast.org/#related-packages).

This vignette is for anyone fitting `epidisttree` for the first time. It
simulates a line list, fits the model and checks the estimates against
the truth. The [model
schematic](https://epidisttree.epinowcast.org/articles/model.html#overview)
shows these pieces for one person, and
[`vignette("model")`](https://epidisttree.epinowcast.org/articles/model.md)
gives the maths.

You will need:

- `epidisttree`, `epidist`, `ggplot2`, `ggdist`, `dplyr` and `tidyr`
  installed;
- a few minutes for the model to fit.

Code

``` r

library(epidisttree)
library(epidist)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggdist)
set.seed(101)
```

## 1 Specify the delays

We consider two *pathways*, the sets of events a person can have. In the
community pathway people have an onset and a report. In the hospital
pathway they also have a hospital admission and a death. Each row of
[`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md)
is a delay between two events, with the pathways it applies to.

Code

``` r

delays <- epidisttree_delays(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death"),
  pathway = list(c("community", "hospital"), "hospital", "hospital")
)
delays |>
  select(from, to, name)
#>    from     to        name
#> 1 onset report onsetreport
#> 2 onset   hosp   onsethosp
#> 3  hosp  death   hospdeath
```

The onset to report delay applies to both pathways and has one set of
parameters. If it differed between pathways we would say so in its
formula, for example `mu ~ pathway`.

## 2 Simulate a line list

We simulate a line list whose dates can be wrong or missing, and whose
later events are cut off by the extraction date.
[`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md)
draws true event dates and then records them with errors and missing
dates. Each date is missing with probability 0.2 and wrong with
probability 0.05. A wrong date is uniform over the outbreak. The line
list is extracted on 1 March, so some events have not happened yet.

Code

``` r

truth <- data.frame(
  delay = c("onset to report", "onset to hosp", "hosp to death"),
  mean = c(3, 4, 8),
  sd = c(2, 2, 4),
  stringsAsFactors = FALSE
)
sim <- simulate_epidisttree(
  300, delays,
  mean = pull(truth, mean), sd = pull(truth, sd),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
  pgrowth = 0.02, pmiss = 0.2, perror = 0.05,
  obs_date = as.Date("2025-03-01"), max_delay = 25
)
head(sim$observed)
#>   id   pathway      onset       hosp     report death
#> 1  1  hospital 2025-02-14       <NA> 2025-02-18  <NA>
#> 2  2  hospital       <NA> 2025-01-08       <NA>  <NA>
#> 3  3 community 2025-01-26       <NA> 2025-01-28  <NA>
#> 4  4  hospital 2025-01-30       <NA> 2025-02-03  <NA>
#> 5  5  hospital 2025-02-20       <NA> 2025-02-24  <NA>
#> 6  6 community 2025-02-18       <NA> 2025-02-20  <NA>
```

Some dates are missing and, in the hospital pathway, some later events
have not happened by 1 March. The simulation also returns the true dates
and which recorded dates are wrong.

Code

``` r

events <- c("onset", "report", "hosp", "death")
sim$error |>
  select(all_of(events)) |>
  colSums(na.rm = TRUE)
#>  onset report   hosp  death
#>      8      9      8      6
```

31 of the 626 recorded dates are wrong, about one in twenty as
simulated.

## 3 Prepare the data

[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
converts the line list into an `epidist` model object. We give the
pathway column, the date the line list was extracted and `date_min`, the
first day a wrong date can fall on. The model spreads wrong dates
uniformly from `date_min` to the observation time. Its default, the
earliest recorded date less the longest path of maximum delays, is wider
than the range this simulation draws wrong dates from. In the
[growth-rates
article](https://epidisttree.epinowcast.org/articles/growth-rates.html#the-range-of-wrong-dates)
the default range gave the same estimates.

The model reads an unrecorded event as either missing or not yet
happened, which corrects right censoring. Give `obs_date` if you know
when the line list was extracted, otherwise it is the latest recorded
date. It can also name a column of per-row extraction dates. Use
`obs_date = Inf` to fit without right censoring or truncation, so that
unrecorded dates are missing only.

Code

``` r

data <- as_epidist_tree_model(
  sim$observed, delays,
  pathway = "pathway",
  obs_date = as.Date("2025-03-01"), date_min = as.Date("2025-01-01"),
  id = "id"
)
```

By default each delay gets its own `max_delay`, set from its recorded
delays as
[`?as_epidist_tree_model`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
describes, and a message reports each value. Here the defaults are 15
days for onset to report, 15 days for onset to hosp and 30 days for hosp
to death. Give one number for every delay, or a vector named by delay.
Setting a value lower makes the fit faster, but delays longer than it
less one day are then read as wrong dates.

By default the date of each person’s first event follows a smooth curve
over time, estimated with the delays. The [model
vignette](https://epidisttree.epinowcast.org/articles/model.html#root)
explains the curve and how to make it more flexible.

This curve sets where missing onsets are imputed. A *flat prior* makes
every onset day equally likely instead. In the simulations of the
[growth-rates
article](https://epidisttree.epinowcast.org/articles/growth-rates.html),
a flat prior gave delays similar to the curve, except in a decline with
long delays, and fitted faster. Its imputed onsets were too late where
incidence fell, most with long delays. If you only need the delays and
every event in the line list has happened, use a flat prior with
`primary = "uniform"`.

Individuals with the same pathway, relative dates and covariates are
aggregated into one row with a weight. This speeds up the fit and has no
effect on the likelihood.

## 4 Fit the model

We fit with
[`epidist()`](https://epidist.epinowcast.org/reference/epidist.html).
Its family is shared by every delay, so every delay here is lognormal.
[`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md)
gives some delays a different family. Every distributional parameter
defaults to an intercept, so `mu ~ 1` is enough here. We use the default
`rstan` backend of `brms`, which needs no further setup.

We run two short chains to keep this article quick. For an analysis, run
more chains and iterations, and check the diagnostics.

Code

``` r

fit <- epidist(
  data,
  formula = mu ~ 1,
  family = lognormal(),
  chains = 2, cores = 2, iter = 1000, refresh = 0
)
```

`backend = "cmdstanr"` also gives `cmdstanr`’s other algorithms, such as
`algorithm = "pathfinder"`. It needs CmdStan, as described in the
[README](https://epidisttree.epinowcast.org/#installation). Either
backend can thread within chains with `threads = brms::threading()`.

Code

``` r

fit$family$dpars
#>  [1] "mu"             "sigma"          "muonsethosp"    "sigmaonsethosp"
#>  [5] "muhospdeath"    "sigmahospdeath" "perror"         "pmiss"
#>  [9] "perroronset"    "perrorhosp"     "perrorreport"   "perrordeath"
#> [13] "pmissonset"     "pmisshosp"      "pmissreport"    "pmissdeath"
#> [17] "ppathhospital"  "lroot"
epidist_diagnostics(fit)
#> # A tibble: 1 × 8
#>    time samples max_rhat divergent_transitions per_divergent_transitions
#>   <dbl>   <dbl>    <dbl>                 <dbl>                     <dbl>
#> 1  47.1    1000     1.01                     0                         0
#> # ℹ 3 more variables: max_treedepth <dbl>, no_at_max_treedepth <int>,
#> #   per_at_max_treedepth <dbl>
```

The parameters of the second and third delays are suffixed with their
names, `onsethosp` and `hospdeath`. The largest R-hat is close to one,
so the chains agree.

## 5 Delays

This section compares the estimated delays and the error and missingness
probabilities with the values used to simulate the data.
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md)
gives draws of each delay’s parameters, mean and standard deviation. The
means and standard deviations come from
[`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html),
as for other `epidist` models.

Code

``` r

draws <- epidisttree_delay_summary_draws(fit)
```

The draws have [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
and
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
methods, which draw each delay with `epidist`’s [plot of delay
draws](https://epidist.epinowcast.org/reference/plot.epidist_delay_draws.html)
in a panel of its own. `type = "delay"` plots each delay’s continuous
density, before daily censoring. Figure [5.1](#fig:delay-plot) compares
them with the delays used to simulate the data.

Code

``` r

plot(draws, type = "delay", true_values = truth)
```

![Posterior density of each continuous delay, with its median and 90%
credible interval. The dashed lines show the delays used to simulate the
data.](figures/epidisttree-delay-plot-1.png)

Figure 5.1: Posterior density of each continuous delay, with its median
and 90% credible interval. The dashed lines show the delays used to
simulate the data.

The 90% interval of the mean covers the true mean for 3 of the 3 delays
(Figure [5.1](#fig:delay-plot)). For hospitalisation to death the mean
is 7.8 (90% interval 7.1 to 8.8) days, against a true 8, so the interval
covers the truth.

The draws are in the long format of `tidybayes`, with `.chain`,
`.iteration` and `.draw` columns. So `ggdist` and `tidybayes` summaries
work on them directly.

Code

``` r

draws |>
  group_by(delay) |>
  median_qi(mean, sd)
#> # A tibble: 3 × 10
#>   delay         mean mean.lower mean.upper    sd sd.lower sd.upper .width .point
#>   <chr>        <dbl>      <dbl>      <dbl> <dbl>    <dbl>    <dbl>  <dbl> <chr>
#> 1 hosp to dea…  7.80       6.93       8.93  3.70     2.84     5.21   0.95 median
#> 2 onset to ho…  4.37       3.88       5.06  2.28     1.75     3.23   0.95 median
#> 3 onset to re…  3.26       2.90       3.82  2.39     1.88     3.32   0.95 median
#> # ℹ 1 more variable: .interval <chr>
```

[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md)
gives draws of the error and missingness probabilities.
[`plot_epidisttree_probs()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_probs.md)
shows their 50% and 90% credible intervals with `ggdist`. Figure
[5.2](#fig:prob-plot) compares them with the values used to simulate the
data.

Code

``` r

probs <- epidisttree_prob_draws(fit)
truth_probs <- c(
  perror = 0.05,
  pmiss = 0.2
)
plot_epidisttree_probs(probs, true_values = truth_probs)
```

![Posterior median and 50% and 90% credible intervals of the probability
that a recorded date is wrong and that a date is missing. The hollow
points show the values used to simulate the
data.](figures/epidisttree-prob-plot-1.png)

Figure 5.2: Posterior median and 50% and 90% credible intervals of the
probability that a recorded date is wrong and that a date is missing.
The hollow points show the values used to simulate the data.

The probability that a recorded date is wrong is 0.041 (90% interval
0.027 to 0.057), against a true 0.05, so the interval covers the truth
(Figure [5.2](#fig:prob-plot)). To let these probabilities differ by
event or covariate, or to put wrong dates near the true date, see the
[missing and wrong dates
article](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.html).

## 6 Correct the dates

This section estimates each person’s true dates, checks the error flags
against the simulated errors and draws imputed line lists.
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md)
samples each person’s true dates for a set of posterior draws. It
returns one row per person, event and draw, with the sampled true date
and whether the recorded date is wrong in that draw. We summarise the
draws afterwards, here as the probability each recorded date is wrong
and the posterior median and 95% interval of each true date.

Code

``` r

draws <- epidisttree_date_draws(fit, data, ndraws = 100)
dates <- draws |>
  group_by(id, event, recorded) |>
  summarise(
    p_error = mean(error),
    estimate = median(date),
    lower = quantile(date, 0.025, type = 1),
    upper = quantile(date, 0.975, type = 1),
    .groups = "drop"
  )
head(dates)
```

We can check the flags against the errors we simulated.

Click to expand for code to match the flags with the simulated errors

Code

``` r

sim_err <- sim$error |>
  select(id, onset, report, hosp, death) |>
  pivot_longer(-id, names_to = "event", values_to = "error")
check <- dates |>
  inner_join(sim_err, by = c("id", "event")) |>
  filter(!is.na(recorded)) |>
  summarise(
    errors = sum(error),
    found = sum(p_error >= 0.5 & error),
    correct = sum(!error),
    false_flags = sum(p_error >= 0.5 & !error)
  )
```

Of the 31 simulated errors, 13 are flagged with an error probability of
at least 0.5. So are 3 of the 595 correct dates. Errors that land close
to the true date are hard to detect, as they fit the delays almost as
well.

[`plot_epidisttree_dates()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_dates.md)
summarises the draws and plots the corrected dates of people with a
likely error. A likely error has a posterior error probability of at
least 0.5. *Not yet happened* marks unrecorded events that probably had
not happened by the observation time, rather than being missing. Figure
[6.1](#fig:dates-plot) shows each likely error moved to its estimate,
alongside the person’s other dates.

Code

``` r

plot_epidisttree_dates(draws, obs_date = as.Date("2025-03-01"))
```

![Dates of people with a likely error. Grey crosses are likely wrong
recorded dates, with arrows to their estimates. Estimates and imputed
dates have thin 95% intervals. Open triangles mark events that have
probably not happened by the observation time, the dashed
line.](figures/epidisttree-dates-plot-1.png)

Figure 6.1: Dates of people with a likely error. Grey crosses are likely
wrong recorded dates, with arrows to their estimates. Estimates and
imputed dates have thin 95% intervals. Open triangles mark events that
have probably not happened by the observation time, the dashed line.

Figure [6.1](#fig:dates-plot) shows the 16 people with at least one
likely error.

[`epidisttree_linelist()`](https://epidisttree.epinowcast.org/reference/epidisttree_linelist.md)
returns `m` imputed line lists, each a joint posterior draw of every
person’s true dates. Figure [6.2](#fig:linelist) shows one person’s
dates across the imputations.

Code

``` r

m <- 10
imputed <- epidisttree_linelist(fit, data, m = m)
```

Click to expand for code to plot one person’s imputed dates

Code

``` r

person <- imputed |>
  filter(id == first(id)) |>
  pivot_longer(
    c(onset, report, hosp, death),
    names_to = "event", values_to = "date"
  )
p_linelist <- ggplot(person, aes(x = date, y = .imputation, colour = event)) +
  geom_point(na.rm = TRUE) +
  labs(x = "Date", y = "Imputation", colour = "Event")
```

Code

``` r

p_linelist
```

![One person's imputed dates in each of 10 imputed line
lists.](figures/epidisttree-linelist-1.png)

Figure 6.2: One person’s imputed dates in each of 10 imputed line lists.

2 of this person’s 4 events have the same date in all 10 imputations,
and the others vary (Figure [6.2](#fig:linelist)).

There is no single corrected line list. Run your analysis on each
imputation and pool the results, for example with Rubin’s rules as in
`mice::pool()`.

## 7 Check the model

This section replicates the line list from the fit and compares its
delays and recorded shares with the line list.
[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md)
replicates every person’s recorded dates for a set of posterior draws.
It is the line list version of
[`tidybayes::add_predicted_draws()`](https://mjskay.github.io/tidybayes/reference/add_predicted_draws.html),
which `epidist` uses for [posterior predictive
checks](https://epidist.epinowcast.org/articles/faq.html#how-can-i-perform-posterior-predictive-checks).
Replicated dates can be missing, wrong or not yet happened, so comparing
them with the line list checks the whole model.

Code

``` r

pred <- epidisttree_predicted_draws(fit, ndraws = 50)
```

Each row is one person, event and draw, with the `recorded` date and its
replicate `.prediction`.

Click to expand for code to plot the checks

Code

``` r

recorded <- filter(pred, .draw == min(.draw))
compare <- function(rep, obs) {
  return(bind_rows(Replicated = rep, Recorded = obs, .id = "data"))
}

delay_days <- function(x, date) {
  out <- x |>
    select(id, .draw, event, date = {{ date }}) |>
    pivot_wider(names_from = event, values_from = date) |>
    transmute(
      .draw,
      `onset to report` = report - onset,
      `onset to hosp` = hosp - onset,
      `hosp to death` = death - hosp
    ) |>
    pivot_longer(
      -.draw,
      names_to = "delay", values_to = "days", values_drop_na = TRUE
    ) |>
    mutate(days = as.numeric(days), delay = factor(delay, unique(delay)))
  return(out)
}
check_delays <- compare(
  delay_days(pred, .prediction), delay_days(recorded, recorded)
)
p_delays_check <- ggplot(
  check_delays,
  aes(x = days, colour = data, group = interaction(data, .draw))
) +
  geom_freqpoly(
    aes(y = after_stat(density)),
    data = filter(check_delays, data == "Replicated"),
    binwidth = 1, alpha = 0.2
  ) +
  geom_freqpoly(
    aes(y = after_stat(density)),
    data = filter(check_delays, data == "Recorded"),
    binwidth = 1, linewidth = 1
  ) +
  facet_wrap(vars(delay), scales = "free_y") +
  coord_cartesian(xlim = c(-5, 30)) +
  labs(x = "Days between recorded dates", y = "Density", colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()

share_recorded <- function(x, date) {
  out <- x |>
    group_by(event, .draw) |>
    summarise(share = mean(!is.na({{ date }})), .groups = "drop")
  return(out)
}
check_missing <- compare(
  share_recorded(pred, .prediction), share_recorded(recorded, recorded)
)
p_missing_check <- ggplot(check_missing, aes(x = share, y = event)) +
  stat_pointinterval(
    aes(colour = data),
    data = filter(check_missing, data == "Replicated")
  ) +
  geom_point(
    aes(colour = data),
    data = filter(check_missing, data == "Recorded"),
    shape = 4, size = 3, stroke = 1.5
  ) +
  scale_y_discrete(limits = rev(c("onset", "report", "hosp", "death"))) +
  labs(x = "Share of dates recorded", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_delays_check
```

![Days between each pair of recorded dates in the line list (thick line)
and in 50 replicated line lists (thin lines). Wrong dates give the
tails, which are cut off beyond 30
days.](figures/epidisttree-delays-check-1.png)

Figure 7.1: Days between each pair of recorded dates in the line list
(thick line) and in 50 replicated line lists (thin lines). Wrong dates
give the tails, which are cut off beyond 30 days.

The median recorded delay from hospitalisation to death is 6 days, and
the replicates give 6 to 8 days (90% interval), so the recorded median
lies inside the replicates (Figure [7.1](#fig:delays-check)).

Code

``` r

p_missing_check
```

![Share of each event's dates that are recorded, among people whose
pathway includes it. Crosses show the line list and intervals the 50
replicates.](figures/epidisttree-missing-check-1.png)

Figure 7.2: Share of each event’s dates that are recorded, among people
whose pathway includes it. Crosses show the line list and intervals the
50 replicates.

Later events are recorded less often because some have not happened by 1
March (Figure [7.2](#fig:missing-check)). Deaths are recorded for 59% of
people in the hospital pathway, and the replicates give 50% to 61% (90%
interval), so the recorded share lies inside the replicates.

## 8 Learning more

- See
  [`vignette("model")`](https://epidisttree.epinowcast.org/articles/model.md)
  for the likelihood.
- Any distributional parameter takes a `brms` formula, for example
  `brms::bf(mu ~ 1, perror ~ site, muhospdeath ~ age)`.
- Every event shares one error and one missingness probability by
  default. Name an event’s offset in the formula to let it differ, for
  example `brms::bf(mu ~ 1, pmissdeath ~ 1)`.
- For a line list defined by a later event, such as hospital admission,
  give that event as `entry` in
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).
- See the [Ebola case
  study](https://epidisttree.epinowcast.org/articles/ebola.html) for a
  fit to real data.
- See the [real-time
  article](https://epidisttree.epinowcast.org/articles/real-time.html)
  for fits to the data available at each date of a simulated outbreak,
  with and without the right censoring and truncation adjustment.

### References

Bürkner, Paul-Christian. 2017. “brms: An R Package for Bayesian
Multilevel Models Using Stan.” *Journal of Statistical Software* 80 (1):
1–28. <https://doi.org/10.18637/jss.v080.i01>.

Howes, Adam, Sang Woo Park, and Sam Abbott. 2026. *Epidist: Estimate
Epidemiological Delay Distributions with ’Brms’*.
<https://doi.org/10.5281/zenodo.14213017>.

Knock, Ed, and Rebecca Nash. 2026. *Chronofix: Probabilistic Line List
Date Correction and Delay Estimation*.
<https://github.com/epic-ic/chronofix>.
