# Getting started with epidisttree

Line lists record several dates for each person, such as symptom onset,
report, hospital admission and death. Some of these dates are missing
and some are wrong. During an outbreak, some events have not happened by
the extraction date, so delays into them are cut off (*right
censoring*), and people who would enter the line list after it are left
out (*right truncation*). `epidisttree` estimates the delays between
events while allowing for all three (see the [model
schematic](https://epidisttree.epinowcast.org/articles/model.html#overview)).
It also gives the probability that each recorded date is wrong and a
posterior for every true date.

This vignette is for anyone fitting `epidisttree` for the first time. It
simulates a line list, fits the model and checks the estimates against
the truth.

You will need:

- `epidisttree`, `epidist`, `ggplot2`, `ggdist`, `dplyr` and `tidyr`
  installed;
- about 15 minutes for the model to compile and fit.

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
parameters. If it differed between pathways we would give it a formula,
for example `mu ~ pathway`.

## 2 Simulate a line list

We simulate a line list whose dates can be wrong or missing, and whose
later events are cut off by the extraction date.
[`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md)
draws true event dates and then records them with errors and missing
dates.

Code

``` r

obs_date <- as.Date("2025-03-01")
sim <- simulate_epidisttree(
  2000, delays,
  mean = c(onsetreport = 3, onsethosp = 4, hospdeath = 8),
  sd = c(onsetreport = 2, onsethosp = 2, hospdeath = 4),
  start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
  pgrowth = 0.02, pmiss = 0.2, perror = 0.05,
  obs_date = obs_date, max_delay = 25
)
head(sim$observed)
#>   id   pathway      onset       hosp     report      death
#> 1  1 community 2025-02-14       <NA> 2025-02-17       <NA>
#> 2  2 community 2025-02-28       <NA> 2025-03-01       <NA>
#> 3  3  hospital 2025-01-26 2025-02-20 2025-01-29 2025-02-06
#> 4  4  hospital 2025-01-30 2025-02-03       <NA> 2025-02-11
#> 5  5  hospital       <NA> 2025-02-23       <NA>       <NA>
#> 6  6 community 2025-02-18       <NA> 2025-02-21       <NA>
```

Each date is missing with probability 0.2 and wrong with probability
0.05. We draw each wrong date uniformly over the outbreak. The line list
is extracted on 1 March, so some events have not happened yet. We
simulate lognormal delays, but
[`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.html)
supports any family that `epidist` supports.
[`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.html)
sets a different family for each delay. Give
[`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md)
a `formula` and the true `values` of its parameters to simulate from the
model you want to fit.

The simulation also returns the true dates and which recorded dates are
wrong.

Code

``` r

events <- c("onset", "report", "hosp", "death")
sim$error |>
  select(all_of(events)) |>
  colSums(na.rm = TRUE)
#>  onset report   hosp  death
#>     97     67     32     30
```

226 of the 4365 recorded dates are wrong, about one in twenty as
simulated.

## 3 Prepare the data

[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
converts the line list into an `epidist` model object. We give the
pathway column, the date the line list was extracted (`obs_date`) and
`date_min`, the first day a wrong date can fall on.

Code

``` r

data <- as_epidist_tree_model(
  sim$observed, delays,
  pathway = "pathway",
  obs_date = obs_date, date_min = as.Date("2025-01-01"),
  id = "id"
)
```

By default we assume that a wrong date is equally likely to fall on any
day from `date_min` to `obs_date`. We also assume that the date of each
person’s first event follows a smooth curve over time, which is
estimated with the delays. By default this curve can follow two waves,
and an outbreak with more may need a [more flexible
curve](https://epidisttree.epinowcast.org/articles/model.html#root).
Each delay has a longest possible value, `max_delay`, set by default
from its recorded delays. Here these are 15 days for onset to report, 21
days for onset to hosp and 27 days for hosp to death.

To read more:

- [`?as_epidist_tree_model`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
  for `date_min` and `max_delay`;
- the [real-time
  article](https://epidisttree.epinowcast.org/articles/real-time.html)
  for how `obs_date` handles events that have not happened yet;
- the [model
  vignette](https://epidisttree.epinowcast.org/articles/model.html#root)
  for the curve and how to change it;
- the [growth-rates
  article](https://epidisttree.epinowcast.org/articles/growth-rates.html)
  for when a flat prior in place of the curve gives the same delays.

## 4 Fit the model

The fit estimates every delay, and the probabilities that a date is
missing or wrong, at the same time.

Code

``` r

fit <- epidist(
  data,
  formula = mu ~ 1,
  family = lognormal(),
  chains = 2, cores = 2, refresh = 0
)
```

We fit lognormal delays, with an intercept for each parameter
(`mu ~ 1`). We run two chains to keep this vignette quick. For an
analysis, run more chains.

To read more:

- [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.html)
  to give each delay its own family;
- the [README](https://epidisttree.epinowcast.org/#installation) for the
  `cmdstanr` backend, which needs CmdStan;
- [`brms::threading()`](https://paulbuerkner.com/brms/reference/threading.html)
  to run each chain on several cores.

We then check that the chains agree.

Code

``` r

summary(fit)
#>  Family: tree
#>   Links: mu = identity; lroot = identity; sigma = log; muonsethosp = identity; sigmaonsethosp = log; muhospdeath = identity; sigmahospdeath = log; perror = logit; pmiss = logit
#> Formula: y | vreal(n) + vint(...) ~ 1
#>          lroot ~ s(root_day, k = 8, fx = TRUE)
#>          sigma ~ 1
#>          muonsethosp ~ 1
#>          sigmaonsethosp ~ 1
#>          muhospdeath ~ 1
#>          sigmahospdeath ~ 1
#>          perror ~ 1
#>          pmiss ~ 1
#>    Data: transformed_data (Number of observations: 1358)
#>   Draws: 2 chains, each with iter = 2000; warmup = 1000; thin = 1;
#>          total post-warmup draws = 2000
#>
#> Regression Coefficients:
#>                          Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS
#> Intercept                    0.94      0.02     0.90     0.98 1.00     2813
#> sigma_Intercept             -0.48      0.03    -0.53    -0.42 1.00     3536
#> muonsethosp_Intercept        1.27      0.02     1.22     1.31 1.00     3438
#> sigmaonsethosp_Intercept    -0.72      0.04    -0.79    -0.64 1.00     4065
#> muhospdeath_Intercept        1.96      0.02     1.92     2.00 1.00     4490
#> sigmahospdeath_Intercept    -0.80      0.04    -0.87    -0.72 1.00     3818
#> perror_Intercept            -2.90      0.08    -3.06    -2.73 1.00     3569
#> pmiss_Intercept             -1.41      0.04    -1.49    -1.34 1.00     3584
#> lroot_sroot_day_1           -0.25      0.17    -0.57     0.08 1.00     3442
#> lroot_sroot_day_2           -0.21      0.39    -0.95     0.55 1.00     3214
#> lroot_sroot_day_3           -0.25      0.14    -0.52     0.01 1.00     3708
#> lroot_sroot_day_4            0.16      0.31    -0.44     0.77 1.00     3156
#> lroot_sroot_day_5            0.01      0.18    -0.33     0.36 1.00     3477
#> lroot_sroot_day_6           -0.08      0.55    -1.15     1.01 1.00     3339
#> lroot_sroot_day_7           -0.14      0.33    -0.77     0.52 1.00     3428
#>                          Tail_ESS
#> Intercept                    1569
#> sigma_Intercept              1369
#> muonsethosp_Intercept        1560
#> sigmaonsethosp_Intercept     1554
#> muhospdeath_Intercept        1941
#> sigmahospdeath_Intercept     1758
#> perror_Intercept             1694
#> pmiss_Intercept              1456
#> lroot_sroot_day_1            1540
#> lroot_sroot_day_2            1377
#> lroot_sroot_day_3            1658
#> lroot_sroot_day_4            1594
#> lroot_sroot_day_5            1462
#> lroot_sroot_day_6            1374
#> lroot_sroot_day_7            1764
#>
#> Draws were sampled using sampling(NUTS). For each parameter, Bulk_ESS
#> and Tail_ESS are effective sample size measures, and Rhat is the potential
#> scale reduction factor on split chains (at convergence, Rhat = 1).
```

The parameters of the second and third delays are suffixed with their
names, `onsethosp` and `hospdeath`. Every R-hat is close to 1, so the
chains agree. R-hat can also be close to 1 when every chain treats
nearly every date as wrong, which puts `perror` near 1 and makes the
delays too short. [`summary()`](https://rdrr.io/r/base/summary.html)
warns when a chain does this, and also when a delay is longer than its
`max_delay`.
[`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.html)
returns these checks, such as the mean of `perror` for each chain. There
is no warning here.

## 5 Delays

We now check how well the model recovers the delays we simulated. We
draw each delay’s parameters from the fit, with its mean and standard
deviation.

Code

``` r

draws <- epidisttree_delay_summary_draws(fit)
head(draws)
#> # A tibble: 6 × 13
#>    .row .chain .iteration .draw delay    from  to    delay_pathways family    mu
#>   <int>  <int>      <int> <int> <chr>    <chr> <chr> <chr>          <chr>  <dbl>
#> 1     1      1          1     1 onset t… onset repo… community, ho… logno… 0.917
#> 2     1      1          2     2 onset t… onset repo… community, ho… logno… 0.955
#> 3     1      1          3     3 onset t… onset repo… community, ho… logno… 0.947
#> 4     1      1          4     4 onset t… onset repo… community, ho… logno… 0.933
#> 5     1      1          5     5 onset t… onset repo… community, ho… logno… 0.957
#> 6     1      1          6     6 onset t… onset repo… community, ho… logno… 0.919
#> # ℹ 3 more variables: sigma <dbl>, mean <dbl>, sd <dbl>
```

We plot the posterior density of each delay’s parameters, with the
values we simulated as dashed lines.

Code

``` r

plot(draws, true_values = sim$true_delays)
```

![Posterior density of each delay's parameters. The dashed lines show
the values used to simulate the
data.](figures/epidisttree-param-plot-1.png)

Figure 5.1: Posterior density of each delay’s parameters. The dashed
lines show the values used to simulate the data.

The posteriors sit around the values we simulated (Figure
[5.1](#fig:param-plot)).

We can also plot the delay distributions these parameters imply.

Code

``` r

plot(draws, type = "delay", true_values = sim$true_delays)
```

![Posterior density of each continuous delay, with its median and 90%
credible interval. The dashed lines show the delays used to simulate the
data.](figures/epidisttree-delay-plot-1.png)

Figure 5.2: Posterior density of each continuous delay, with its median
and 90% credible interval. The dashed lines show the delays used to
simulate the data.

The fitted delays are close to those we simulated (Figure
[5.2](#fig:delay-plot)). `type = "delay"` plots each delay before daily
censoring. The draws are in the long format of `tidybayes`, so `ggdist`
and `tidybayes` summaries work on them directly.

[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.html)
gives draws of the probabilities that a date is wrong or missing. They
can differ by event or covariate (see the [missing and wrong dates
article](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.html)).

## 6 Correct the dates

The model also gives each person’s true dates, including those that are
missing or wrong. We draw them from the fit. Each draw gives every
person a full set of dates that fit together.

Code

``` r

draws <- epidisttree_date_draws(fit, data, ndraws = 100)
head(draws)
#> # A tibble: 6 × 10
#>    .row .chain .iteration .draw    id pathway  event recorded   date       error
#>   <int>  <int>      <int> <int> <int> <chr>    <chr> <date>     <date>     <lgl>
#> 1     1     NA         NA     1     1 communi… onset 2025-02-14 2025-02-14 FALSE
#> 2     1     NA         NA     2     1 communi… onset 2025-02-14 2025-02-14 FALSE
#> 3     1     NA         NA     3     1 communi… onset 2025-02-14 2025-02-14 FALSE
#> 4     1     NA         NA     4     1 communi… onset 2025-02-14 2025-02-14 FALSE
#> 5     1     NA         NA     5     1 communi… onset 2025-02-14 2025-02-14 FALSE
#> 6     1     NA         NA     6     1 communi… onset 2025-02-14 2025-02-14 FALSE
```

Each row is one person, event and draw, with the sampled true `date` and
whether the recorded date is wrong in that draw (`error`).

[`epidisttree_summarise_dates()`](https://epidisttree.epinowcast.org/reference/epidisttree_summarise_dates.md)
summarises the draws as the probability that each recorded date is
wrong, the probability that each event has happened by the observation
date, and the median and 95% interval of each true date.

Code

``` r

dates <- epidisttree_summarise_dates(draws, obs_date = obs_date)
```

### 6.1 One person

We start with one person, to see how the model treats wrong and missing
dates. We take the first person with one recorded date that is almost
certainly wrong and one unrecorded date.

Click to expand for code to plot one person’s dates

Code

``` r

one_id <- dates |>
  group_by(id) |>
  filter(
    sum(p_error >= 0.95, na.rm = TRUE) == 1, sum(is.na(recorded)) == 1
  ) |>
  pull(id) |>
  first()
m <- 10
person <- draws |>
  filter(id == one_id, .draw %in% head(unique(.draw), m)) |>
  mutate(event = reorder(event, -as.numeric(date)))
p_linelist <- person |>
  ggplot(aes(y = event)) +
  geom_point(
    aes(x = date, group = .draw, colour = "Draw", shape = "Draw"),
    position = position_dodge(width = 0.7)
  ) +
  geom_point(
    aes(x = recorded, colour = "Recorded", shape = "Recorded"),
    data = distinct(person, event, recorded),
    size = 4, stroke = 1.2, na.rm = TRUE
  ) +
  scale_shape_manual(values = c(Draw = 16, Recorded = 4)) +
  labs(x = "Date", y = NULL, colour = NULL, shape = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_linelist
```

![One person's true dates in 10 posterior draws, one row of points per
draw within each event. Crosses show the recorded
dates.](figures/epidisttree-linelist-1.png)

Figure 6.1: One person’s true dates in 10 posterior draws, one row of
points per draw within each event. Crosses show the recorded dates.

The recorded report does not fit this person’s other dates, so the draws
move it (Figure [6.1](#fig:linelist)). The death has no recorded date,
and most draws put it after 1 March, so it has probably not happened
yet. The spread of the points shows how sure the model is of each date.

Here is the summary of their dates. The median and interval of an
unrecorded event use only the draws in which it has happened by 1 March,
and are `NA` if there are none.

Code

``` r

dates |>
  filter(id == one_id) |>
  select(event, recorded, p_error, p_happened, median, q2.5, q97.5)
#> # A tibble: 4 × 7
#>   event  recorded   p_error p_happened median     q2.5       q97.5
#>   <chr>  <date>       <dbl>      <dbl> <date>     <date>     <date>
#> 1 onset  2025-02-22       0       1    2025-02-22 2025-02-22 2025-02-22
#> 2 hosp   2025-02-27       0       1    2025-02-27 2025-02-27 2025-02-27
#> 3 report 2025-01-15       1       1    2025-02-24 2025-02-23 2025-02-28
#> 4 death  NA              NA       0.01 2025-03-01 2025-03-01 2025-03-01
```

### 6.2 Everyone

We check how well the model finds the wrong dates we simulated.

Click to expand for code to match the flags with the simulated errors

Code

``` r

sim_err <- sim$error |>
  select(id, onset, report, hosp, death) |>
  pivot_longer(-id, names_to = "event", values_to = "error")
check <- dates |>
  inner_join(sim_err, by = c("id", "event")) |>
  filter(!is.na(recorded)) |>
  mutate(flagged = status %in% c("Likely error", "Highly likely error")) |>
  summarise(
    errors = sum(error),
    found = sum(flagged & error),
    correct = sum(!error),
    false_flags = sum(flagged & !error)
  )
```

Of the 226 simulated errors, 133 have an error probability of at least
0.5. So do 31 of the 4139 correct dates. Errors that land close to the
true date are hard to detect, as they fit the delays almost as well.

We plot the corrected dates of the people with a likely error.

Code

``` r

plot_epidisttree_dates(draws, n = 20, obs_date = obs_date) +
  theme(legend.box = "vertical")
```

![Dates of people with a likely error. Grey crosses are likely wrong
recorded dates, with arrows to the posterior median of the true date.
Likely wrong and imputed dates are shown by their posterior median, with
thin 95% intervals. Open triangles mark events that have probably not
happened by the observation time, the dashed
line.](figures/epidisttree-dates-plot-1.png)

Figure 6.2: Dates of people with a likely error. Grey crosses are likely
wrong recorded dates, with arrows to the posterior median of the true
date. Likely wrong and imputed dates are shown by their posterior
median, with thin 95% intervals. Open triangles mark events that have
probably not happened by the observation time, the dashed line.

Of the 158 people with at least one likely error, Figure
[6.2](#fig:dates-plot) shows the first 20, each wrong date moved to its
posterior median.
[`plot_epidisttree_dates()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_dates.md)
summarises the draws itself. The labels are those of
[`epidisttree_summarise_dates()`](https://epidisttree.epinowcast.org/reference/epidisttree_summarise_dates.md).
A likely error has an error probability of at least 0.5, a highly likely
one of at least 0.95, and *not yet happened* marks unrecorded events
that probably had not happened by the observation time.

### 6.3 Imputed line lists

Many analyses, such as an epidemic curve by onset date, need a line list
with every date filled in. Each draw gives one, with wrong dates
corrected and missing dates filled in. The differences between draws
carry the uncertainty in the dates.

Here is part of the line list from the first draw, starting from the
person in Figure [6.1](#fig:linelist). We mark the dates that differ
from the recorded ones, and leave out events after 1 March.

Code

``` r

draws |>
  filter(
    .draw == first(.draw), id >= one_id, date <= obs_date
  ) |>
  mutate(date = case_when(
    is.na(recorded) ~ paste(date, "(filled in)"),
    date != recorded ~ paste(date, "(corrected)"),
    .default = as.character(date)
  )) |>
  pivot_wider(
    id_cols = c(id, pathway), names_from = event, values_from = date,
    values_fill = ""
  ) |>
  select(id, pathway, all_of(events)) |>
  head(8) |>
  knitr::kable()
```

| id | pathway | onset | report | hosp | death |
|---:|:---|:---|:---|:---|:---|
| 36 | hospital | 2025-02-22 | 2025-02-23 (corrected) | 2025-02-27 |  |
| 37 | hospital | 2025-01-18 | 2025-01-23 | 2025-01-25 | 2025-02-02 |
| 38 | hospital | 2025-03-01 |  |  |  |
| 39 | hospital | 2025-02-11 | 2025-02-20 | 2025-02-12 (filled in) | 2025-02-19 |
| 40 | hospital | 2025-02-11 | 2025-02-12 | 2025-02-15 | 2025-02-19 (filled in) |
| 41 | community | 2025-01-31 (filled in) | 2025-02-02 |  |  |
| 42 | hospital | 2025-02-16 | 2025-02-20 | 2025-02-21 (filled in) |  |
| 43 | hospital | 2025-02-13 | 2025-02-14 | 2025-02-14 | 2025-02-19 |

We use the line lists to count onsets by week. We count them in each
draw, and compare the counts with those from the recorded onsets alone.

Code

``` r

week_ending <- function(date) {
  return(obs_date - 7 * (as.numeric(obs_date - date) %/% 7))
}
onsets <- draws |>
  filter(event == "onset") |>
  count(.draw, week = week_ending(date))
recorded_onsets <- sim$observed |>
  filter(!is.na(onset)) |>
  count(week = week_ending(onset))
```

Code

``` r

ggplot(onsets, aes(x = week, y = n)) +
  stat_pointinterval(aes(colour = "Line lists"), .width = 0.9) +
  geom_point(
    aes(colour = "Recorded onsets"),
    data = recorded_onsets, shape = 4, size = 3, stroke = 1.2
  ) +
  expand_limits(y = 0) +
  labs(x = "Week ending", y = "Onsets", colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

![Onsets in each week, by the last day of the week. Points and lines
show the median and 90% interval over the line lists. Crosses count the
recorded onsets alone. The first week has four
days.](figures/epidisttree-onsets-plot-1.png)

Figure 6.3: Onsets in each week, by the last day of the week. Points and
lines show the median and 90% interval over the line lists. Crosses
count the recorded onsets alone. The first week has four days.

The recorded onsets fall short in most weeks, as some are missing, and
the line lists put them back (Figure [6.3](#fig:onsets-plot)). Both
count only people in the line list. People with a recent onset may have
no recorded date yet, so the last week is still too low as a count of
everyone.

There is no single corrected line list. Run your analysis on the line
list from each draw and pool the results, as we did for the weekly
onsets.

## 7 Check the model

We now replicate the line list from the fit and compare its delays and
recorded shares with the line list. Replicated dates can be missing,
wrong or not yet happened, so comparing them with the line list checks
the whole model.

Code

``` r

pred <- epidisttree_predicted_draws(fit, ndraws = 50)
```

[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md)
replicates every person’s recorded dates for a set of posterior draws.
It is the line list version of
[`tidybayes::add_predicted_draws()`](https://mjskay.github.io/tidybayes/reference/add_predicted_draws.html),
which `epidist` uses for [posterior predictive
checks](https://epidist.epinowcast.org/articles/faq.html#how-can-i-perform-posterior-predictive-checks).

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

The replicated delays follow the recorded ones, so the model describes
the delays well (Figure [7.1](#fig:delays-check)).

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
March (Figure [7.2](#fig:missing-check)). The recorded share of every
event is close to the replicates, so the model also describes which
dates are missing.

## 8 Learning more

- See
  [`vignette("model")`](https://epidisttree.epinowcast.org/articles/model.md)
  for the likelihood.
- Any distributional parameter takes a `brms` formula, for example
  `brms::bf(mu ~ 1, perror ~ site, muhospdeath ~ age)`.
- Every event shares one error and one missingness probability by
  default. Name an event’s offset in the formula to let it differ, for
  example `brms::bf(mu ~ 1, pmissdeath ~ 1)`.
- Compare fits with
  [`loo()`](https://mc-stan.org/loo/reference/loo.html), or with
  [`kfold()`](https://mc-stan.org/loo/reference/kfold-generic.html),
  which refits the model without some of the people.
- [`update()`](https://rdrr.io/r/stats/update.html) refits with a new
  formula, prior or data.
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
- See the [real-time
  article](https://epidisttree.epinowcast.org/articles/real-time.html#project)
  for
  [`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md),
  which projects the line list to a later date.
- See the [README](https://epidisttree.epinowcast.org/#related-packages)
  for related packages.

### References
