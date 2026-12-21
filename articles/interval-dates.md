# Dates known to a range of days

## 1 Introduction

This article is for people whose line list gives some events only to a
range of days. A common case is an onset recorded as a week, or a date
known only to a month. The range holds the true date, but not where it
falls. `epidisttree` reads each range as an interval censored date. Here
we show how to give the model the range, and what happens to the delays
if the range is collapsed to one day instead. The [model
article](https://epidisttree.epinowcast.org/articles/model.html#intervals)
gives the likelihood.

### 1.1 What are we going to do in this article

1.  Simulate a line list in which some onsets are known only to their
    week.
2.  Fit the model with the weeks as ranges.
3.  Fit it again with each week collapsed to its middle day, and with
    the exact onsets.
4.  Compare the delays with the truth.

### 1.2 What you will learn

- How to give
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
  the first and last day of a range.
- How much a collapsed range changes the estimated delays.
- What the model assumes about where the true date falls in its range.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md) and
the [model
article](https://epidisttree.epinowcast.org/articles/model.md).

### 1.4 Packages used in this article

We use `epidisttree`, `epidist`, CmdStan, `brms`, `dplyr`, `tidyr`,
`purrr`, `ggplot2` and `tidybayes`.

Code

``` r

library(epidisttree)
library(epidist)
library(brms)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(tidybayes)
```

These packages simulate, fit and plot the line list below.

## 2 A line list with weekly onsets

This section simulates a line list and hides part of each onset date.
The line list holds about 800 people with onsets over 90 days, growing
by 2% a day. The delays run from onset to report and from onset to
hospitalisation. The line list is extracted on the last onset day.

Code

``` r

delays <- epidisttree_delays(
  c("onset", "onset"), c("report", "hosp"),
  name = c("report", "hosp")
)
```

Click to expand for code to simulate the line list

Code

``` r

delay_names <- c("onset to report", "onset to hosp")
true_delays <- tibble(delay = delay_names, mean = c(4, 7), sd = c(2, 3))
start <- as.Date("2025-01-01")
end <- start + 89
set.seed(1)
sim <- simulate_epidisttree(
  800, delays,
  mean = pull(true_delays, mean), sd = pull(true_delays, sd),
  start = start, end = end, pgrowth = 0.02,
  pmiss = 0.1, perror = 0.02, obs_date = end, max_delay = 40
)
exact <- sim |>
  pluck("observed") |>
  mutate(id = row_number())
# A week runs from Monday to Sunday.
week_start <- function(date) {
  return(date - (as.integer(format(date, "%u")) - 1L))
}
# Weekly onsets for 70% of people, whose onset is in a week that has ended.
weekly <- exact |>
  mutate(
    onset_known_to_week = !is.na(onset) & runif(n()) < 0.7 &
      week_start(onset) + 6 <= end,
    onset_true = onset,
    onset = if_else(onset_known_to_week, week_start(onset), onset),
    onset_upr = if_else(onset_known_to_week, onset + 6, as.Date(NA))
  )
collapsed <- weekly |>
  mutate(onset = if_else(onset_known_to_week, onset + 3, onset)) |>
  select(-onset_upr)
```

Of the 794 people in the line list, 510 have an onset known only to its
week. The line list has an `onset` column of first days and an
`onset_upr` column of last days. `onset_upr` is `NA` for an onset known
to its day, which is then a single date. The other events are known to
the day. Figure [2.1](#fig:data-plot) shows what the weekly onsets tell
us for 30 of these people.

Click to expand for code to plot the ranges

Code

``` r

p_data <- weekly |>
  filter(onset_known_to_week) |>
  slice_head(n = 30) |>
  mutate(id = factor(id, rev(id))) |>
  ggplot(aes(y = id)) +
  geom_segment(
    aes(x = onset, xend = onset_upr + 1, yend = id),
    linewidth = 2, alpha = 0.4
  ) +
  geom_point(aes(x = onset_true + 0.5), shape = 4) +
  labs(x = "Date", y = "Person") +
  theme_epidist()
```

Code

``` r

p_data
```

![The recorded range of each of 30 onsets (bars) and the true onset date
(crosses).](figures/interval-dates-data-plot-1.png)

Figure 2.1: The recorded range of each of 30 onsets (bars) and the true
onset date (crosses).

The bar of each person covers seven days and the cross can fall on any
of them. The recorded range is all the line list says about the onset.

## 3 Fits

This section defines a function to fit and summarise a model, then fits
the three versions of the line list.

Click to expand for code to fit and summarise a model

Code

``` r

fit_epidisttree <- function(data, ...) {
  model_data <- as_epidist_tree_model(
    data, delays,
    obs_date = end, id = "id", ...
  )
  fit <- epidist(
    model_data,
    formula = bf(mu ~ 1), family = epidisttree_family(),
    backend = "cmdstanr", chains = 2, cores = 2, seed = 1,
    refresh = 0, silent = 2
  )
  delay_draws <- epidisttree_delay_summary_draws(fit) |>
    filter(delay %in% delay_names) |>
    select(delay, .draw, mean, sd)
  return(list(delays = delay_draws))
}
```

Code

``` r

fit_range <- fit_epidisttree(select(weekly, -onset_true, -onset_known_to_week))
fit_middle <- fit_epidisttree(select(collapsed, -onset_true, -onset_known_to_week))
fit_exact <- fit_epidisttree(exact)
```

The first fit reads `onset_upr` as the last day of each onset, which
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
does for any event with a column called `<event>_upr`. The `upper`
argument names the column of an event whose last days have another name,
for example `upper = c(onset = "onset_end")`. The second fit uses the
middle day of each week as the onset, which is what many analyses do.
The third fit uses the exact onsets, which the line list would hold if
no onset had been rounded. All three use two chains and the default
`max_delay`.

Click to expand for code to combine the fits

Code

``` r

fit_levels <- c("exact onsets", "weekly onsets as ranges", "weekly onsets at midweek")
delay_est <- bind_rows(
  mutate(fit_exact$delays, fit = fit_levels[1]),
  mutate(fit_range$delays, fit = fit_levels[2]),
  mutate(fit_middle$delays, fit = fit_levels[3])
) |>
  mutate(fit = factor(fit, fit_levels)) |>
  pivot_longer(c(mean, sd), names_to = "summary", values_to = "value") |>
  mutate(delay = factor(delay, delay_names))
delay_truth <- true_delays |>
  pivot_longer(c(mean, sd), names_to = "summary", values_to = "value") |>
  mutate(delay = factor(delay, delay_names))
p_delays <- delay_est |>
  ggplot(aes(x = value, y = fit, colour = fit)) +
  geom_vline(
    data = delay_truth, aes(xintercept = value), linetype = 2
  ) +
  stat_pointinterval() +
  facet_grid(delay ~ summary, scales = "free_x") +
  scale_y_discrete(limits = rev) +
  labs(x = "Days", y = NULL) +
  scale_colour_epidist() +
  theme_epidist() +
  theme(legend.position = "none")
```

## 4 Results

Code

``` r

p_delays
```

![Posterior median and 66% and 95% credible intervals of the mean and
standard deviation of each delay, by treatment of the weekly onsets.
Dashed lines are the true
values.](figures/interval-dates-delays-plot-1.png)

Figure 4.1: Posterior median and 66% and 95% credible intervals of the
mean and standard deviation of each delay, by treatment of the weekly
onsets. Dashed lines are the true values.

Figure [4.1](#fig:delays-plot) compares the delays with the truth.

- The fits with ranges and with exact onsets recover the true means of 4
  and 7 days and standard deviations of 2 and 3 days.
- The fit with onsets at midweek gives standard deviations well above 2
  and 3.
- It also moves both means up by about half a day.

Table [4.1](#tab:delays-table) gives the values in the figure.

Code

``` r

delay_est |>
  group_by(fit, delay, summary) |>
  median_qi(value, .width = 0.9) |>
  mutate(value = sprintf("%.2f (%.2f to %.2f)", value, .lower, .upper)) |>
  select(fit, delay, summary, value) |>
  pivot_wider(names_from = summary, values_from = value) |>
  knitr::kable()
```

| fit | delay | mean | sd |
|:---|:---|:---|:---|
| exact onsets | onset to report | 3.99 (3.85 to 4.14) | 2.02 (1.88 to 2.19) |
| exact onsets | onset to hosp | 7.13 (6.91 to 7.37) | 3.22 (2.98 to 3.48) |
| weekly onsets as ranges | onset to report | 3.98 (3.82 to 4.16) | 2.08 (1.88 to 2.30) |
| weekly onsets as ranges | onset to hosp | 7.11 (6.88 to 7.36) | 3.17 (2.92 to 3.46) |
| weekly onsets at midweek | onset to report | 4.52 (4.25 to 4.83) | 3.69 (3.26 to 4.24) |
| weekly onsets at midweek | onset to hosp | 7.40 (7.13 to 7.72) | 3.96 (3.61 to 4.38) |

Table 4.1: Posterior median and 90% credible interval of each delay
summary, by treatment of the weekly onsets. {.table}

Collapsing a week to its middle day adds the spread of the true onset
within the week to every delay that starts at that onset. The delays
then look more variable than they are. Reading the weeks as ranges lets
the delays and the root prior decide where in the week each onset falls,
so the spread is not added. The fit with ranges has a slightly wider
interval than the fit with exact onsets, as it holds less information.

## 5 What the model assumes

- A range holds the true date if the record is right. The probability
  that a record is wrong is the same for a range as for a single date.
- The model puts no prior on where the true date falls in the range,
  other than the delays and the root prior. When cases are growing,
  later days of a week are more likely than earlier ones, and the root
  prior says so.
- The last day of a range after the observation date is set to the
  observation date.
- A row with a range does not share its calculations with other rows, so
  a line list with many ranges fits more slowly than one with single
  dates.
