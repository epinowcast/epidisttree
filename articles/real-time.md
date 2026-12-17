# Real-time delays: adjusting for right censoring and truncation

## 1 Introduction

This article is for users who fit line lists during an outbreak, before
every event has happened. For a first fit, see the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md)
instead.

A line list extracted during an outbreak holds only the events that have
happened by then. Recent cases have had less time for long delays, so
their later events are more often absent. This is right censoring.
People whose entry event has not happened yet are absent altogether,
which is right truncation. `epidisttree` corrects for both, given the
date each line list was extracted. The [Ebola real-time
article](https://epidisttree.epinowcast.org/articles/ebola-real-time.md)
repeats the comparison on the West African Ebola line list.

The line list on an extraction date holds the people reported by then,
with the dates after it removed. On each date we compare three fits to
the same people.

- **Real-time, adjusted**: that line list, with the correction.
- **Real-time, unadjusted**: that line list without it, so every
  unrecorded date is treated as missing.
- **Retrospective**: the final data of the same people. It is the target
  for the delays after the report. For the delay to the report it shares
  the truncation of the cut, so the truth is the target.

### 1.1 What are we going to do in this article

1.  Simulate an outbreak that grows, peaks on day 60 and declines, and
    cut it on days 40, 70 and 100.
2.  Fit the three models at each cut, and compare the real-time fits
    with the retrospective fit and with the truth.
3.  Compare the pathway, missingness and error probabilities of the
    three fits.

### 1.2 What you will learn

- How to fit the data available on a date with `obs_date`.
- How real-time fits compare with the retrospective fit, with and
  without the adjustment.
- When the adjustment matters and when it does not.
- How the pathway, missingness and error probabilities change in real
  time.

### 1.3 What might I need to know before starting

- The [getting started
  article](https://epidisttree.epinowcast.org/articles/epidisttree.md)
  and the [model
  vignette](https://epidisttree.epinowcast.org/articles/model.html#observation).
- The `epidist` [getting started
  vignette](https://epidist.epinowcast.org/articles/epidist.html), which
  explains right truncation for a single delay.
- The [missing and wrong dates
  article](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.html#missing-dates),
  as the probability that a date is missing matters more in real time.
- CmdStan for the `cmdstanr` backend, installed as the
  [README](https://epidisttree.epinowcast.org/#installation) describes.

### 1.4 Packages used in this article

Code

``` r

library(epidisttree)
library(epidist)
library(brms)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)
library(tidybayes)
```

Click to expand for code to set up the three fits of a cut and summarise
them

Code

``` r

# The three fits of one cut: the cut line list with and without the
# adjustment, and the final data of the same people.
cut_data <- function(data, cut_cases, cut) {
  out <- list(
    "real-time, adjusted" = list(cases = cut_cases, obs_date = cut),
    "real-time, unadjusted" = list(cases = cut_cases, obs_date = Inf),
    retrospective = list(
      cases = semi_join(data, cut_cases, by = "id"), obs_date = Inf
    )
  )
  return(out)
}
fit_levels <- c(
  "retrospective", "real-time, unadjusted", "real-time, adjusted"
)
# Posterior median and 95% interval of one fit's mean delay.
summ_text <- function(summ, ...) {
  out <- summ |>
    filter(...) |>
    mutate(
      text = sprintf("%.1f (95%% interval %.1f to %.1f)", mean, .lower, .upper)
    ) |>
    pull(text)
  return(out)
}
# The per-delay max_delay of a fit as text, in the order of `delays`.
max_delay_text <- function(max_delay, delays) {
  out <- delays |>
    left_join(
      enframe(max_delay, name = "name", value = "days"),
      by = "name"
    ) |>
    mutate(
      text = paste(
        days, "days for",
        gsub("_", " ", from, fixed = TRUE), "to",
        gsub("_", " ", to, fixed = TRUE)
      )
    ) |>
    pull(text)
  return(paste(toString(head(out, -1)), "and", tail(out, 1)))
}
```

## 2 A simulated outbreak

This section simulates an outbreak with known delays, cuts it on three
days and compares the three fits with each other and with the truth.

### 2.1 Simulation

People in the community pathway have an onset and a report. People in
the hospital pathway also have a hospital admission and a death. Onset
to report has a mean of 4 days, onset to hospitalisation 5 days and
hospitalisation to death 10 days. Each date is missing with probability
0.2 and wrong with probability 0.05.

Code

``` r

sim_delays <- epidisttree_delays(
  from = c("onset", "onset", "hosp"),
  to = c("report", "hosp", "death"),
  pathway = list(c("community", "hospital"), "hospital", "hospital")
)
```

At each cut a person’s pathway is known only if a hospital admission or
death is recorded by then. Otherwise either pathway is still possible,
and the fit averages over the two. The retrospective fit uses each
person’s final pathway.

Onsets grow by 5% a day for 60 days and then decline by 5% a day. We
simulate the final data, in which every event has happened, and cut it
on days 40, 70 and 100.

Click to expand for code to simulate the line list

Code

``` r

truth <- tibble(
  delay = c("onset to report", "onset to hosp", "hosp to death"),
  mean = c(4, 5, 10),
  sd = c(2, 3, 5)
)
sim_events <- c("onset", "report", "hosp", "death")
sim_start <- as.Date("2025-01-01")
sim_peak <- sim_start + 60
sim_end <- sim_start + 120
sim_days <- c(40, 70, 100)
simulate_phase <- function(start, end, pgrowth, seed) {
  set.seed(seed)
  sim <- simulate_epidisttree(
    1000, sim_delays,
    mean = pull(truth, mean), sd = pull(truth, sd),
    start = start, end = end, pgrowth = pgrowth,
    pmiss = 0.2, perror = 0.05, date_min = sim_start, max_delay = 40
  )
  return(sim)
}
sim <- list(
  growth = simulate_phase(sim_start, sim_peak, 0.05, 1),
  decline = simulate_phase(sim_peak + 1, sim_end, -0.05, 2)
)
join_phases <- function(part) {
  out <- sim |>
    map(part) |>
    bind_rows(.id = "phase") |>
    mutate(id = paste(phase, id))
  return(out)
}
sim_final <- join_phases("observed")
sim_true <- join_phases("true")
# The line list on a cut: an event is recorded only if it has happened, and
# a wrong date after the cut is redrawn uniformly up to it.
cut_simulation <- function(cut) {
  set.seed(as.numeric(cut))
  out <- sim_final |>
    mutate(across(all_of(sim_events), \(x) {
      true <- pull(sim_true, cur_column())
      x <- if_else(!is.na(true) & true <= cut, x, as.Date(NA))
      late <- coalesce(x > cut, FALSE)
      redrawn <- sim_start - 1 +
        sample.int(as.numeric(cut - sim_start) + 1, sum(late), TRUE)
      return(replace(x, late, redrawn))
    })) |>
    # The pathway is known only once a hospital event is recorded, otherwise
    # both pathways are still possible.
    mutate(pathway = map(
      !is.na(hosp) | !is.na(death),
      \(h) if (h) "hospital" else c("community", "hospital")
    )) |>
    filter(pull(sim_true, report) <= cut)
  return(out)
}
onsets <- sim |>
  map("true") |>
  bind_rows() |>
  count(onset)
```

Click to expand for code to plot the epidemic curve

Code

``` r

p_epicurve <- ggplot(onsets, aes(x = onset, y = n)) +
  geom_col(fill = "grey60") +
  geom_vline(xintercept = sim_start + sim_days, linetype = "dashed") +
  labs(x = "Onset date", y = "Onsets") +
  theme_epidist()
```

![True onsets by day in the simulated outbreak. The dashed lines are the
three cuts.](figures/real-time-epicurve-1.png)

Figure 2.1: True onsets by day in the simulated outbreak. The dashed
lines are the three cuts.

Code

``` r

sim_cuts <- map(sim_days, \(day) {
  cut_date <- sim_start + day
  return(cut_data(sim_final, cut_simulation(cut_date), cut_date))
}) |>
  set_names(sim_days)
```

[`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md)
takes one growth rate, so we simulate the two phases apart and join
them. At each cut, events after it are removed and wrong dates fall
uniformly up to the cut, as the model assumes. Each cut holds the people
reported by then, and the fits set the report as the entry event.

Onsets rise to a peak around day 60 and then fall (Figure
[2.1](#fig:epicurve)).

### 2.2 Fits

We fit the three models at each cut.

Code

``` r

fit_sim <- function(model_data) {
  return(epidist(
    model_data,
    formula = bf(mu ~ 1, ppathhospital ~ 1), family = lognormal(),
    backend = "cmdstanr", chains = 2, cores = 2, seed = 101,
    refresh = 0, silent = 2
  ))
}
```

Code

``` r

sim_fits <- expand_grid(day = sim_days, fit = fit_levels) |>
  mutate(fit_obj = map2(day, fit, \(day, fit) {
    x <- pluck(sim_cuts, as.character(day), fit)
    model_data <- as_epidist_tree_model(
      pluck(x, "cases"), sim_delays,
      pathway = "pathway", obs_date = pluck(x, "obs_date"),
      date_min = sim_start, entry = "report", id = "id"
    )
    return(fit_sim(model_data))
  }))
```

`obs_date` sets the extraction date: the cut for the adjusted fit and
`Inf` for the other two. Every delay is lognormal with an intercept for
each parameter. `ppathhospital` is the log-odds of the hospital pathway
against the community pathway. Naming it puts the pathway probability in
the retrospective fit, where every pathway is known. Each `max_delay`
takes its default, which in real time allows for cases still waiting for
an event. On day 40 the defaults are 15 days for onset to report, 15
days for onset to hosp and 35 days for hosp to death in the real-time
fits. In the retrospective fit they are 13 days for onset to report, 25
days for onset to hosp and 34 days for hosp to death.

### 2.3 Estimates

[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md)
gives draws of the mean of each delay.

Click to expand for code to plot the estimates

Code

``` r

sim_draws <- sim_fits |>
  mutate(draws = map(fit_obj, \(f) {
    out <- epidisttree_delay_summary_draws(f, ndraws = 500) |>
      select(.draw, delay, mean)
    return(out)
  })) |>
  select(-fit_obj) |>
  unnest(draws) |>
  mutate(
    delay = factor(delay, pull(truth, delay)),
    fit = factor(fit, fit_levels)
  )
truth_delays <- mutate(truth, delay = factor(delay, pull(truth, delay)))
p_sim <- ggplot(sim_draws, aes(x = day, y = mean, colour = fit)) +
  geom_hline(
    data = truth_delays, aes(yintercept = mean),
    linetype = "dashed", colour = "grey50"
  ) +
  stat_pointinterval(
    position = position_dodge(width = 12), .width = c(0.66, 0.95)
  ) +
  facet_wrap(vars(delay), scales = "free_y") +
  scale_x_continuous(breaks = sim_days) +
  scale_colour_epidist() +
  labs(x = "Cut (day)", y = "Mean delay (days)", colour = NULL) +
  theme_epidist()
```

![Posterior median and 66% and 95% credible intervals of the mean of
each delay in the simulated outbreak, for the retrospective, real-time
unadjusted and real-time adjusted fits at each cut. The dashed lines are
the true means.](figures/real-time-sim-estimates-1.png)

Figure 2.2: Posterior median and 66% and 95% credible intervals of the
mean of each delay in the simulated outbreak, for the retrospective,
real-time unadjusted and real-time adjusted fits at each cut. The dashed
lines are the true means.

| Cut     | Truth | Retrospective      | Real-time, unadjusted | Real-time, adjusted |
|:--------|------:|:-------------------|:----------------------|:--------------------|
| Day 40  |    10 | 10.4 (9.3 to 11.7) | 8.9 (7.7 to 10.4)     | 11.4 (9.6 to 16.7)  |
| Day 70  |    10 | 10.3 (9.8 to 10.9) | 8.9 (8.4 to 9.4)      | 10.3 (9.5 to 11.1)  |
| Day 100 |    10 | 10.0 (9.6 to 10.4) | 9.8 (9.4 to 10.2)     | 10.1 (9.7 to 10.5)  |

Table 2.1: Posterior median and 95% interval of the mean hospitalisation
to death delay in days in the simulated outbreak, for each fit at each
cut. {.table}

Hospitalisation to death is the last delay of the hospital pathway, so
its events are the most likely to fall after a cut (Figure
[2.2](#fig:sim-estimates)). On day 40 the real-time unadjusted fit is
below the true mean, and the adjusted fit is above it with a wide
interval that covers the truth. By day 70 the adjusted fit is at the
truth. The gap narrows by day 100, when few dates fall after the cut.

For onset to report, the delay to the entry event, the retrospective and
real-time unadjusted fits agree, as both use people selected for being
reported by the cut. The real-time adjusted fit corrects this
truncation, so it sits nearer the true mean.

### 2.4 Other estimates

The fits also estimate the probability of the hospital pathway, and that
a date is missing or wrong. The true values are 0.5, 0.2 and 0.05.

Click to expand for code to plot the other estimates

Code

``` r

sim_other <- sim_fits |>
  mutate(draws = map(fit_obj, \(f) {
    path <- epidisttree_pathway_draws(f, ndraws = 500) |>
      filter(pathway == "hospital") |>
      distinct(.draw, prob) |>
      transmute(.draw, quantity = "Hospital pathway", value = prob)
    probs <- epidisttree_prob_draws(f, ndraws = 500) |>
      filter(event == "onset") |>
      distinct(.draw, perror, pmiss) |>
      transmute(
        .draw,
        `Missingness probability` = pmiss, `Error probability` = perror
      ) |>
      pivot_longer(-.draw, names_to = "quantity", values_to = "value")
    return(bind_rows(path, probs))
  })) |>
  select(-fit_obj) |>
  unnest(draws) |>
  mutate(fit = factor(fit, fit_levels))
sim_truth <- tibble(
  quantity = c(
    "Hospital pathway", "Missingness probability", "Error probability"
  ),
  value = c(0.5, 0.2, 0.05)
)
p_sim_other <- ggplot(sim_other, aes(x = day, y = value, colour = fit)) +
  geom_hline(
    data = sim_truth, aes(yintercept = value),
    linetype = "dashed", colour = "grey50"
  ) +
  stat_pointinterval(
    position = position_dodge(width = 12), .width = c(0.66, 0.95)
  ) +
  facet_wrap(vars(quantity), scales = "free_y") +
  scale_x_continuous(breaks = sim_days) +
  scale_colour_epidist() +
  labs(x = "Cut (day)", y = "Probability", colour = NULL) +
  theme_epidist()
```

![Posterior median and 66% and 95% credible intervals of the hospital
pathway, missingness and error probabilities in the simulated outbreak,
for the retrospective, real-time unadjusted and real-time adjusted fits
at each cut. The dashed lines are the true
values.](figures/real-time-sim-other-1.png)

Figure 2.3: Posterior median and 66% and 95% credible intervals of the
hospital pathway, missingness and error probabilities in the simulated
outbreak, for the retrospective, real-time unadjusted and real-time
adjusted fits at each cut. The dashed lines are the true values.

The real-time fits see a person’s pathway only once a hospital admission
or death is recorded, so they estimate the hospital pathway probability
from fewer known pathways than the retrospective fit (Figure
[2.3](#fig:sim-other)). The missingness and error probabilities are
those of every date, and the real-time unadjusted fit treats each
unrecorded date as missing.

## 3 Limits

- We use one simulated outbreak and three cuts.
- The simulated delays are lognormal and the fits assume so. Real delays
  may follow another family.
- The delays do not change over time. The [Ebola covariates
  article](https://epidisttree.epinowcast.org/articles/ebola-covariates.md)
  fits delays that do.
