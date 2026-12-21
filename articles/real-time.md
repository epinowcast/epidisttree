# Real-time delays: adjusting for right censoring, truncation and last contact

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
date each line list was extracted. Follow-up data add a third problem. A
person may have been last contacted before the extraction date, so their
later events are absent although they happened. The *last contact date*
is the last day a person’s events could be recorded. `last_contact`
names a column that holds it. The [Ebola real-time
article](https://epidisttree.epinowcast.org/articles/ebola-real-time.md)
repeats the comparison on the West African Ebola line list.

The line list on an extraction date holds the people reported by then,
with the dates after it removed. On each date we compare three fits to
the same people.

- **Real-time, adjusted**: that line list, with the correction and each
  person’s last contact date.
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
4.  Fit the day 70 cut again without the last contact dates and compare
    it with the adjusted fit.
5.  Project each adjusted fit to the fully reported line list and
    compare it with the final data.

### 1.2 What you will learn

- How to fit the data available on a date with `obs_date` and
  `last_contact`.
- How real-time fits compare with the retrospective fit, with and
  without the adjustment.
- When the adjustment matters and when it does not.
- How the pathway, missingness and error probabilities change in real
  time.
- Why a last contact date must depend only on recorded information.
- What leaving the last contact dates out does to the missingness
  probability and the delays.
- How to project the line list to a later date with
  [`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md),
  and what the projection does not do.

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
# Only the adjusted fit uses the last contact dates.
cut_data <- function(data, cut_cases, cut) {
  out <- list(
    "real-time, adjusted" = list(
      cases = cut_cases, obs_date = cut, last_contact = "contact"
    ),
    "real-time, unadjusted" = list(
      cases = cut_cases, obs_date = Inf, last_contact = NULL
    ),
    retrospective = list(
      cases = semi_join(data, cut_cases, by = "id"), obs_date = Inf,
      last_contact = NULL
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
# a wrong date after the cut is redrawn uniformly up to it. A person's last
# contact is their recorded report date plus Poisson(3) days, capped at the
# cut, or the cut if the report is unrecorded. It depends only on recorded
# information. An event other than the report is recorded only if it happened
# on or before the last contact.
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
    mutate(
      contact = if_else(
        is.na(report), cut, pmin(cut, report + rpois(n(), 3))
      ),
      across(c(onset, hosp, death), \(x) {
        true <- pull(sim_true, cur_column())
        return(if_else(true > contact, as.Date(NA), x))
      })
    ) |>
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
uniformly up to the cut, as the model assumes. Each person’s last
contact is their recorded report date plus a Poisson number of days with
a mean of 3, no later than the cut. It is the cut if the report is
unrecorded. An event other than the report is recorded only if it
happened on or before the last contact. The last contact depends only on
recorded information and not on when unrecorded events happened. The
likelihood then treats it as fixed, and a last contact drawn from an
unrecorded event time would bias the fit. Each cut holds the people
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
      last_contact = pluck(x, "last_contact"),
      date_min = sim_start, entry = "report", id = "id"
    )
    return(fit_sim(model_data))
  }))
```

`obs_date` sets the extraction date: the cut for the adjusted fit and
`Inf` for the other two. `last_contact = "contact"` names the column of
last contact dates, which only the adjusted fit uses. Every delay is
lognormal with an intercept for each parameter. `ppathhospital` is the
log-odds of the hospital pathway against the community pathway. Naming
it puts the pathway probability in the retrospective fit, where every
pathway is known. Each `max_delay` takes its default, which in real time
allows for cases still waiting for an event. On day 40 the defaults are
19 days for onset to report, 15 days for onset to hosp and 74 days for
hosp to death in the real-time fits. In the retrospective fit they are
13 days for onset to report, 25 days for onset to hosp and 34 days for
hosp to death.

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
| Day 40  |    10 | 10.3 (9.2 to 11.8) | 7.8 (5.8 to 10.4)     | 13.5 (9.5 to 23.9)  |
| Day 70  |    10 | 10.4 (9.9 to 11.0) | 7.4 (6.7 to 8.4)      | 9.4 (8.5 to 10.9)   |
| Day 100 |    10 | 10.0 (9.6 to 10.5) | 8.1 (7.5 to 8.9)      | 9.6 (8.9 to 10.5)   |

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

## 3 Leaving out the last contact date

This section fits the day 70 cut a second time without `last_contact`.
It shows what the adjusted fit gains from the last contact dates.

### 3.1 Fit

The only change from the adjusted fit at day 70 is the missing argument.
Every unrecorded date after a person’s last contact then counts as
missing at random.

Code

``` r

contact_levels <- c("last contact omitted", "last contact used")
contact_data <- pluck(sim_cuts, "70", "real-time, adjusted")
contact_omitted <- fit_sim(as_epidist_tree_model(
  pluck(contact_data, "cases"), sim_delays,
  pathway = "pathway", obs_date = pluck(contact_data, "obs_date"),
  date_min = sim_start, entry = "report", id = "id"
))
contact_fits <- tibble(
  fit = contact_levels,
  fit_obj = list(
    contact_omitted,
    sim_fits |>
      filter(day == 70, fit == "real-time, adjusted") |>
      pull(fit_obj) |>
      pluck(1)
  )
)
```

### 3.2 Estimates

Click to expand for code to plot the estimates

Code

``` r

contact_draws <- contact_fits |>
  mutate(draws = map(fit_obj, \(f) {
    delays <- epidisttree_delay_summary_draws(f, ndraws = 500) |>
      transmute(.draw, quantity = as.character(delay), value = mean)
    probs <- epidisttree_prob_draws(f, ndraws = 500) |>
      filter(event == "onset") |>
      distinct(.draw, pmiss) |>
      transmute(.draw, quantity = "Missingness probability", value = pmiss)
    return(bind_rows(delays, probs))
  })) |>
  select(-fit_obj) |>
  unnest(draws) |>
  mutate(
    fit = factor(fit, contact_levels),
    quantity = factor(
      quantity, c(pull(truth, delay), "Missingness probability")
    )
  )
contact_truth <- tibble(
  quantity = factor(
    c(pull(truth, delay), "Missingness probability"),
    levels(contact_draws$quantity)
  ),
  value = c(pull(truth, mean), 0.2)
)
p_contact <- ggplot(contact_draws, aes(x = fit, y = value, colour = fit)) +
  geom_hline(
    data = contact_truth, aes(yintercept = value),
    linetype = "dashed", colour = "grey50"
  ) +
  stat_pointinterval(.width = c(0.66, 0.95)) +
  facet_wrap(vars(quantity), scales = "free_y", nrow = 1) +
  scale_colour_epidist() +
  labs(x = NULL, y = "Value", colour = NULL) +
  theme_epidist() +
  theme(axis.text.x = element_blank(), legend.position = "bottom")
```

![Posterior median and 66% and 95% credible intervals of the mean of
each delay in days and of the missingness probability for the day 70
cut, from the adjusted fit with and without the last contact dates. The
dashed lines are the true
values.](figures/real-time-contact-estimates-1.png)

Figure 3.1: Posterior median and 66% and 95% credible intervals of the
mean of each delay in days and of the missingness probability for the
day 70 cut, from the adjusted fit with and without the last contact
dates. The dashed lines are the true values.

| Quantity                | Truth | Last contact omitted   | Last contact used    |
|:------------------------|------:|:-----------------------|:---------------------|
| onset to report         |   4.0 | 4.13 (3.95 to 4.30)    | 4.10 (3.91 to 4.27)  |
| onset to hosp           |   5.0 | 4.21 (3.99 to 4.49)    | 5.19 (4.68 to 5.97)  |
| hosp to death           |  10.0 | 25.22 (16.52 to 56.86) | 9.41 (8.53 to 10.69) |
| Missingness probability |   0.2 | 0.25 (0.23 to 0.27)    | 0.21 (0.20 to 0.23)  |

Table 3.1: Posterior median and 95% interval of the mean of each delay
in days and of the missingness probability at the day 70 cut, with and
without the last contact dates. {.table}

Without the last contact dates every unrecorded date after a contact is
read as missing, so the missingness probability is 0.25 (95% interval
0.23 to 0.27) against a true value of 0.2 (Figure
[3.1](#fig:contact-estimates)). With them it is 0.21 (95% interval 0.20
to 0.23). The delays move with it, as the dates after a contact no
longer count against recording a date.

## 4 Projecting the line list

This section uses the adjusted fit at each cut to project the line list
to the fully reported line list. It is a nowcast of the line list at the
level of individuals. `epinowcast` nowcasts counts from a reporting
triangle, as the [ecosystem
article](https://epidisttree.epinowcast.org/articles/ecosystem.html#incidence)
describes.
[`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md)
instead takes each person in the line list and projects their unrecorded
events from the fitted delays, missingness and errors. An event that is
not recorded may have happened and be missing, or not have happened yet,
or have happened after the last contact. The projection samples which,
given the dates the person does have. It reports an event that is still
to come with probability one minus the missingness probability, and
makes it wrong with the error probability. People whose entry event has
not happened yet are not in the line list, so the projection does not
add them. It projects what is still to be reported for the people
already in it.

### 4.1 Projection

We project each adjusted fit to 40 days after the end of the outbreak,
by which every event has been reported. We count the projected reports
by report date and event in each draw.

Code

``` r

project_end <- sim_end + 40
project_counts <- sim_fits |>
  filter(fit == "real-time, adjusted") |>
  mutate(counts = map(fit_obj, \(fit) {
    return(
      epidisttree_projected_draws(fit, obs_date = project_end, ndraws = 100) |>
        filter(!is.na(projected)) |>
        count(.draw, event, date = projected)
    )
  })) |>
  select(day, counts) |>
  unnest(counts)
```

We compare them with the counts in the cut line list and in the final
data of the same people.

Click to expand for code to count the recorded dates and plot the
projection

Code

``` r

count_dates <- function(cases) {
  out <- cases |>
    select(all_of(sim_events)) |>
    pivot_longer(everything(), names_to = "event", values_to = "date") |>
    filter(!is.na(date)) |>
    count(event, date)
  return(out)
}
project_data <- expand_grid(day = sim_days, data = c("cut", "final")) |>
  mutate(counts = map2(day, data, \(day, data) {
    x <- pluck(sim_cuts, as.character(day))
    cases <- if (data == "cut") {
      pluck(x, "real-time, adjusted", "cases")
    } else {
      pluck(x, "retrospective", "cases")
    }
    return(count_dates(cases))
  })) |>
  unnest(counts) |>
  filter(event != "onset") |>
  mutate(
    event = factor(event, c("report", "hosp", "death")),
    day = factor(day, sim_days, paste("Day", sim_days))
  )
project_draw_counts <- project_counts |>
  filter(event != "onset") |>
  mutate(
    event = factor(event, c("report", "hosp", "death")),
    day = factor(day, sim_days, paste("Day", sim_days))
  )
p_project <- ggplot() +
  stat_lineribbon(
    data = project_draw_counts, aes(x = date, y = n),
    .width = c(0.5, 0.9), colour = "black"
  ) +
  geom_col(
    data = filter(project_data, data == "cut"), aes(x = date, y = n),
    fill = "grey40", alpha = 0.7
  ) +
  geom_point(
    data = filter(project_data, data == "final"), aes(x = date, y = n),
    shape = 4, size = 0.8
  ) +
  geom_vline(
    data = tibble(
      day = factor(sim_days, sim_days, paste("Day", sim_days)),
      cut = sim_start + sim_days
    ),
    aes(xintercept = cut), linetype = "dashed"
  ) +
  facet_grid(event ~ day, scales = "free_y") +
  scale_fill_brewer(name = "Interval") +
  labs(x = "Date", y = "Recorded dates") +
  theme_epidist()
```

![Recorded dates by event and date in the line list at each cut (bars),
in the final data of the same people (crosses) and in the projection of
the adjusted fit (median line, 50% and 90% intervals). The dashed lines
are the cuts.](figures/real-time-project-1.png)

Figure 4.1: Recorded dates by event and date in the line list at each
cut (bars), in the final data of the same people (crosses) and in the
projection of the adjusted fit (median line, 50% and 90% intervals). The
dashed lines are the cuts.

Figure [4.1](#fig:project) shows the death dates most clearly. At the
day 70 cut the line list holds 117 deaths and the final data hold 530.
The final data add 413 and the projection adds a similar number (Table
[4.1](#tab:project-table)).

Table [4.1](#tab:project-table) gives the number of dates each event
gains after the cut.

| Cut | Event | In the cut | In the final data | Gained in the final data | Projected gain (90% interval) |
|:---|:---|---:|---:|---:|:---|
| Day 40 | report | 207 | 207 | 0 | 0 (0 to 0) |
| Day 40 | hosp | 91 | 113 | 22 | 26 (16 to 38) |
| Day 40 | death | 18 | 116 | 98 | 97 (78 to 113) |
| Day 70 | report | 1012 | 1012 | 0 | 0 (0 to 0) |
| Day 70 | hosp | 397 | 522 | 125 | 115 (94 to 144) |
| Day 70 | death | 117 | 530 | 413 | 398 (373 to 430) |
| Day 100 | report | 1474 | 1474 | 0 | 0 (0 to 0) |
| Day 100 | hosp | 603 | 765 | 162 | 174 (147 to 209) |
| Day 100 | death | 214 | 770 | 556 | 563 (530 to 604) |

Table 4.1: Recorded dates of each event at each cut, in the final data
of the same people and the projected gain. {.table}

The report date is the entry event, so every person in a cut already has
a report and the projection adds none (Table [4.1](#tab:project-table)).
The hospitalisation and death dates still to come are where the
projection matters. At each cut the projected gain is close to the gain
in the final data, and the final gain is inside the 90% interval in
every row. A cut holds a small share of the deaths that will be
recorded. The projection recovers them from the fitted onset to
hospitalisation and hospitalisation to death delays and from the pathway
of each person. A person with no hospital date may be on the community
pathway and never have one, so the pathway probability sets how many
dates are still to come.

## 5 Limits

- We use one simulated outbreak and three cuts, and one cut for the
  comparison without the last contact dates.
- The simulated delays are lognormal and the fits assume so. Real delays
  may follow another family.
- The projection adds no people who are not yet in the line list.
- The delays do not change over time. The [Ebola covariates
  article](https://epidisttree.epinowcast.org/articles/ebola-covariates.md)
  fits delays that do.
