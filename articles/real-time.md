# Real-time delays: adjusting for right censoring, truncation and last contact

## 1 Introduction

This article is for users who fit line lists during an outbreak, before
every event has happened (for a first fit, see the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md)).

A line list extracted during an outbreak holds only the events that have
happened by then. Recent cases have had less time for long delays, so
their later events are more often absent. This is right censoring.
People whose entry event has not happened yet are absent altogether,
which is right truncation. `epidisttree` corrects for both, given the
date each line list was extracted. Follow-up data add a third problem. A
person may have been last contacted before the extraction date, so their
later events are absent although they happened. The *last contact date*
is the last day a person’s events could be recorded. `last_contact`
names a column that holds it.

The line list on an extraction date holds the people reported by then,
with the dates after it removed. On each date we compare three fits to
the same people (for the same comparison on a real line list, see the
[Ebola real-time
article](https://epidisttree.epinowcast.org/articles/ebola-real-time.md)).

- **Real-time, adjusted**: that line list, with the correction and each
  person’s last contact date.
- **Real-time, unadjusted**: each delay fitted on its own with
  `epidist`, to the people with both of its dates recorded by the cut,
  with no correction. It leaves out everything unrecorded and drops
  negative delays, so it has no pathway, missing date or wrong date
  probabilities. It corrects neither for the cut nor for wrong dates,
  and the two can push the mean in opposite directions (see the [joint
  delays
  article](https://epidisttree.epinowcast.org/articles/joint-delays.md)
  for wrong dates on their own).
- **Retrospective**: the people in the cut, with everything recorded
  about them by the end of the outbreak. It is the target for the delays
  after the report.

### 1.1 What are we going to do in this article

1.  Simulate an outbreak that grows, peaks on day 60 and declines, and
    cut it on days 40, 70 and 100.
2.  Fit the three models at each cut, and compare the real-time fits
    with the retrospective fit and with the truth.
3.  Compare the pathway, missingness and error probabilities of the
    adjusted and retrospective fits.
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

# The pairs of dates of a delay with both recorded, as `epidist` takes them.
# A negative delay is impossible, so it is dropped. An extraction date long
# after the last date leaves the pairs uncorrected.
recorded_pairs <- function(cases, from, to) {
  out <- cases |>
    transmute(pdate = .data[[from]], sdate = .data[[to]]) |>
    filter(!is.na(pdate), !is.na(sdate), sdate >= pdate) |>
    mutate(obs_date = max(sdate) + 365) |>
    as_epidist_linelist_data(
      pdate_lwr = "pdate", sdate_lwr = "sdate", obs_date = "obs_date"
    ) |>
    as_epidist_marginal_model()
  return(out)
}
# How many people have both dates of a delay recorded, in order.
count_pairs <- function(cases, from, to) {
  return(sum(cases[[to]] >= cases[[from]], na.rm = TRUE))
}
# The data of the three fits of one cut: the cut line list for both
# real-time fits, and the final data of the same people.
# Only the adjusted fit uses the last contact dates.
cut_data <- function(data, cut_cases, cut) {
  out <- list(
    "real-time, adjusted" = list(
      cases = cut_cases, obs_date = cut, last_contact = "contact"
    ),
    "real-time, unadjusted" = list(
      cases = cut_cases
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

sim_events <- c("onset", "report", "hosp", "death")
sim_start <- as.Date("2025-01-01")
sim_peak <- sim_start + 60
sim_end <- sim_start + 120
sim_days <- c(40, 70, 100)
simulate_phase <- function(start, end, pgrowth, seed) {
  set.seed(seed)
  sim <- simulate_epidisttree(
    1000, sim_delays,
    mean = c(onsetreport = 4, onsethosp = 5, hospdeath = 10),
    sd = c(onsetreport = 2, onsethosp = 3, hospdeath = 5),
    start = start, end = end, pgrowth = pgrowth,
    pmiss = 0.2, perror = 0.05, date_min = sim_start, max_delay = 40
  )
  return(sim)
}
sim <- list(
  growth = simulate_phase(sim_start, sim_peak, 0.05, 1),
  decline = simulate_phase(sim_peak + 1, sim_end, -0.05, 2)
)
# Both phases have the same true values.
truth <- pluck(sim, "growth", "true_delays")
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
# on or before the last contact, and its wrong date is redrawn uniformly up to
# the last contact if it is after it.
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
        x <- if_else(true > contact, as.Date(NA), x)
        late <- coalesce(x > contact, FALSE)
        redrawn <- sim_start - 1 + ceiling(
          runif(sum(late)) * (as.numeric(contact[late] - sim_start) + 1)
        )
        return(replace(x, late, redrawn))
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
happened on or before the last contact. Its wrong date falls uniformly
up to the last contact. The last contact depends only on recorded
information and not on when unrecorded events happened. The likelihood
then treats it as fixed, and a last contact drawn from an unrecorded
event time would bias the fit. Each cut holds the people reported by
then, and the fits set the report as the entry event.

Onsets rise to a peak around day 60 and then fall (Figure
[2.1](#fig:epicurve)).

### 2.2 Fits

We fit the three models at each cut.

Code

``` r

fit_sim <- function(model_data,
                    formula = bf(mu ~ 1, ppathhospital ~ 1)) {
  return(epidist(
    model_data,
    formula = formula, family = lognormal(),
    backend = "cmdstanr", chains = 2, cores = 2,
    warmup = 1000, iter = 3000, seed = 101, refresh = 0, silent = 2
  ))
}
fit_unadjusted <- function(cases) {
  out <- sim_delays |>
    distinct(from, to) |>
    mutate(
      delay = paste(from, "to", to),
      fit_obj = map2(from, to, \(from, to) {
        return(fit_sim(recorded_pairs(cases, from, to), formula = mu ~ 1))
      })
    )
  return(out)
}
```

Code

``` r

sim_fits <- expand_grid(day = sim_days, fit = fit_levels) |>
  mutate(fit_obj = map2(day, fit, \(day, fit) {
    x <- pluck(sim_cuts, as.character(day), fit)
    if (fit == "real-time, unadjusted") {
      return(fit_unadjusted(pluck(x, "cases")))
    }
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
`Inf` for the retrospective fit. `last_contact = "contact"` names the
column of last contact dates, which only the adjusted fit uses. Every
delay is lognormal with an intercept for each parameter. `ppathhospital`
is the log-odds of the hospital pathway against the community pathway.
Naming it puts the pathway probability in the retrospective fit, where
every pathway is known. On day 40 the defaults are 21 days for onset to
report, 15 days for onset to hosp and 74 days for hosp to death in the
adjusted fit. In the retrospective fit they are 13 days for onset to
report, 25 days for onset to hosp and 34 days for hosp to death.

### 2.3 Estimates

[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md)
gives draws of the mean of each delay.

Click to expand for code to plot the estimates

Code

``` r

sim_draws <- sim_fits |>
  mutate(draws = map(fit_obj, \(f) {
    # The unadjusted fit is a table with one `epidist` fit per delay.
    if (is.data.frame(f)) {
      out <- f |>
        transmute(delay, draws = map(fit_obj, \(x) {
          out <- delay_summary_draws(x, ndraws = 500) |>
            ungroup() |>
            distinct(.draw, mean)
          return(out)
        })) |>
        unnest(draws)
      return(out)
    }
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
sim_pairs <- expand_grid(day = sim_days, fit = fit_levels) |>
  expand_grid(distinct(sim_delays, from, to)) |>
  mutate(
    pairs = pmap_int(list(day, fit, from, to), \(day, fit, from, to) {
      out <- pluck(sim_cuts, as.character(day), fit, "cases") |>
        count_pairs(from, to)
      return(out)
    }),
    # The adjusted fit also uses people without both dates.
    pairs = if_else(fit == "real-time, adjusted", "", as.character(pairs)),
    delay = factor(paste(from, "to", to), pull(truth, delay)),
    fit = factor(fit, fit_levels)
  )
p_sim <- ggplot(sim_draws, aes(x = day, y = mean, colour = fit)) +
  geom_hline(
    data = truth_delays, aes(yintercept = mean),
    linetype = "dashed", colour = "grey50"
  ) +
  stat_pointinterval(
    position = position_dodge(width = 12), .width = c(0.66, 0.95)
  ) +
  geom_text(
    data = sim_pairs,
    # One row for each fit, so the counts do not overlap.
    aes(
      y = -Inf, label = pairs,
      vjust = if_else(fit == "retrospective", -1.8, -0.5)
    ),
    size = 2.5, show.legend = FALSE
  ) +
  facet_wrap(vars(delay), scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.2, 0.05))) +
  scale_x_continuous(breaks = sim_days) +
  scale_colour_epidist() +
  labs(x = "Cut (day)", y = "Mean delay (days)", colour = NULL) +
  theme_epidist()
```

![Posterior median and 66% and 95% credible intervals of the mean of
each delay in the simulated outbreak, for the retrospective, real-time
unadjusted and real-time adjusted fits at each cut. The dashed lines are
the true means. The numbers at the foot of each panel count the pairs of
recorded dates behind the retrospective and unadjusted
estimates.](figures/real-time-sim-estimates-1.png)

Figure 2.2: Posterior median and 66% and 95% credible intervals of the
mean of each delay in the simulated outbreak, for the retrospective,
real-time unadjusted and real-time adjusted fits at each cut. The dashed
lines are the true means. The numbers at the foot of each panel count
the pairs of recorded dates behind the retrospective and unadjusted
estimates.

The real-time unadjusted fit makes onset to report too long at every
cut, and more data do not bring it closer to the true mean (Figure
[2.2](#fig:sim-estimates)). The intervals of the real-time adjusted fit
cover the true mean of this delay at all three cuts. We judge onset to
report against the true mean and not the retrospective fit. People enter
a cut only once their report is in, so the retrospective fit also misses
people with long reporting delays.

On day 40 few hospitalisations and deaths have been recorded. The
adjusted estimates of onset to hospitalisation and hospitalisation to
death are then uncertain, and no nearer the true means than the
unadjusted ones. Their intervals narrow at the later cuts and still
cover the true means. The unadjusted fit makes hospitalisation to death
too short on day 70, and its interval misses the true mean. At the other
cuts its intervals for the two hospital delays cover the true means.

This is one simulated outbreak, so another could give a different
picture for a single delay or cut.

### 2.4 Pathway, missing date and wrong date probabilities

The fits also estimate the probability of the hospital pathway, and that
a date is missing or wrong. The true values are 0.5, 0.2 and 0.05.

Click to expand for code to plot the other estimates

Code

``` r

sim_other <- sim_fits |>
  filter(fit != "real-time, unadjusted") |>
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
  value = c(
    pluck(sim, "growth", "true_pathways") |>
      filter(pathway == "hospital") |>
      pull(prob),
    pluck(sim, "growth", "true_probs") |>
      filter(event == "onset") |>
      select(pmiss, perror) |>
      unlist()
  )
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
for the retrospective and real-time adjusted fits at each cut. The
dashed lines are the true values.](figures/real-time-sim-other-1.png)

Figure 2.3: Posterior median and 66% and 95% credible intervals of the
hospital pathway, missingness and error probabilities in the simulated
outbreak, for the retrospective and real-time adjusted fits at each cut.
The dashed lines are the true values.

The adjusted and retrospective fits agree on all three probabilities,
and both are close to the true values on days 70 and 100 (Figure
[2.3](#fig:sim-other)). The adjusted fit is least certain on day 40,
when the pathway of many people is not yet known.

## 3 Leaving out the last contact date

Here we fit the day 70 cut again without `last_contact`.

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

Without the last contact dates the missingness probability is too high
(Figure [3.1](#fig:contact-estimates)). The hospitalisation to death
delay is too long and the onset to hospitalisation delay too short. With
the last contact dates all three are close to the truth.

## 4 Projecting the line list

The adjusted fit can also project each cut to the line list once
everything is reported, which is a nowcast for individuals. `epinowcast`
nowcasts counts from a reporting triangle (see [epidisttree, epinowcast
and
EpiNow2](https://epidisttree.epinowcast.org/articles/epinowcast.html#nowcast)).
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
        count(.draw, event, date = projected) |>
        complete(
          .draw, event,
          date = seq(min(date), max(date), by = "day"), fill = list(n = 0L)
        )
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
project_levels <- c("hosp", "death")
project_cuts <- tibble(
  day = sim_days, cut = sim_start + sim_days,
  label = factor(sim_days, sim_days, paste("Day", sim_days))
)
# Dates up to 40 days after each cut cover the reports still to come.
project_window <- function(x) {
  x |>
    mutate(day = as.numeric(sub("Day ", "", as.character(day)))) |>
    filter(event %in% project_levels) |>
    left_join(project_cuts, by = "day") |>
    filter(date <= cut + 40) |>
    mutate(event = factor(event, project_levels), day = label)
}
project_draw_counts <- project_window(project_counts)
project_cut_counts <- project_window(filter(project_data, data == "cut"))
project_final_counts <- project_window(filter(project_data, data == "final"))
# The total of each event at the cut, in the final data and in the projection.
project_totals <- function(x) {
  x |>
    mutate(day = as.numeric(sub("Day ", "", as.character(day)))) |>
    filter(event %in% project_levels)
}
project_gain <- project_totals(project_data) |>
  group_by(day, event, data) |>
  summarise(total = sum(n), .groups = "drop") |>
  pivot_wider(names_from = data, values_from = total) |>
  rename(at_cut = cut) |>
  left_join(
    project_totals(project_counts) |>
      group_by(day, event, .draw) |>
      summarise(total = sum(n), .groups = "drop") |>
      group_by(day, event) |>
      median_qi(total, .width = 0.9),
    by = c("day", "event")
  ) |>
  mutate(
    text = sprintf(
      "Final data add %d\nProjected %.0f (%.0f to %.0f)",
      final - at_cut, total - at_cut, .lower - at_cut, .upper - at_cut
    ),
    event = factor(event, project_levels)
  ) |>
  left_join(project_cuts, by = "day") |>
  mutate(day = label)
p_project <- ggplot() +
  geom_col(
    data = project_cut_counts,
    aes(x = date, y = n, fill = "Recorded by the cut")
  ) +
  stat_lineribbon(
    data = project_draw_counts,
    aes(x = date, y = n, fill = "Projected median and 90% interval"),
    .width = 0.9, colour = "#B2182B", linewidth = 0.7, alpha = 0.5
  ) +
  geom_point(
    data = project_final_counts,
    aes(x = date, y = n, shape = "Final data"), size = 1.2
  ) +
  geom_vline(
    data = mutate(project_cuts, day = label),
    aes(xintercept = cut), linetype = "dashed"
  ) +
  geom_text(
    data = project_gain,
    aes(x = -Inf, y = Inf, label = text),
    hjust = -0.05, vjust = 1.2, size = 2.6, lineheight = 0.95
  ) +
  facet_grid(event ~ day, scales = "free") +
  scale_fill_manual(
    NULL, values = c(
      "Recorded by the cut" = "grey70",
      "Projected median and 90% interval" = "#F4A582"
    )
  ) +
  scale_shape_manual(NULL, values = c("Final data" = 16)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.25))) +
  labs(x = "Date", y = "Recorded dates") +
  theme_epidist() +
  theme(legend.position = "bottom")
```

![Hospitalisation and death dates by date at each cut. Bars are the
dates recorded by the cut, points the final data of the same people, and
the line and band the median and 90% interval of the projection of the
adjusted fit. The dashed lines are the cuts. The labels give the dates
each event gains after the cut, in the final data and in the projection
(median and 90% interval). Each panel has its own
scale.](figures/real-time-project-1.png)

Figure 4.1: Hospitalisation and death dates by date at each cut. Bars
are the dates recorded by the cut, points the final data of the same
people, and the line and band the median and 90% interval of the
projection of the adjusted fit. The dashed lines are the cuts. The
labels give the dates each event gains after the cut, in the final data
and in the projection (median and 90% interval). Each panel has its own
scale.

The report date is the entry event, so every person in a cut already has
a report and the projection adds none. At each cut the projected gain in
hospitalisation and death dates is close to the gain in the final data
(Figure [4.1](#fig:project)). A cut holds a small share of the deaths
that will be recorded. The projection recovers them from the fitted
onset to hospitalisation and hospitalisation to death delays and from
the pathway of each person. A person with no hospital date may be on the
community pathway and never have one, so the pathway probability sets
how many dates are still to come.
