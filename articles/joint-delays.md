# When to model delays jointly

## 1 Introduction

This article is for users with several delays per person who want to
choose between `epidist` ([Howes et al. 2026](#ref-epidist)) and
`epidisttree`. For a first fit, see the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md)
instead.

A *joint model* fits several delays in one model. `epidist` fits a delay
from pairs of dates. Stacking the pairs of several delays with a column
naming the delay fits them jointly. `epidisttree` fits every delay of a
person’s chain of events from all of their dates at once. So a missing
date in the middle of a chain still links the dates on either side
([Ward et al. 2022](#ref-ward2022transmission)). It also gives each
recorded date a probability of being wrong ([Knock and Nash
2026](#ref-chronofix)).

We build up from one delay to a chain of delays, and then add missing
and wrong dates.

### 1.1 What are we going to do in this article

1.  Simulate onset, hospital admission and death dates for 600 people,
    with lognormal delays. Every scenario uses the same people.
2.  Fit one delay, onset to admission, from the true dates (*one
    delay*). Fit the chain of two delays, onset to admission and
    admission to death, from the true dates (*chain*), and from the
    recorded dates with missing and wrong dates (*chain, missing and
    wrong dates*).
3.  Fit each with three models, every delay lognormal. *epidist, per
    delay* fits `mu ~ 1` to the pairs of dates of one delay. *epidist,
    joint* fits the pairs of every delay, stacked with a delay column,
    with `mu ~ 0 + delay` and `sigma ~ 0 + delay`, for the two chains
    only. *epidisttree* reads every date of each person and gives each
    delay its own parameters.
4.  Compare the estimates with each other and with the truth (Table
    [4.1](#tab:estimates)).
5.  Show how each package lets the parameters of several delays share or
    differ.

### 1.2 What you will learn

- With one delay and true dates, `epidist` and `epidisttree` agree, with
  a mean onset to hospitalisation of 5.1 (90% interval 4.9 to 5.3) days
  against a true 5.
- With the chain and true dates, the three fits agree on both delays.
- With missing and wrong dates, `epidist` per delay overstates the mean
  onset to hospitalisation, at 6.3 (90% interval 5.8 to 6.9) days, and
  its standard deviation. `epidisttree` recovers both.
- Fitting the `epidist` delays jointly does not remove this bias.
- Both packages fit several delays in one model. In `epidist` one
  formula covers every delay, and in `epidisttree` each delay’s
  parameters take their own formula.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md) and
the [model
vignette](https://epidisttree.epinowcast.org/articles/model.md). The
`epidist` [getting started
vignette](https://epidist.epinowcast.org/articles/epidist.html) fits one
delay. The fits use the `cmdstanr` backend, so they need CmdStan, as the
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

## 2 Simulation

This section simulates the line list behind all three scenarios.

Click to expand for code to simulate the line list

Code

``` r

chain_delays <- epidisttree_delays(
  from = c("onset", "hosp"),
  to = c("hosp", "death")
)
one_delay <- epidisttree_delays("onset", "hosp")
truth <- tibble(
  delay = c("onset to hosp", "hosp to death"),
  mean = c(5, 10),
  sd = c(3, 5)
)
sim_start <- as.Date("2025-01-01")
set.seed(303)
sim <- simulate_epidisttree(
  600, chain_delays,
  mean = pull(truth, mean), sd = pull(truth, sd),
  start = sim_start, end = sim_start + 60,
  pmiss = 0.3, perror = 0.05, max_delay = Inf
)
line_lists <- list(
  "One delay" = select(sim$true, id, onset, hosp),
  Chain = sim$true,
  "Chain, missing and wrong dates" = sim$observed
)
```

Onset to hospitalisation has a mean of 5 days and a standard deviation
of 3. Hospitalisation to death has a mean of 10 days and a standard
deviation of 5. Onsets are spread evenly over 60 days, so the prior on
onset dates plays no part. Each date is missing with probability 0.3 and
wrong with probability 0.05. People with no recorded date are not in the
line list. Every event has happened, so nothing is right censored or
truncated. These fits are not set up for a line list extracted during an
outbreak, which the [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.md)
covers.

The line list holds 585 people. Of their 1755 dates, 1260 are recorded
and 69 of those are wrong.

## 3 Data and fits

This section prepares each scenario for each fit and runs the fits.

`epidist` takes the pairs of dates of a delay. `epidisttree` takes the
line list as it is.

Click to expand for code to prepare the data

Code

``` r

# The pairs of dates of each delay in the line list, stacked.
date_pairs <- function(line_list) {
  delays <- filter(chain_delays, to %in% names(line_list))
  out <- delays |>
    select(from, to) |>
    pmap(\(from, to) {
      out <- line_list |>
        transmute(
          id,
          delay = paste(from, "to", to),
          pdate = .data[[from]], sdate = .data[[to]]
        )
      return(out)
    }) |>
    bind_rows() |>
    filter(!is.na(pdate), !is.na(sdate), sdate >= pdate) |>
    # Every event has happened, so the extraction date is long after.
    mutate(obs_date = max(sdate) + 365)
  return(out)
}
epidisttree_data <- map(line_lists, \(x) {
  delays <- if ("death" %in% names(x)) chain_delays else one_delay
  out <- as_epidist_tree_model(x, delays, obs_date = Inf, id = "id")
  return(out)
})
as_marginal <- function(stacked) {
  out <- stacked |>
    as_epidist_linelist_data(
      pdate_lwr = "pdate", sdate_lwr = "sdate", obs_date = "obs_date"
    ) |>
    as_epidist_marginal_model()
  return(out)
}
```

In `epidist` a pair needs both dates. A wrong date can give a negative
delay, which `epidist` cannot fit, so we drop those pairs. The joint
`epidist` fit stacks the pairs of both delays, and `mu ~ 0 + delay` and
`sigma ~ 0 + delay` give each delay its own parameters.

Every fit calls
[`epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
with a lognormal delay and the same settings.

Code

``` r

fit_delay <- function(data, formula = mu ~ 1) {
  fit <- epidist(
    data,
    formula = formula, family = lognormal(), backend = "cmdstanr",
    chains = 2, cores = 2, seed = 101, refresh = 0, silent = 2
  )
  return(fit)
}
```

`fit_model()` picks the data and formula of each fit.

Code

``` r

fit_model <- function(scenario, model) {
  stacked <- date_pairs(line_lists[[scenario]])
  if (model == "epidist, per delay") {
    out <- stacked |>
      distinct(delay) |>
      arrange(delay) |>
      pull(delay) |>
      set_names() |>
      map(\(d) fit_delay(as_marginal(filter(stacked, delay == d))))
  } else if (model == "epidist, joint") {
    out <- fit_delay(
      as_marginal(stacked), bf(mu ~ 0 + delay, sigma ~ 0 + delay)
    )
  } else {
    out <- fit_delay(epidisttree_data[[scenario]])
  }
  return(out)
}
scenario_levels <- names(line_lists)
model_levels <- c("epidist, per delay", "epidist, joint", "epidisttree")
fits <- expand_grid(scenario = scenario_levels, model = model_levels) |>
  filter(!(scenario == "One delay" & model == "epidist, joint")) |>
  mutate(fit = map2(scenario, model, fit_model))
```

Every fit uses its default `max_delay`. For `epidisttree` with missing
and wrong dates these are 23 days for onset to hosp and 37 days for hosp
to death.

## 4 Estimates

This section compares the estimates of every fit with the truth, one
scenario at a time.

Click to expand for code to collect and plot the estimates

Code

``` r

delay_draws <- function(fit, model) {
  if (model == "epidist, per delay") {
    out <- fit |>
      imap(\(f, d) mutate(delay_summary_draws(f, ndraws = 200), delay = d)) |>
      bind_rows()
  } else if (model == "epidist, joint") {
    rows <- epidist_strata(fit) |>
      distinct(delay, .keep_all = TRUE)
    out <- delay_summary_draws(fit, newdata = rows, ndraws = 200)
  } else {
    out <- epidisttree_delay_summary_draws(fit, ndraws = 200)
  }
  out <- out |>
    ungroup() |>
    distinct(.draw, delay, .keep_all = TRUE) |>
    select(.draw, delay, mean, sd)
  return(out)
}
draws <- fits |>
  mutate(draws = map2(fit, model, delay_draws)) |>
  select(scenario, model, draws) |>
  unnest(draws) |>
  pivot_longer(c(mean, sd), names_to = "summary", values_to = "value") |>
  mutate(
    scenario = factor(scenario, scenario_levels),
    model = factor(model, model_levels),
    delay = factor(delay, pull(truth, delay))
  )
summaries <- draws |>
  group_by(scenario, model, delay, summary) |>
  median_qi(value, .width = 0.9) |>
  ungroup()
```

Code

``` r

truth_long <- truth |>
  pivot_longer(c(mean, sd), names_to = "summary", values_to = "value") |>
  mutate(delay = factor(delay, pull(truth, delay)))
p_estimates <- ggplot(draws, aes(x = value, y = model, colour = model)) +
  geom_vline(
    data = truth_long, aes(xintercept = value),
    linetype = "dashed", colour = "grey50"
  ) +
  stat_pointinterval(.width = c(0.66, 0.9)) +
  facet_grid(
    rows = vars(scenario), cols = vars(delay, summary),
    scales = "free_x", labeller = label_wrap_gen(width = 20)
  ) +
  scale_y_discrete(limits = rev) +
  scale_colour_epidist() +
  labs(x = "Days", y = NULL) +
  theme_epidist() +
  theme(legend.position = "none")
```

[`delay_summary_draws()`](https://epidist.epinowcast.org/reference/delay_summary_draws.html)
gives draws of the `epidist` delays, and
[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md)
those of the `epidisttree` delays.

![Posterior median and 66% and 90% credible intervals of the mean and
standard deviation of each delay, by scenario and fit. The dashed lines
are the true values.](figures/joint-delays-estimates-plot-1.png)

Figure 4.1: Posterior median and 66% and 90% credible intervals of the
mean and standard deviation of each delay, by scenario and fit. The
dashed lines are the true values.

Figure [4.1](#fig:estimates-plot) shows the estimates in every scenario,
and Table [4.1](#tab:estimates) gives the numbers.

| Scenario | Fit | onset to hosp, mean | onset to hosp, sd | hosp to death, mean | hosp to death, sd |
|:---|:---|:---|:---|:---|:---|
| One delay | epidist, per delay | 5.1 (4.9 to 5.3) | 3.1 (2.9 to 3.4) |  |  |
| One delay | epidisttree | 5.1 (4.9 to 5.3) | 3.1 (2.9 to 3.4) |  |  |
| Chain | epidist, per delay | 5.1 (4.9 to 5.3) | 3.1 (2.8 to 3.4) | 10.2 (9.9 to 10.6) | 4.9 (4.6 to 5.3) |
| Chain | epidist, joint | 5.1 (4.9 to 5.3) | 3.1 (2.9 to 3.4) | 10.3 (10.0 to 10.6) | 4.9 (4.6 to 5.3) |
| Chain | epidisttree | 5.1 (4.9 to 5.3) | 3.1 (2.9 to 3.4) | 10.3 (9.9 to 10.6) | 5.0 (4.6 to 5.3) |
| Chain, missing and wrong dates | epidist, per delay | 6.3 (5.8 to 6.9) | 5.2 (4.4 to 6.1) | 11.1 (10.6 to 11.6) | 6.3 (5.7 to 7.2) |
| Chain, missing and wrong dates | epidist, joint | 6.4 (5.9 to 6.9) | 5.3 (4.6 to 6.0) | 11.2 (10.6 to 11.8) | 6.3 (5.7 to 7.1) |
| Chain, missing and wrong dates | epidisttree | 5.1 (4.8 to 5.4) | 3.0 (2.6 to 3.4) | 10.0 (9.6 to 10.6) | 4.9 (4.4 to 5.5) |

Table 4.1: Posterior median and 90% interval of the mean and standard
deviation of each delay, in days, by scenario and fit. {.table}

- With one delay and true dates the two packages agree. With both dates
  recorded, each person’s term in `epidisttree` is that of the `epidist`
  marginal model, as the [ecosystem
  article](https://epidisttree.epinowcast.org/articles/ecosystem.html#epidist-models)
  sets out.
- With the chain and true dates all three fits agree, with medians
  within 0.1 days for every delay.
- With missing and wrong dates, `epidist` uses only the pairs with both
  dates recorded, 279 for onset to hospitalisation and 280 for
  hospitalisation to death, out of 585 people. `epidisttree` uses every
  recorded date.
- Of those pairs, 18 and 17 hold a wrong date, which `epidist` fits as a
  delay. This lengthens both delays and widens their spread, so the mean
  onset to hospitalisation is 6.3 (90% interval 5.8 to 6.9) days against
  a true 5.
- `epidisttree` gives each recorded date a probability of being wrong,
  so its estimates stay near the true means and standard deviations.
- Fitting the `epidist` delays jointly gives the same bias.

## 5 Shared and per-delay parameters

This section shows how each package lets the parameters of several
delays share or differ.

Both packages fit several delays in one model. In the joint `epidist`
fit, one formula covers every delay. For example, with an `age` column
in the stacked pairs:

Code

``` r

bf(mu ~ 0 + delay + age, sigma ~ 0 + delay)
```

This gives each delay its own intercept and one age effect for both. A
term without `delay` is shared by all of them, and an interaction with
`delay` lets it differ. `mu ~ 0 + delay + delay:age` gives each delay
its own age effect.

In `epidisttree` each delay has its own parameters, and each takes its
own formula. For example, to let only hospitalisation to death depend on
age:

Code

``` r

bf(mu ~ 1, muhospdeath ~ age)
```

In `epidisttree`, `mu` and `sigma` belong to the first delay, and the
parameters of the other delays are suffixed with the delay name. Onset
to hospitalisation keeps one intercept, and the mean log of
hospitalisation to death varies with age.

## 6 When to model delays jointly

- When every date is recorded and right, `epidist` per delay, `epidist`
  jointly and `epidisttree` give the same delays (Table
  [4.1](#tab:estimates)), so `epidist` is the simpler choice.
- When dates in a chain are missing or wrong, in this simulation
  `epidisttree` recovers the delays and `epidist` overstates them,
  whether fitted per delay or jointly (Figure
  [4.1](#fig:estimates-plot)).
- Fit `epidist` jointly to share effects between delays. Fit
  `epidisttree` to use every date of a chain and model wrong dates.
- Neither estimates incidence. When delays and case counts have to be
  estimated together, for example to nowcast cases that are not yet
  reported, see `epinowcast` ([Abbott et al. 2024](#ref-epinowcast)) and
  `EpiNow2` ([Abbott et al. 2026](#ref-epinow2)).
- Park et al. ([2024](#ref-park2024estimating)) review delay estimation
  and Charniga et al. ([2024](#ref-charniga2024best)) give a checklist
  for applied work.

## 7 Limits

- Each scenario uses one simulated line list and one seed.
- There is no right censoring or truncation. The [real-time
  article](https://epidisttree.epinowcast.org/articles/real-time.md)
  covers both.
- Incidence is flat, so the prior on onset dates plays no part. The
  [growth-rates
  article](https://epidisttree.epinowcast.org/articles/growth-rates.md)
  covers growth and decline.
- For `epidist` we drop pairs with a negative delay rather than model
  them.
- Every delay is lognormal, in the simulation and in the fits.

## References

Abbott, Sam, Joel Hellewell, Katharine Sherratt, et al. 2026. *EpiNow2:
Estimate Real-Time Case Counts and Time-Varying Epidemiological
Parameters*. <https://doi.org/10.5281/zenodo.3957489>.

Abbott, Sam, Adrian Lison, Sebastian Funk, et al. 2024. *Epinowcast:
Flexible Hierarchical Nowcasting*.
<https://doi.org/10.5281/zenodo.5637165>.

Charniga, Kelly et al. 2024. “Best Practices for Estimating and
Reporting Epidemiological Delay Distributions of Infectious Diseases.”
*PLOS Computational Biology* 20 (10): e1012520.
<https://doi.org/10.1371/journal.pcbi.1012520>.

Howes, Adam, Sang Woo Park, and Sam Abbott. 2026. *Epidist: Estimate
Epidemiological Delay Distributions with ’Brms’*.
<https://doi.org/10.5281/zenodo.14213017>.

Knock, Ed, and Rebecca Nash. 2026. *Chronofix: Probabilistic Line List
Date Correction and Delay Estimation*.
<https://github.com/epic-ic/chronofix>.

Park, Sang Woo et al. 2024. “Estimating Epidemiological Delay
Distributions for Infectious Diseases.” *medRxiv*, ahead of print.
<https://doi.org/10.1101/2024.01.12.24301247>.

Ward, Thomas, Rachel Christie, Robert S Paton, Fergus Cumming, and
Christopher E Overton. 2022. “Transmission Dynamics of Monkeypox in the
United Kingdom: Contact Tracing Study.” *BMJ* 379.
<https://doi.org/10.1136/bmj-2022-073153>.
