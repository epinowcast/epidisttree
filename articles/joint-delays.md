# When to model delays jointly

## 1 Introduction

This article is for users with several delays per person who want to
choose between fitting each delay on its own and fitting them jointly.
For a first fit, see the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md)
instead.

Fitting each delay on its own is often fine. It is simple and fast, and
with complete and right dates it gives the same delays as a joint model.
We show where it stops being fine, and where each package fits.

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

1.  Simulate onset, hospital admission and death dates.
2.  Fit one delay and a chain of two delays, from true and recorded
    dates.
3.  Fit each with `epidist` per delay, `epidist` per delay after
    cleaning the pairs, `epidist` jointly and `epidisttree`.
4.  Compare the estimates with each other and with the truth.

### 1.2 What you will learn

- How to fit one delay and a chain of delays with `epidist` and
  `epidisttree`.
- How each package lets the parameters of several delays share or
  differ.
- How the estimates compare with each other and the truth, with and
  without missing and wrong dates.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md) and
the [model
vignette](https://epidisttree.epinowcast.org/articles/model.md). The
`epidist` [getting started
vignette](https://epidist.epinowcast.org/articles/epidist.html) fits one
delay. The [epidisttree and chronofix
article](https://epidisttree.epinowcast.org/articles/chronofix.md) and
the [epinowcast ecosystem
article](https://epidisttree.epinowcast.org/articles/ecosystem.md) place
`epidisttree` among the other tools. The fits use the `cmdstanr`
backend, so they need CmdStan, as the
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

The line list holds 580 people. Of their 1740 dates, 1258 are recorded
and 54 of those are wrong.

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
# The pairs of dates of each delay, negative delays included.
all_pairs <- function(line_list) {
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
    filter(!is.na(pdate), !is.na(sdate)) |>
    mutate(days = as.numeric(sdate - pdate))
  return(out)
}
# Drops negative delays, then delays above the 99th percentile of the
# recorded delays of each delay. It returns the pairs left and the counts.
clean_pairs <- function(line_list) {
  pairs <- all_pairs(line_list) |>
    mutate(
      limit = quantile(days, 0.99, names = FALSE), .by = delay
    ) |>
    mutate(
      dropped = case_when(
        days < 0 ~ "negative", days > limit ~ "above", .default = "kept"
      )
    )
  counts <- pairs |>
    summarise(
      pairs = n(), negative = sum(dropped == "negative"),
      above = sum(dropped == "above"), limit = first(limit), .by = delay
    )
  kept <- pairs |>
    filter(dropped == "kept") |>
    select(id, delay, pdate, sdate) |>
    mutate(obs_date = max(sdate) + 365)
  return(list(pairs = kept, counts = counts))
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
delay, which `epidist` cannot fit, so we drop those pairs. The cleaned
`epidist` fit also drops pairs above the 99th percentile of the recorded
delays of each delay, as a wrong date can give a very long delay. It
then fits each delay as the per delay fit does. This removes some wrong
dates without knowing which, and is one cleaning rule among many. The
joint `epidist` fit stacks the pairs of both delays, and
`mu ~ 0 + delay` and `sigma ~ 0 + delay` give each delay its own
parameters.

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
  if (model %in% c("epidist, per delay", "epidist, cleaned")) {
    if (model == "epidist, cleaned") {
      stacked <- pluck(clean_pairs(line_lists[[scenario]]), "pairs")
    }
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
model_levels <- c(
  "epidist, per delay", "epidist, cleaned", "epidist, joint", "epidisttree"
)
fits <- expand_grid(scenario = scenario_levels, model = model_levels) |>
  filter(!(scenario == "One delay" & model == "epidist, joint")) |>
  mutate(fit = map2(scenario, model, fit_model))
```

Every fit uses its default `max_delay`. For `epidisttree` with missing
and wrong dates these are 21 days for onset to hosp and 35 days for hosp
to death.

## 4 Estimates

This section compares the estimates of every fit with the truth, one
scenario at a time.

Click to expand for code to collect and plot the estimates

Code

``` r

delay_draws <- function(fit, model) {
  if (model %in% c("epidist, per delay", "epidist, cleaned")) {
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
# Seconds of sampling and the smallest bulk effective sample size of the
# delay parameters, over the fits of a model.
fit_list <- function(x) {
  return(if (is.list(x) && !inherits(x, "brmsfit")) x else list(x))
}
fit_seconds <- function(x) {
  out <- map_dbl(fit_list(x), \(f) max(rowSums(rstan::get_elapsed_time(f$fit))))
  return(sum(out))
}
fit_ess <- function(x) {
  out <- map_dbl(fit_list(x), \(f) {
    d <- posterior::subset_draws(
      posterior::as_draws_df(f), variable = "^b_", regex = TRUE
    )
    keep <- posterior::variables(d)
    keep <- keep[!grepl("perror|pmiss|ppath|lroot", keep)]
    d <- posterior::subset_draws(d, variable = keep)
    return(min(posterior::summarise_draws(d, "ess_bulk")$ess_bulk))
  })
  return(min(out))
}
speed <- fits |>
  mutate(
    seconds = map_dbl(fit, fit_seconds),
    ess = map_dbl(fit, fit_ess),
    ess_per_second = ess / seconds
  ) |>
  select(scenario, model, seconds, ess_per_second)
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
    scales = "free", space = "free_y",
    labeller = label_wrap_gen(width = 20)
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

With no missing or wrong dates, `epidist` per delay, `epidist` jointly
and `epidisttree` agree in every scenario (Figure
[4.1](#fig:estimates-plot)). The cleaned `epidist` fit sits below them,
as cleaning drops the longest true delays too. In the chain its mean
onset to hospitalisation is 4.9 (90% interval 4.7 to 5.1) days against a
true 5. With missing and wrong dates, `epidist` uses only the pairs with
both dates recorded, and fits a wrong date as a delay. This lengthens
onset to hospitalisation and widens its spread, so its mean is 5.7 (90%
interval 5.3 to 6.1) days against a true 5, whether fitted per delay or
jointly. For hospitalisation to death the `epidist` means are near the
true 10 days, with wide intervals, and the standard deviation is a
little high. Cleaning reduces this bias but does not remove it. The
cleaned `epidist` mean onset to hospitalisation is 5.3 (90% interval 4.9
to 5.6) days, against 5.7 (90% interval 5.3 to 6.1) before and a true 5.
Its standard deviation is 3.7 (90% interval 3.2 to 4.3) after cleaning,
against 4.6 (90% interval 4.1 to 5.3) before and a true 3. Wrong dates
inside the trimmed range still fit as delays. It also discards pairs:
Table [4.1](#tab:cleaning) shows how many. `epidisttree` uses every
recorded date and gives each a probability of being wrong, so its
estimates stay near the truth.

| Scenario | Delay | Pairs | Negative | Above the limit | Limit (days) |
|:---|:---|---:|---:|---:|---:|
| One delay | onset to hosp | 580 | 0 | 5 | 16 |
| Chain | hosp to death | 580 | 0 | 6 | 28 |
| Chain | onset to hosp | 580 | 0 | 5 | 16 |
| Chain, missing and wrong dates | hosp to death | 296 | 11 | 3 | 34 |
| Chain, missing and wrong dates | onset to hosp | 303 | 13 | 4 | 56 |

Table 4.1: Pairs of dates of each delay that the cleaned `epidist` fit
drops. The limit is the 99th percentile of the recorded delays. {.table}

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

## 6 When joint modelling matters

Independent fits are often fine, and the simplest choice is to fit each
delay with `epidist`. This section sets out where the evidence in this
article and the others points each way.

### 6.1 Independent fits are often enough

- When no dates are missing or wrong, `epidist` per delay, `epidist`
  jointly and `epidisttree` give the same delays (Figure
  [4.1](#fig:estimates-plot)).
- When a few dates are wrong, cleaning the pairs for `epidist` reduces
  the bias but does not remove it (Figure [4.1](#fig:estimates-plot)).
  Cleaned `epidist` gives 5.3 (90% interval 4.9 to 5.6) days for onset
  to hospitalisation, against 5.7 (90% interval 5.3 to 6.1) before and a
  true 5.
- `epidist` is much faster, and it has more families, covariates and
  fitting backends to hand. It gets about 72 to 396 times as many
  effective samples per second as `epidisttree` in these fits.
- Fit `epidist` jointly to share effects between delays.

### 6.2 Joint modelling matters when

- *A shared date is missing or wrong.* A missing hospitalisation date
  loses both the onset to hospitalisation and the hospitalisation to
  death pair. A wrong one biases both delays, and cleaning reduces this
  but does not remove it (Figure [4.1](#fig:estimates-plot)).
  `epidisttree` uses every recorded date and gives each a probability of
  being wrong.
- *Wrong dates hide in a long tail.* A wrong date looks like a long
  delay, so it is hard to clean where true delays are long. The [Ebola
  article](https://epidisttree.epinowcast.org/articles/ebola.md) shows
  this for hospitalisation to outcome report.
- *Delays are right truncated along a chain.* Every delay after the
  first is cut short by the extraction date in a different way, which
  the [real-time
  article](https://epidisttree.epinowcast.org/articles/real-time.md) and
  the [Ebola real-time
  article](https://epidisttree.epinowcast.org/articles/ebola-real-time.md)
  correct.
- *Outcomes are open, as for the case fatality ratio.* A case with no
  outcome yet is neither a death nor a recovery. The [cfrnow
  article](https://epidisttree.epinowcast.org/articles/cfrnow.md)
  compares `cfrnow` and `epidisttree` on this.

### 6.3 The cost

`epidisttree` costs more time because it sums over every possible set of
true dates. It earns this when one of the cases above applies. Neither
package estimates incidence. When delays and case counts have to be
estimated together, for example to nowcast cases that are not yet
reported, see `epinowcast` ([Abbott et al. 2024](#ref-epinowcast)) and
`EpiNow2` ([Abbott et al. 2026](#ref-epinow2)). For repeated
simulations, see the [chronofix
study](https://epidisttree.epinowcast.org/articles/chronofix-study.md),
and for the `epidist` side, the `epidist`
[documentation](https://epidist.epinowcast.org). Park et al.
([2024](#ref-park2024estimating)) review delay estimation and Charniga
et al. ([2024](#ref-charniga2024best)) give a checklist for applied
work.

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
- The cleaning limit is the 99th percentile of the recorded delays, so
  it drops about 1% of the true delays when no dates are missing or
  wrong.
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
