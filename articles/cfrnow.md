# epidisttree and cfrnow: the case fatality ratio and its delays

## 1 Introduction

This article is for users who want a case fatality ratio and the delays
to death and recovery from a line list, and who are choosing between
`cfrnow` and `epidisttree`. For a first `epidisttree` fit, see the
[getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md)
instead.

The *case fatality ratio* (CFR) is the share of cases who die. `cfrnow`
estimates it with a mixture cure model. Each case dies with probability
`prob`, after an onset to death delay, and otherwise recovers, after an
onset to recovery delay. A case with no outcome by the extraction date
is *right censored*: it may still die or recover. `cfrnow` sums over
both outcomes for such a case. `epidisttree` fits the same two delays as
two pathways, died and recovered, and adds missing and wrong dates. A
case whose outcome is not known is *open*: it may follow either pathway.
`epidisttree` sums over both pathways for an open case, weighted by the
pathway probabilities, so the CFR is the probability of the died
pathway.

We build up from a retrospective line list with every date right, to
real time, and then to missing and wrong dates.

### 1.1 What are we going to do in this article

1.  Simulate a growing outbreak with a CFR of 0.3 and lognormal delays
    from onset to death and from onset to recovery. Every scenario uses
    the same simulated people.
2.  Estimate the CFR three ways. The naive CFR is deaths over cases.
    `cfrnow` fits a mixture cure model, and `epidisttree` fits two
    pathways, died and recovered, with open cases. Both read each case’s
    outcome from its dates and also estimate the delays.
3.  Fit them retrospectively, once every outcome has happened, and to
    the line lists known on days 40 and 60 of the outbreak.
4.  Repeat with 20% of dates missing and 5% wrong.
5.  Compare the CFR and the mean delay from onset to death with the
    truth (Table [4.1](#tab:estimates)).

### 1.2 What you will learn

- With true dates and every outcome known, `cfrnow` and `epidisttree`
  agree and recover the true CFR of 0.3.
- In real time the naive CFR is too low, 0.17 on day 40, because cases
  with no outcome count as survivors. Both models correct for this.
- With missing and wrong dates in real time, `cfrnow` overstates the
  CFR, giving 0.50 (90% interval 0.37 to 0.59) on day 40, and lengthens
  the onset to death delay.
- With missing and wrong dates retrospectively, `cfrnow` counts deaths
  with a missing date as recoveries, so its CFR falls to 0.25 (90%
  interval 0.22 to 0.28).
- `epidisttree` stays near the truth with missing and wrong dates,
  giving 0.34 (90% interval 0.27 to 0.42) on day 40.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md) and
the [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.md). The
`cfrnow` [getting started
vignette](https://epiforecasts.io/cfrnow/articles/cfrnow.html) explains
its model.

### 1.4 Packages used in this article

Code

``` r

library(epidisttree)
library(cfrnow)
library(epidist)
library(brms)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(tidybayes)
```

## 2 Simulation

This section simulates the outbreak behind every scenario.

Onsets grow by 5% a day for 60 days. Each case dies with probability
0.3. Onset to death has a mean of 10 days and a standard deviation of 5.
Onset to recovery has a mean of 15 days and a standard deviation of 6.
On each extraction date, events after it are not yet recorded and cases
with a later onset are not in the line list. With missing and wrong
dates, each date is missing with probability 0.2 and wrong with
probability 0.05. A wrong date falls between the first onset day and the
extraction date.

Click to expand for code to simulate the line lists

Code

``` r

outcome_delays <- epidisttree_delays(
  from = c("onset", "onset"),
  to = c("death", "recovery"),
  pathway = list("died", "recovered")
)
truth <- tibble(
  quantity = c("CFR", "onset to death", "onset to recovery"),
  value = c(0.3, 10, 15)
)
sim_start <- as.Date("2025-01-01")
cut_days <- c("day 40" = 40, "day 60" = 60, final = Inf)
# The outbreak as recorded on one extraction date. The same seed gives the
# same people and true dates on every date.
simulate_outbreak <- function(cut, pmiss, perror) {
  set.seed(404)
  obs_date <- if (is.finite(cut)) sim_start + cut else NULL
  sim <- simulate_epidisttree(
    1000, outcome_delays,
    mean = c(10, 15), sd = c(5, 6),
    start = sim_start, end = sim_start + 60, pgrowth = 0.05,
    pathway_probs = c(0.3, 0.7), pmiss = pmiss, perror = perror,
    obs_date = obs_date, max_delay = Inf
  )
  return(sim)
}
```

[`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md)
gives the same outbreak for any extraction date with the same seed.

A case’s outcome is known on an extraction date only once it has
happened and its date is recorded. Both `cfrnow` and `epidisttree` read
it from the death and recovery dates.

Click to expand for code to build each line list

Code

``` r

errors <- "Missing and wrong dates"
scenarios <- bind_rows(
  tibble(
    scenario = "Retrospective", day = "final", pmiss = 0, perror = 0
  ),
  tibble(
    scenario = "Real time", day = c("day 40", "day 60"), pmiss = 0,
    perror = 0
  ),
  tibble(
    scenario = errors, day = names(cut_days), pmiss = 0.2, perror = 0.05
  )
) |>
  mutate(
    sim = pmap(list(day, pmiss, perror), \(day, pmiss, perror) {
      return(simulate_outbreak(cut_days[[day]], pmiss, perror))
    })
  )
# cfrnow's line list: a death or recovery date marks the outcome.
cfrnow_linelist <- function(sim) {
  out <- transmute(
    sim$observed,
    onset_date = onset, death_date = death, recovery_date = recovery
  )
  return(out)
}
```

The outbreak has 1000 cases, of whom 301 die. The line lists of days 40
and 60 hold 341 and 1000 cases.

## 3 Fits

This section fits `cfrnow` and `epidisttree` to each line list. Both
time deaths and recoveries, so they fit the same two outcomes.

Code

``` r

fit_cfrnow <- function(sim, day) {
  obs_time <- if (day == "final") NULL else sim_start + cut_days[[day]]
  cfr_data <- prepare_cfr_data(cfrnow_linelist(sim), obs_time = obs_time)
  fit <- fit_cfr(
    cfr_data,
    delay = LogNormal(meanlog = Normal(2, 1), sdlog = Normal(0.5, 0.3)),
    recovery_delay = LogNormal(
      meanlog = Normal(2, 1), sdlog = Normal(0.5, 0.3)
    ),
    backend = "cmdstanr", chains = 2, cores = 2, seed = 101, refresh = 0,
    silent = 2
  )
  return(fit)
}
```

`cfrnow` takes priors on the delays as `distspec` distributions. We give
both delays the same weak priors, and by default we assume a
`Beta(1, 1)` prior on the CFR. `recovery_delay` makes it time
recoveries.

`cfrnow` drops a death dated before onset and a death more than 60 days
after it, its default `max_delay`.

`epidisttree` takes `pathway = NA` for every case, so each case may
follow either pathway. A recorded death or recovery date then fixes the
pathway, and a case with neither stays open.

Code

``` r

fit_epidisttree <- function(sim, day) {
  obs_date <- if (day == "final") Inf else sim_start + cut_days[[day]]
  edt_data <- sim$observed |>
    mutate(pathway = NA_character_) |>
    as_epidist_tree_model(
      outcome_delays,
      pathway = "pathway", obs_date = obs_date, id = "id"
    )
  fast <- nzchar(Sys.getenv("EPIDISTTREE_FAST_KNIT"))
  fit <- epidist(
    edt_data,
    formula = bf(mu ~ 1, ppathrecovered ~ 1),
    family = lognormal(), backend = "cmdstanr",
    chains = if (fast) 1 else 2, cores = if (fast) 1 else 2,
    iter = if (fast) 500 else 2000, seed = 101, refresh = 0, silent = 2
  )
  return(fit)
}
```

“died” is the first pathway, so `ppathrecovered` is the log-odds of
recovery against death. A formula for `ppathrecovered` puts it in the
model even when no case is open.
[`epidisttree_pathway_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_pathway_draws.md)
gives the probability of each pathway, and the CFR is that of “died”.
Both delays use the default `max_delay`.

Code

``` r

fits <- scenarios |>
  mutate(
    cfrnow = map2(sim, day, fit_cfrnow),
    epidisttree = map2(sim, day, fit_epidisttree)
  )
```

Every fit is on the line list of its day, so the real-time fits see only
what was known then.

## 4 Estimates

This section compares the CFR and the mean delays with the truth, one
scenario at a time.

Click to expand for code to collect and plot the estimates

Code

``` r

cfrnow_draws <- function(fit) {
  out <- as_draws_df(fit) |>
    as_tibble() |>
    transmute(
      .draw,
      CFR = plogis(b_prob_Intercept),
      `onset to death` = exp(b_Intercept + exp(b_sigma_Intercept)^2 / 2),
      `onset to recovery` = exp(
        b_rmu_Intercept + exp(b_rsigma_Intercept)^2 / 2
      )
    ) |>
    pivot_longer(-.draw, names_to = "quantity")
  return(out)
}
epidisttree_draws <- function(fit) {
  delays <- epidisttree_delay_summary_draws(fit, ndraws = 500) |>
    ungroup() |>
    distinct(.draw, delay, .keep_all = TRUE) |>
    transmute(.draw, quantity = delay, value = mean)
  cfr <- epidisttree_pathway_draws(fit, ndraws = 500) |>
    filter(pathway == "died") |>
    distinct(.draw, .keep_all = TRUE) |>
    transmute(.draw, quantity = "CFR", value = prob)
  return(bind_rows(cfr, delays))
}
draws <- fits |>
  select(scenario, day, cfrnow, epidisttree) |>
  pivot_longer(c(cfrnow, epidisttree), names_to = "fit", values_to = "obj") |>
  filter(!map_lgl(obj, is.null)) |>
  mutate(draws = map2(obj, fit, \(obj, fit) {
    out <- if (fit == "cfrnow") cfrnow_draws(obj) else epidisttree_draws(obj)
    return(out)
  })) |>
  select(-obj) |>
  unnest(draws)
summaries <- draws |>
  group_by(scenario, day, fit, quantity) |>
  median_qi(value, .width = 0.9) |>
  ungroup()
```

Code

``` r

plot_draws <- draws |>
  mutate(
    scenario = factor(scenario, unique(scenarios$scenario)),
    day = factor(day, names(cut_days))
  )
p_estimates <- ggplot(
  plot_draws, aes(x = value, y = day, colour = fit)
) +
  geom_vline(
    data = truth, aes(xintercept = value),
    linetype = "dashed", colour = "grey50"
  ) +
  stat_pointinterval(
    .width = c(0.66, 0.9), position = position_dodge(width = 0.5)
  ) +
  facet_grid(
    rows = vars(scenario), cols = vars(quantity), scales = "free_x"
  ) +
  scale_y_discrete(limits = rev) +
  scale_colour_epidist() +
  labs(x = NULL, y = NULL, colour = NULL) +
  theme_epidist()
```

![Posterior median and 66% and 90% credible intervals of the CFR and of
the mean of each delay in days, by scenario, day and fit. The dashed
lines are the true values.](figures/cfrnow-estimates-plot-1.png)

Figure 4.1: Posterior median and 66% and 90% credible intervals of the
CFR and of the mean of each delay in days, by scenario, day and fit. The
dashed lines are the true values.

Figure [4.1](#fig:estimates-plot) shows the estimates in every scenario,
and Table [4.1](#tab:estimates) gives the numbers.

| Scenario | Day | Naive CFR | cfrnow CFR | epidisttree CFR | cfrnow death (days) | epidisttree death (days) |
|:---|:---|:---|:---|:---|:---|:---|
| Retrospective | final | 0.30 | 0.30 (0.28 to 0.32) | 0.30 (0.28 to 0.32) | 10.3 (9.9 to 10.8) | 10.3 (9.9 to 10.8) |
| Real time | day 40 | 0.17 | 0.32 (0.26 to 0.38) | 0.32 (0.25 to 0.38) | 11.1 (9.6 to 13.0) | 11.1 (9.5 to 13.5) |
| Real time | day 60 | 0.18 | 0.30 (0.27 to 0.33) | 0.30 (0.27 to 0.33) | 10.3 (9.6 to 11.1) | 10.3 (9.6 to 11.2) |
| Missing and wrong dates | day 40 | 0.16 | 0.50 (0.37 to 0.59) | 0.34 (0.27 to 0.42) | 41.9 (26.2 to 69.6) | 12.6 (9.9 to 19.0) |
| Missing and wrong dates | day 60 | 0.17 | 0.46 (0.41 to 0.50) | 0.30 (0.27 to 0.34) | 42.5 (33.3 to 56.4) | 11.0 (9.9 to 12.4) |
| Missing and wrong dates | final | 0.25 | 0.25 (0.22 to 0.28) | 0.30 (0.27 to 0.33) | 10.7 (10.0 to 11.5) | 10.5 (9.7 to 11.2) |

Table 4.1: Posterior median and 90% interval of the CFR and of the mean
delay from onset to death, in days, by scenario and day. The naive CFR
is deaths over cases. Figure [4.1](#fig:estimates-plot) also shows the
delay to recovery. {.table style="width:100%;"}

- The `epidisttree` CFR intervals cover the true 0.3 in every scenario
  and on every day.
- With missing and wrong dates, the `cfrnow` CFR falls below 0.3
  retrospectively and rises above it in real time.
- With true dates both fits put the mean onset to recovery slightly
  below its true 15 days.

### 4.1 Retrospective

- With true dates both fits recover the true CFR and the true mean onset
  to death, with the same intervals.
- The naive CFR is also right here, 0.30, because every outcome has
  happened.

### 4.2 Real time

- The naive CFR is too low early, 0.17 on day 40, because cases with no
  outcome count as survivors.
- Both models sum over the two outcomes for a case with no outcome yet,
  so with true dates they agree.
- Their intervals are wide on day 40 and narrow by day 60, as more
  outcomes become known.

### 4.3 Missing and wrong dates

- A death whose date is missing looks to `cfrnow` like a case with no
  outcome. Retrospectively it counts as a recovery, so the CFR falls to
  0.25 (90% interval 0.22 to 0.28), against a true 0.3.
- `epidisttree` keeps such a case open, and the missing onset dates tell
  it how often a date is missing, so it gives 0.30 (90% interval 0.27 to
  0.33).
- In real time a recovery whose date is missing stays without an
  outcome. `cfrnow` reads a case that stays without an outcome for long
  as more likely to die, as its [getting started
  vignette](https://epiforecasts.io/cfrnow/articles/cfrnow.html#recovery-timing)
  notes. Its CFR is too high, 0.50 (90% interval 0.37 to 0.59) on day
  40.
- Wrong death dates far after onset lengthen the `cfrnow` mean onset to
  death to 41.9 (90% interval 26.2 to 69.6) days on day 40, against a
  true 10.
- `epidisttree` reads an open case as possibly missing its outcome date,
  and gives each recorded date a probability of being wrong. Its
  estimates stay near the truth, with a CFR of 0.34 (90% interval 0.27
  to 0.42) on day 40.

## 5 Limits

- Each scenario uses one simulated line list and one seed.
- The CFR is constant over time.
- The probability that a date is missing is shared by every event, so
  missing onsets tell `epidisttree` how often an outcome date is
  missing. If outcome dates go missing more often than onsets, that
  needs a `pmiss` offset with a prior.
- Every delay is lognormal, in the simulation and in the fits.

## References
