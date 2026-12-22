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

We fit a line list with no missing or wrong dates and one with missing
and wrong dates, each on day 40, day 60 and at a final cut once every
outcome has happened.

### 1.1 What are we going to do in this article

1.  Simulate a growing outbreak with known delays and a known CFR.
2.  Estimate the CFR with the naive ratio, `cfrnow` and `epidisttree`.
3.  Fit each on day 40, day 60 and at the final cut, with and without
    missing and wrong dates.
4.  Compare the CFR and the delay from onset to death with the truth.

### 1.2 What you will learn

- How `cfrnow` and `epidisttree` estimate the case fatality ratio from
  the same line list.
- How the naive CFR, `cfrnow` and `epidisttree` compare as more outcomes
  become known.
- How missing and wrong dates change each estimate.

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
    scenario = "No missing or wrong dates", day = names(cut_days), pmiss = 0,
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
# The same line list cleaned as in the joint delays article. A record is
# dropped if a recorded delay from onset is negative, or above the 99th
# percentile of that delay among the recorded delays of the line list.
clean_linelist <- function(sim) {
  ll <- cfrnow_linelist(sim) |>
    mutate(
      death_days = as.numeric(death_date - onset_date),
      recovery_days = as.numeric(recovery_date - onset_date)
    )
  limit <- \(x) quantile(x, 0.99, na.rm = TRUE, names = FALSE)
  limits <- c(limit(ll$death_days), limit(ll$recovery_days))
  negative <- (!is.na(ll$death_days) & ll$death_days < 0) |
    (!is.na(ll$recovery_days) & ll$recovery_days < 0)
  above <- !negative &
    ((!is.na(ll$death_days) & ll$death_days > limits[1]) |
      (!is.na(ll$recovery_days) & ll$recovery_days > limits[2]))
  counts <- tibble(
    records = nrow(ll), negative = sum(negative), above = sum(above)
  )
  kept <- ll[!negative & !above, names(cfrnow_linelist(sim))]
  return(list(data = kept, counts = counts))
}
```

The outbreak has 1000 cases, of whom 301 die. The line lists of days 40
and 60 hold 341 and 1000 cases when no dates are missing or wrong.

## 3 Fits

This section fits `cfrnow` and `epidisttree` to each line list. Both
time deaths and recoveries, so they fit the same two outcomes.

Code

``` r

fit_cfrnow <- function(sim, day, clean = FALSE) {
  obs_time <- if (day == "final") NULL else sim_start + cut_days[[day]]
  linelist <- if (clean) clean_linelist(sim)$data else cfrnow_linelist(sim)
  cfr_data <- prepare_cfr_data(linelist, obs_time = obs_time)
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
after it, its default `max_delay`. `cfrnow, cleaned` first drops the
records of the line list a user might distrust, those with a negative
delay from onset and those above the 99th percentile of each delay among
the recorded delays on that day. It then fits `cfrnow` as before.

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
    cfrnow_cleaned = map2(sim, day, \(sim, day) fit_cfrnow(sim, day, TRUE)),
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
  select(scenario, day, cfrnow, cfrnow_cleaned, epidisttree) |>
  pivot_longer(
    c(cfrnow, cfrnow_cleaned, epidisttree),
    names_to = "fit", values_to = "obj"
  ) |>
  filter(!map_lgl(obj, is.null)) |>
  mutate(draws = map2(obj, fit, \(obj, fit) {
    out <- if (fit == "epidisttree") {
      epidisttree_draws(obj)
    } else {
      cfrnow_draws(obj)
    }
    return(out)
  })) |>
  mutate(fit = recode(fit, cfrnow_cleaned = "cfrnow, cleaned")) |>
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
    day = factor(day, names(cut_days)),
    fit = factor(fit, c("cfrnow", "cfrnow, cleaned", "epidisttree"))
  )
# The naive CFR, deaths over cases, for the CFR panels.
naive <- scenarios |>
  transmute(
    scenario = factor(scenario, unique(scenarios$scenario)),
    day = factor(day, names(cut_days)), quantity = "CFR",
    value = map_dbl(sim, \(s) mean(!is.na(s$observed$death)))
  )
p_estimates <- ggplot(
  plot_draws, aes(x = value, y = day, colour = fit)
) +
  geom_vline(
    data = truth, aes(xintercept = value),
    linetype = "dashed", colour = "grey50"
  ) +
  geom_point(
    data = naive, aes(x = value, y = day), inherit.aes = FALSE,
    shape = 4, size = 2.5, colour = "grey30"
  ) +
  stat_pointinterval(
    .width = c(0.66, 0.9), position = position_dodge(width = 0.5)
  ) +
  # Each panel has its own axes, so a scenario shows only the days it was
  # fitted on and one wide estimate does not squeeze the others.
  facet_wrap(vars(scenario, quantity), ncol = 3, scales = "free") +
  scale_y_discrete(limits = rev) +
  scale_colour_epidist() +
  labs(x = NULL, y = NULL, colour = NULL) +
  theme_epidist()
```

![Posterior median and 66% and 90% credible intervals of the CFR and of
the mean of each delay in days, by scenario, day and fit. The dashed
lines are the true values and the crosses the naive CFR, deaths over
cases.](figures/cfrnow-estimates-plot-1.png)

Figure 4.1: Posterior median and 66% and 90% credible intervals of the
CFR and of the mean of each delay in days, by scenario, day and fit. The
dashed lines are the true values and the crosses the naive CFR, deaths
over cases.

Figure [4.1](#fig:estimates-plot) shows the estimates on each day, with
and without missing and wrong dates.

With no missing or wrong dates, `cfrnow` and `epidisttree` agree on
every day. Both correct the naive CFR, which is too low while outcomes
are still to come, and their intervals narrow as outcomes become known.

With missing and wrong dates the two part. `cfrnow` reads a death with a
missing date as a case with no outcome, so its CFR is too low at the
final cut and too high in real time. A case that stays without an
outcome for long looks more likely to die (see its [getting started
vignette](https://epiforecasts.io/cfrnow/articles/cfrnow.html#recovery-timing)).
Wrong death dates also lengthen its delay to death. `epidisttree` keeps
such cases open and gives each recorded date a probability of being
wrong, so its CFR stays near the true 0.3 on every day, 0.32 (90%
interval 0.25 to 0.39) on day 40.

Cleaning the line list for `cfrnow` does not fix this. On day 40 its CFR
is 0.50 (90% interval 0.40 to 0.58) after cleaning, against 0.49 (90%
interval 0.39 to 0.57) before. Its mean onset to death on day 60 is 57.1
(90% interval 42.9 to 79.6) days after cleaning, against 55.1 (90%
interval 41.9 to 78.9) before and a true 10. Cleaning drops a few
records (Table [4.1](#tab:cleaning)), but not the cases whose deaths are
missing, which are the cause. With no missing or wrong dates cleaning
lowers the mean onset to death a little, from 9.9 (90% interval 9.5 to
10.4) to 9.8 (90% interval 9.3 to 10.2) days at the final cut, as it
drops the longest true delays.

| Scenario | Day | Records | Negative delay | Above the 99th percentile |
|:---|:---|---:|---:|---:|
| No missing or wrong dates | day 40 | 341 | 0 | 2 |
| No missing or wrong dates | day 60 | 1000 | 0 | 6 |
| No missing or wrong dates | final | 1000 | 0 | 10 |
| Missing and wrong dates | day 40 | 302 | 4 | 2 |
| Missing and wrong dates | day 60 | 868 | 12 | 4 |
| Missing and wrong dates | final | 954 | 31 | 7 |

Table 4.1: Records of each line list that the cleaning drops for
`cfrnow, cleaned`. {.table}

## 5 Limits

- Each scenario uses one simulated line list and one seed.
- The CFR is constant over time.
- The probability that a date is missing is shared by every event, so
  missing onsets tell `epidisttree` how often an outcome date is
  missing. If outcome dates go missing more often than onsets, that
  needs a `pmiss` offset with a prior.
- Every delay is lognormal, in the simulation and in the fits.

## References
