# Events shared by several delays

## 1 Introduction

This article is for people whose line lists have short delays and
missing middle events, such as hospital admissions. A person’s true
dates are whole days, but each event happens at some time within its
day. An event in the middle of a chain has one time within its day,
shared by the delay into it and the delay out of it. When that event is
unrecorded and the person has records on both sides of it, the default
`quad_nodes = 1` treats its time within the day as independent for each
delay. That adds variance to the modelled delays, so the estimated
standard deviations are too small when the delays are short. Setting
`quad_nodes = 5` integrates over the shared time. The [model
article](https://epidisttree.epinowcast.org/articles/model.html#quadrature)
gives the maths and a figure of how the two differ. Here we simulate
line lists with delays of different spread, fit the default and five
nodes to each, and compare the estimates and the cost.

### 1.1 What are we going to do in this article

1.  Simulate line lists that differ only in the spread of the delays,
    with many missing admissions.
2.  Fit each with the default and with five nodes.
3.  Compare the estimated standard deviations with the truth.
4.  Compare the cost of each fit.

### 1.2 What you will learn

- When an unrecorded shared event biases the delays.
- How to set the number of nodes.
- What five nodes cost.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md) and
the [shared events
section](https://epidisttree.epinowcast.org/articles/model.html#quadrature)
of the model article. The [missing and wrong dates
article](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.md)
covers other settings for missing dates.

### 1.4 Packages used in this article

We use `epidisttree`, `epidist`, CmdStan, `brms`, `posterior`, `dplyr`,
`tidyr`, `purrr`, `ggplot2` and `tidybayes`.

Code

``` r

library(epidisttree)
library(epidist)
library(brms)
library(posterior)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(tidybayes)
```

## 2 Simulated line lists

This section simulates five line lists. Each follows people from onset
to report, from onset to hospital admission, and from admission to
death. Admission is the shared event, as it sits between onset and
death. The lists differ only in the standard deviation of every delay,
which is 0.2, 0.3, 0.5, 0.8 or 2 days. The largest is closer to real
delays, which often have a standard deviation of 2 to 4 days. The delay
means are 1.5, 2 and 3 days. Admission is missing for 60% of people and
each other date for 5%. Every recorded date is right, and each list
holds 2000 people with onsets spread evenly over 90 days.

Click to expand for code to simulate the line lists

Code

``` r

delays <- epidisttree_delays(
  c("onset", "onset", "hosp"), c("report", "hosp", "death"),
  name = c("report", "hosp", "death")
)
delay_names <- c("onset to report", "onset to hosp", "hosp to death")
sds <- c(0.2, 0.3, 0.5, 0.8, 2)
start <- as.Date("2025-01-01")
end <- start + 89
simulate_line_list <- function(sd, seed) {
  set.seed(seed)
  sim <- simulate_epidisttree(
    2000, delays,
    mean = c(1.5, 2, 3), sd = rep(sd, 3),
    start = start, end = end,
    pmiss = c(onset = 0.05, report = 0.05, hosp = 0.6, death = 0.05),
    perror = 0, obs_date = end, max_delay = 20
  )
  out <- sim |>
    pluck("observed") |>
    mutate(id = row_number())
  return(out)
}
line_lists <- map2(sds, seq_along(sds), simulate_line_list) |>
  set_names(sds)
```

Of the 1067 to 1091 people in each list with no recorded admission, all
have a date before it and a date after it. These are the people for whom
the shared time within the day matters.

## 3 Fits

This section fits the daily model and the model with five nodes to every
line list. The `daily` model is the default, with `quad_nodes = 1`, and
`5 nodes` sets `quad_nodes = 5`. The two share every other setting. Each
fit runs two chains with a lognormal delay, a uniform prior on onset
dates, and its own probability that an admission is missing.

Click to expand for code to fit and summarise a model

Code

``` r

fit_nodes <- function(sd, nodes) {
  model_data <- as_epidist_tree_model(
    line_lists[[as.character(sd)]], delays,
    obs_date = end, date_min = start, primary = "uniform",
    quad_nodes = nodes, id = "id"
  )
  fit <- epidist(
    model_data,
    formula = bf(mu ~ 1, pmisshosp ~ 1), family = lognormal(),
    backend = "cmdstanr", chains = 2, cores = 2, seed = 1,
    refresh = 0, silent = 2
  )
  draws <- epidisttree_delay_summary_draws(fit) |>
    filter(delay %in% delay_names) |>
    select(delay, .draw, mean, sd)
  # Seconds of sampling per gradient evaluation, over both chains.
  elapsed <- rstan::get_elapsed_time(fit$fit)
  gradients <- sum(nuts_params(fit, pars = "n_leapfrog__")$Value)
  return(list(
    draws = draws,
    per_gradient = sum(elapsed[, "sample"]) / gradients
  ))
}
```

Code

``` r

# Any other model adds a row to `models` and a method to `fit_nodes()`.
models <- tibble(
  model = factor(c("daily", "5 nodes"), c("daily", "5 nodes")),
  nodes = c(1L, 5L)
)
fits <- expand_grid(true_sd = sds, models) |>
  mutate(
    res = parallel::mclapply(
      seq_len(n()), \(i) fit_nodes(true_sd[i], nodes[i]), mc.cores = 2
    )
  )
# A fit that fails, or a forked worker that is killed, returns no draws.
stopifnot(
  "a fit did not return draws" = all(map_lgl(fits$res, \(x) is.list(x)))
)
```

The ten fits run two at a time.

## 4 Delays

This section compares the estimated standard deviations with the truth.

Code

``` r

fits |>
  mutate(draws = map(res, "draws")) |>
  select(true_sd, model, draws) |>
  unnest(draws) |>
  mutate(relative_sd = sd / true_sd) |>
  ggplot(aes(x = relative_sd, y = model, colour = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  stat_pointinterval(.width = c(0.66, 0.95)) +
  facet_wrap(
    vars(true_sd, delay), ncol = length(delay_names), scales = "free_x",
    labeller = label_both
  ) +
  scale_y_discrete(limits = rev) +
  scale_colour_epidist() +
  labs(x = "Standard deviation as a share of its true value", y = NULL) +
  theme_epidist() +
  theme(legend.position = "none")
```

![Posterior median and 66% and 95% credible intervals of the standard
deviation of each delay as a share of its true value, by true standard
deviation and model. The dashed lines mark the true value, at 1. Each
panel has its own scale.](figures/shared-events-delays-plot-1.png)

Figure 4.1: Posterior median and 66% and 95% credible intervals of the
standard deviation of each delay as a share of its true value, by true
standard deviation and model. The dashed lines mark the true value,
at 1. Each panel has its own scale.

Figure [4.1](#fig:delays-plot) shows each estimate as a share of its
true value, so an interval left of the dashed line is too small.

- The delay from onset to report does not pass through admission, and
  both models are within about 5% of it at every spread.
- The delays into and out of admission come out too small in the daily
  model, by about 0.03 days against five nodes at every spread up to
  0.8. For a true 0.3 the daily model gives 0.28 for onset to admission
  and 0.26 for admission to death, against 0.31 and 0.29 with five
  nodes.
- The gap is a larger share of a shorter delay. At a true 0.2 the daily
  admission to death is 0.17 against 0.20 with five nodes, and at 0.8 it
  is 0.74 against 0.77.
- At a true 2, close to the spread of real delays, the daily admission
  to death is 1.96 against 2.01 with five nodes, so the gap is within
  2%.

## 5 Cost

This section compares the time each fit took.

Code

``` r

cost <- fits |>
  mutate(per_gradient = map_dbl(res, "per_gradient"))
ggplot(cost, aes(x = per_gradient, y = factor(true_sd), colour = model)) +
  geom_point(size = 3) +
  scale_x_log10() +
  labs(x = "Seconds per gradient (log scale)", y = "True sd", colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

![Seconds of sampling per gradient evaluation, over both chains, by true
standard deviation and model.](figures/shared-events-cost-plot-1.png)

Figure 5.1: Seconds of sampling per gradient evaluation, over both
chains, by true standard deviation and model.

Five nodes take 2.0 to 8.5 times as long per gradient as the daily model
here (Figure [5.1](#fig:cost-plot)). Five nodes add work for every row
with an unrecorded shared event. Each fit is a single run on a shared
machine, so only large differences say something.

## 6 When to use five nodes

- The default `quad_nodes = 1` is enough when delays have a standard
  deviation of a couple of days or more, or when shared events are
  rarely unrecorded between two records. The bias is then a small share
  of the spread.
- Set `quad_nodes = 5` when delays have a standard deviation of about a
  day or less and a large share of a shared event, such as admission, is
  unrecorded. Here the daily model understated the spread by 13% at 0.2
  days, 7% at 0.8 days and 2% at 2 days.
- Five nodes cost more, so fit the default first and set five nodes to
  check whether the standard deviations of delays through a shared event
  move.
