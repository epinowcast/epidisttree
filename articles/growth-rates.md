# Epidemic phase and the root-date prior

## 1 Introduction

This article is for users who want to know when the prior on onset dates
matters, and which prior to use. For a first fit, see the [getting
started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md)
instead.

When a person’s onset date is missing, `epidisttree` imputes it from
their later dates. Where it lands depends on the prior on the *root
date*, the date of the first event, here the onset. By default we assume
that onset dates follow the *root curve*, a smooth curve over calendar
time. The root curve figure in the [model
vignette](https://epidisttree.epinowcast.org/articles/model.html#root)
shows it. A flat prior makes onsets equally likely on every day. It is
also the prior of
[`chronofix`](https://epidisttree.epinowcast.org/articles/chronofix.html#root),
so the flat-prior fits here show how `chronofix` behaves. The
[`chronofix`
comparison](https://epidisttree.epinowcast.org/articles/chronofix.md)
and the [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.md) compare
the two packages directly. An exponential growth prior makes onsets grow
or decline at one rate, estimated with the delays.

A person’s onset can fall anywhere in the spread of the delays before
their recorded dates. When incidence grows, later days in that spread
hold more onsets than earlier ones. A flat prior ignores this. So how
much the root prior matters depends on the growth rate and on the length
and spread of the delays.

### 1.1 What are we going to do in this article

1.  Simulate eight line lists that grow by 3% or 5% a day, decline by 5%
    a day, stay flat, or rise to a peak at 5% a day and then fall at 5%
    a day. Cases double or halve every 14 days at 5% a day, and double
    every 23 days at 3%. The growing and declining line lists have short
    or long delays, and the flat and peaked ones short delays only.
    Short delays have means of 5 days from onset to report and 8 to
    hospitalisation, and long delays means of 15 and 20 days with a
    wider spread.
2.  Fit each with `epidisttree` and three root priors, the default curve
    with `k = 3` (*curve*), a flat prior (*uniform*) and exponential
    growth (*expgrowth*). Fit the peaked line list also with curves of
    `k = 5` and `k = 15` (*curve, k = 5* and *curve, k = 15*), and the
    line list growing 5% a day with short delays also with the default
    `date_min` (*curve, default date_min*). Every other fit starts the
    root window and wrong dates on the first day of the onset period.
3.  Compare imputed onsets with the truth, by growth rate and delay
    length, and by when people were first recorded.
4.  Compare delays with the truth.
5.  Compare the fitted root curves with the true onsets.
6.  Check how the range of wrong dates changes the estimates.
7.  Compare the cost of each fit.

### 1.2 What you will learn

- Over everyone, a flat prior, as in `chronofix`, is close to the truth
  in every line list but a decline at 5% a day with long delays, where
  it is 8.4 (6.9 to 10.1) days late (Figure [4.1](#fig:onset-plot)).
- People first recorded late in that decline have the worst onsets
  (Figure [4.2](#fig:onset-when-plot)).
- The default curve stays close to the truth in that decline and in
  every other line list.
- Exponential growth comes close to the growth rate in a decline but not
  in growth.
- A flat prior shortens the delays in a decline with long delays, with a
  mean onset to report of 11 (90% interval 10 to 12) days against a
  truth of 15 (Figure [5.1](#fig:estimates-plot)).
- A flat prior is the cheapest fit and exponential growth the dearest
  (Table [8.1](#tab:cost)).
- The default curve smooths a sharp peak, and a larger `k` follows it
  more closely at a cost in speed.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md) and
the [root date section of the model
vignette](https://epidisttree.epinowcast.org/articles/model.html#root).
For a fit to real data, see the [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.md).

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

These packages simulate, fit and plot every line list below.

## 2 Simulated line lists

This section sets up the delays and simulates the eight line lists. Each
line list holds 400 people with onsets over 90 days, and all of their
later events. Incidence grows or declines by 3% or 5% a day, stays flat,
or grows by 5% a day to a peak in the middle of the period and then
declines by 5% a day.

Code

``` r

delays <- epidisttree_delays(
  c("onset", "onset"), c("report", "hosp"),
  name = c("report", "hosp")
)
```

Every line list has these two delays from onset, with short or long
means. The 90 days are long enough for incidence to change 15-fold at 3%
a day, and several times the longest mean delay. A growth rate of 3% a
day doubles incidence in about 23 days, and 5% in about 14. Short delays
have a mean of 5 days from onset to report and 8 from onset to
hospitalisation, with standard deviations of 3 and 4 days. Long delays
have means of 15 and 20 days, with standard deviations of 10 and 12
days. 70% of onsets are missing, so most onsets are imputed. 5% of
recorded dates are wrong.

Click to expand for code to simulate the line lists

Code

``` r

quantities <- c("onset to report", "onset to hosp", "error")
delay_sets <- list(
  short = list(mean = c(5, 8), sd = c(3, 4)),
  long = list(mean = c(15, 20), sd = c(10, 12))
)
# The true value of each quantity with each set of delays.
truth <- delay_sets |>
  imap(\(d, set) {
    return(tibble(
      delays = set, quantity = quantities, value = c(pluck(d, "mean"), 0.05)
    ))
  }) |>
  bind_rows()
n_people <- 400
# Onsets are simulated over 90 days. That is long enough for incidence to
# change 15-fold at 3% a day, and several times the longest mean delay.
start <- as.Date("2025-01-01")
end <- start + 89
peak <- start + 44
date_min <- start
# The simulation runs on until every event has happened, and the fits
# assume so with obs_date = Inf.
sim_end <- end + 150
obs_date <- Inf
ll <- function(g, d = "short") paste0(g, ", ", d, " delays")
# Each line list: its daily growth rate before and after the peak, and its
# delays.
scenarios <- tribble(
  ~growth, ~delays, ~before, ~after,
  "flat", "short", 0, 0,
  "growing 3%", "short", 0.03, 0.03,
  "growing 5%", "short", 0.05, 0.05,
  "declining 5%", "short", -0.05, -0.05,
  "peaked", "short", 0.05, -0.05,
  "growing 3%", "long", 0.03, 0.03,
  "growing 5%", "long", 0.05, 0.05,
  "declining 5%", "long", -0.05, -0.05
) |>
  mutate(line_list = ll(growth, delays))
growth_levels <- scenarios |>
  distinct(growth) |>
  pull(growth)
```

Code

``` r

simulate_line_list <- function(before, after, delays_set, seed) {
  set.seed(seed)
  r <- c(before, after)
  d <- pluck(delay_sets, delays_set)
  # Split onsets between the two sides of the peak by their incidence.
  n_before <- as.numeric(peak - start) + 1
  n_after <- as.numeric(end - peak)
  mass <- c(
    sum(exp(r[1] * (seq_len(n_before) - 1))),
    exp(r[1] * (n_before - 1)) * sum(exp(r[2] * seq_len(n_after)))
  )
  n <- round(20000 * mass / sum(mass))
  sides <- pmap(
    list(n, c(start, peak + 1), c(peak, end), r),
    \(n, from, to, rate) {
      return(simulate_epidisttree(
        n, delays,
        mean = pluck(d, "mean"), sd = pluck(d, "sd"),
        family = Gamma(link = "log"),
        start = from, end = to,
        pgrowth = rate,
        pmiss = c(onset = 0.7, report = 0.1, hosp = 0.2),
        perror = 0.05, obs_date = sim_end, date_min = date_min,
        max_delay = Inf
      ))
    }
  )
  true <- bind_rows(map(sides, "true"))
  # Everyone with an onset in the period can be in the line list.
  rows <- sort(sample(nrow(true), n_people))
  observed <- bind_rows(map(sides, "observed")) |>
    slice(rows) |>
    mutate(id = row_number())
  # Where each person's first recorded date falls in the period.
  when <- observed |>
    transmute(
      id,
      first = pmin(onset, report, hosp, na.rm = TRUE),
      when = case_when(
        first < start + 14 ~ "first two weeks",
        abs(first - peak) <= 7 ~ "middle two weeks",
        first > end - 14 ~ "last two weeks",
        .default = "other"
      )
    ) |>
    select(id, when)
  # Each person's true onset and when they were first recorded.
  people <- true |>
    slice(rows) |>
    transmute(id = row_number(), onset) |>
    left_join(when, by = "id")
  return(list(observed = observed, people = people))
}
sims <- scenarios |>
  transmute(before, after, delays_set = delays, seed = row_number()) |>
  pmap(simulate_line_list) |>
  set_names(pull(scenarios, line_list))
```

Each line list keeps everyone with an onset in the period, whenever
their later events fall. Every event has happened, and the fits use
`obs_date = Inf`, so nothing is right censored or truncated and the root
prior is the only thing that differs between fits. A line list collected
during an outbreak would usually be right censored. The [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.md)
covers that case. Each person is labelled by when their first date was
recorded, to look at the start, the peak and the end. Each line list is
one simulated dataset, so the intervals below are posterior intervals
for that dataset, not spread across repeated simulations.

## 3 Fits

This section defines functions to fit and summarise each model, then
fits them. We fit `epidisttree` with each root prior: the default curve
(`"curve"`), flat (`"uniform"`) and exponential growth (`"expgrowth"`).

Click to expand for code to summarise each fit

Code

``` r

windows <- c("all", "first two weeks", "middle two weeks", "last two weeks")
# Average error of imputed onsets in each draw, overall and by window, from
# the error of each person's imputed onset in each draw.
onset_error <- function(err) {
  out <- bind_rows(mutate(err, window = "all"), mutate(err, window = when)) |>
    filter(window %in% windows) |>
    summarise(error = mean(error), .by = c(window, .draw))
  return(out)
}

summarise_fit <- function(fit, model_data, sim, primary) {
  delay_means <- epidisttree_delay_summary_draws(fit) |>
    filter(delay %in% quantities) |>
    transmute(quantity = delay, value = mean)
  probs <- epidisttree_prob_draws(fit) |>
    filter(event == "onset") |>
    transmute(error = perror) |>
    pivot_longer(
      everything(),
      names_to = "quantity", values_to = "value"
    )
  estimates <- bind_rows(delay_means, probs)
  # Error of each imputed onset in each draw.
  err <- epidisttree_date_draws(fit, model_data, ndraws = 400) |>
    filter(event == "onset", is.na(recorded)) |>
    left_join(pluck(sim, "people"), by = "id") |>
    mutate(error = as.numeric(date - onset)) |>
    summarise(error = mean(error), .by = c(id, when, .draw))
  root <- NULL
  peak_share <- NULL
  if (primary == "curve") {
    root_draws <- epidisttree_root_draws(fit, ndraws = 400)
    # Share of root dates in the week around the peak, in each draw.
    peak_share <- root_draws |>
      filter(abs(date - peak) <= 3) |>
      summarise(share = sum(prior), .by = .draw)
    root <- root_draws |>
      summarise(
        lower = quantile(prior, 0.05),
        median = median(prior),
        upper = quantile(prior, 0.95),
        .by = date
      ) |>
      arrange(date)
  }
  draws <- as_draws_df(fit)
  conv <- draws |>
    subset_draws("^b_", regex = TRUE) |>
    summarise_draws("rhat", "ess_bulk")
  # The fitted growth rate, for exponential growth fits only.
  pg <- draws |>
    as_tibble() |>
    select(starts_with("b_pgrowth"))
  return(list(
    estimates = estimates,
    growth = if (ncol(pg) > 0) pull(pg, 1),
    onset = onset_error(err),
    curve = root,
    peak_share = peak_share,
    # Wall time of sampling, with the chains in parallel.
    seconds = max(rowSums(rstan::get_elapsed_time(fit$fit))),
    rhat = max(pull(conv, rhat), na.rm = TRUE),
    ess = min(pull(conv, ess_bulk), na.rm = TRUE),
    divergent = pull(epidist_diagnostics(fit), divergent_transitions),
    # Mean leapfrog steps per iteration after warm-up.
    steps = nuts_params(fit, pars = "n_leapfrog__") |>
      pull(Value) |>
      mean()
  ))
}
```

Click to expand for code to fit epidisttree

Code

``` r

fit_epidisttree <- function(sim, primary, formula = bf(mu ~ 1),
                           dmin = date_min) {
  model_data <- as_epidist_tree_model(
    pluck(sim, "observed"), delays,
    obs_date = obs_date, date_min = dmin, primary = primary, id = "id"
  )
  fit <- epidist(
    model_data,
    formula = formula, family = Gamma(link = "log"),
    backend = "cmdstanr", chains = 2, cores = 2, seed = 1, refresh = 0,
    silent = 2
  )
  return(summarise_fit(fit, model_data, sim, primary))
}
```

Code

``` r

fit_uniform <- map(sims, fit_epidisttree, primary = "uniform")
```

Code

``` r

fit_expgrowth <- map(sims, fit_epidisttree, primary = "expgrowth")
```

Code

``` r

fit_curve <- map(sims, fit_epidisttree, primary = "curve")
```

These three sets of fits differ only in the root prior, so any
difference in imputed onsets between them comes from it.

Each delay uses its default `max_delay`, set from the recorded delays,
wrong dates included. With short delays it is 20 to 95 days for onset to
report and 28 to 44 days for onset to hospitalisation. With long delays
it is 63 to 112 and 73 to 102 days. Each fit runs two chains in
parallel.

To let the curve change faster, give `lroot` its own formula with a
larger `k`. We do this for the line list with a peak, where the growth
rate turns from 5% to -5% a day, with `k = 5` and `k = 15`.

Code

``` r

peaked <- "peaked, short delays"
bendy <- bf(mu ~ 1, lroot ~ s(root_day, k = 5))
wiggly <- bf(mu ~ 1, lroot ~ s(root_day, k = 15))
fit_curve_k5 <- list(fit_epidisttree(pluck(sims, peaked), "curve", bendy)) |>
  set_names(peaked)
fit_curve_k <- list(fit_epidisttree(pluck(sims, peaked), "curve", wiggly)) |>
  set_names(peaked)
```

These two fits show what a more flexible curve gains at a peak and what
it costs. The default root curve is `lroot ~ s(root_day, k = 3)`. `k` is
the number of basis functions, so a larger `k` lets the curve bend more.

Click to expand for code to combine the fits

Code

``` r

models <- c(
  "curve", "uniform", "expgrowth", "curve, k = 5", "curve, k = 15"
)
by_model <- list(
  fit_curve, fit_uniform, fit_expgrowth, fit_curve_k5, fit_curve_k
) |>
  set_names(models)
# Stack one part of every fit, labelled by line list and model.
collect <- function(part) {
  out <- by_model |>
    map(\(fits) bind_rows(map(fits, part), .id = "line_list")) |>
    bind_rows(.id = "model") |>
    left_join(select(scenarios, line_list, growth, delays), by = "line_list") |>
    mutate(
      growth = factor(growth, growth_levels),
      delays = factor(delays, c("short", "long")),
      model = factor(model, models)
    )
  return(out)
}
```

## 4 Imputed onsets

This section compares the imputed onsets of people with no recorded
onset with their true onsets. It first looks over everyone, by growth
rate and delay length, and then by when people were first recorded.

Click to expand for code to plot the imputed onsets

Code

``` r

onset <- collect("onset") |>
  mutate(window = factor(window, windows))
# The fits on every line list.
main_models <- c("curve", "uniform", "expgrowth")
p_onset <- onset |>
  filter(window == "all", model %in% main_models) |>
  ggplot(aes(x = error, y = growth, colour = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(~delays, labeller = label_both) +
  scale_y_discrete(limits = rev) +
  labs(x = "Error of imputed onsets (days)", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
p_onset_when <- onset |>
  filter(window != "all", model %in% main_models) |>
  ggplot(aes(x = error, y = growth, colour = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_grid(delays ~ window,
    labeller = label_both, scales = "free_y",
    space = "free_y"
  ) +
  scale_y_discrete(limits = rev) +
  labs(x = "Error of imputed onsets (days)", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_onset
```

![Average error of the imputed onsets over everyone in each posterior
draw, in days, by line list and fit. A negative error means the imputed
onset is too early. Panels split the line lists by delay
length.](figures/growth-rates-onset-plot-1.png)

Figure 4.1: Average error of the imputed onsets over everyone in each
posterior draw, in days, by line list and fit. A negative error means
the imputed onset is too early. Panels split the line lists by delay
length.

Figure [4.1](#fig:onset-plot) shows the average error of the imputed
onsets over everyone, with 90% intervals.

- Over everyone the root prior matters little in most line lists,
  because people recorded early and late pull in opposite directions.
- At 5% growth a flat prior and the default curve are both close to the
  truth, with short or long delays.
- A flat prior is close in every line list but a decline at 5% with long
  delays. There it is 8.4 (6.9 to 10.1) days late, while the default
  curve and exponential growth stay close.

Exponential growth assumes one growth rate over the whole root window.
With `obs_date = Inf` that window ends at the 99th percentile of the
first recorded dates. Most onsets are missing, so most first records are
reports, and the window ends about one delay after the last onset. Its
last days hold no onsets.

- In a decline at 5% a day exponential growth comes close to the
  simulated rate of -0.05, at -0.058 (-0.064 to -0.052) with long
  delays.
- In growth at 5% a day it falls well short of 0.05, at 0.012 (0.009 to
  0.014) with long delays, as one rate cannot follow onsets that rise
  and then stop before the window ends.
- Its imputed onsets over everyone are still within 1.7 days of the
  truth in every line list (Figure [4.1](#fig:onset-plot)).

The default curve is not tied to one rate.

Code

``` r

p_onset_when
```

![Average error of the imputed onsets in each posterior draw, in days,
by when people were first recorded, line list and fit. A negative error
means the imputed onset is too early. Rows split the line lists by delay
length.](figures/growth-rates-onset-when-plot-1.png)

Figure 4.2: Average error of the imputed onsets in each posterior draw,
in days, by when people were first recorded, line list and fit. A
negative error means the imputed onset is too early. Rows split the line
lists by delay length.

Figure [4.2](#fig:onset-when-plot) splits people by when their first
date was recorded.

- The first two weeks of growth hold few people, so the intervals there
  are wide.
- In growth at 5% with long delays, people first recorded then have
  imputed onsets 6.9 (-6.5 to 15.5) days out with a flat prior, and the
  default curve is similar.
- In a decline at 5%, people first recorded in the last two weeks have
  onsets 32.5 (23.5 to 41.6) days late with a flat prior and long
  delays. Few people are in that window, so the interval is wide, but
  the default curve is much closer.
- When incidence is flat a flat prior is close in the first two weeks.
- Near the peak the default curve and exponential growth are both close
  to the truth.

## 5 Delays and wrong dates

This section compares the mean delays and the error probability with the
truth.

Click to expand for code to plot the estimates

Code

``` r

est <- collect("estimates") |>
  filter(model %in% main_models) |>
  mutate(quantity = factor(quantity, quantities))
truth_lines <- truth |>
  mutate(
    quantity = factor(quantity, quantities),
    delays = factor(delays, c("short", "long"))
  )
p_estimates <- ggplot(est, aes(x = value, y = growth, colour = model)) +
  geom_vline(
    data = truth_lines,
    aes(xintercept = value), linetype = "dashed", colour = "grey50"
  ) +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(delays ~ quantity,
    nrow = 2, scales = "free",
    labeller = labeller(delays = label_both)
  ) +
  scale_y_discrete(limits = rev) +
  labs(x = "Posterior estimate", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_estimates
```

![Posterior median and 66% and 95% credible intervals of each mean delay
and the error probability, by line list and fit. Rows split the line
lists by delay length. The dashed lines are the true
values.](figures/growth-rates-estimates-plot-1.png)

Figure 5.1: Posterior median and 66% and 95% credible intervals of each
mean delay and the error probability, by line list and fit. Rows split
the line lists by delay length. The dashed lines are the true values.

Figure [5.1](#fig:estimates-plot) shows that the root prior moves the
delays little, except in a decline with long delays. With long delays at
5% growth, the mean onset to report delay is 15 (90% interval 14 to 16)
days with the default curve and 15 (90% interval 14 to 16) with a flat
prior, against a truth of 15. In a decline at 5% with long delays it is
14 (90% interval 13 to 16) days with the default curve, 11 (90% interval
10 to 12) with a flat prior and 14 (90% interval 13 to 16) with
exponential growth. A flat prior puts the onsets of that decline too
late, which shortens the delays from onset.

## 6 The fitted root curve

This section compares the fitted root curves with the share of true
onsets on each day.

Click to expand for code to plot the root curves

Code

``` r

root <- collect("curve")
days <- seq(date_min, sim_end, by = "day")
onsets <- map(sims, "people") |>
  bind_rows(.id = "line_list") |>
  select(line_list, date = onset) |>
  filter(date >= date_min, date <= sim_end) |>
  count(line_list, date) |>
  complete(line_list, date = days, fill = list(n = 0)) |>
  mutate(
    share = n / n_people,
    line_list = factor(line_list, pull(scenarios, line_list))
  )
root <- mutate(root, line_list = factor(line_list, pull(scenarios, line_list)))
p_curve <- ggplot(onsets, aes(x = date)) +
  geom_col(aes(y = share), fill = "grey80", width = 1) +
  geom_ribbon(
    data = root, aes(ymin = lower, ymax = upper, fill = model),
    alpha = 0.3
  ) +
  geom_line(data = root, aes(y = median, colour = model)) +
  facet_wrap(~line_list, ncol = 3) +
  labs(x = NULL, y = "Share of onsets per day", fill = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_curve
```

![Share of true onsets on each day (bars) and the fitted root curves
with 90% credible intervals (lines), by line
list.](figures/growth-rates-curve-plot-1.png)

Figure 6.1: Share of true onsets on each day (bars) and the fitted root
curves with 90% credible intervals (lines), by line list.

Figure [6.1](#fig:curve-plot) shows that the default curve follows the
shape of the true onsets in each line list.

- The curve smooths the sharpest changes, such as the end of growth at
  5% a day and the peak.
- In the week around the peak it holds 14% (90% interval 13% to 15%) of
  onsets, against 17% of the true onsets.
- A larger `k` holds slightly more of them.
- Near the peak the imputed onsets were -0.3 (-1.1 to 0.4) days out with
  `k = 3` and -0.2 (-0.9 to 0.5) with `k = 15`, so the more flexible
  curve did not move them.

For the limits of the root curve, see the [model
vignette](https://epidisttree.epinowcast.org/articles/model.html#root-limitations).

## 7 The range of wrong dates

This section refits one line list with the default range of wrong dates.

We refit the line list growing by 5% a day with short delays, with the
default curve and the default `date_min`.

Code

``` r

fit_dmin <- fit_epidisttree(pluck(sims, dmin_list), "curve", dmin = NULL)
```

`date_min` is the first day a wrong date can fall on and the first day
of the root window. The [model
vignette](https://epidisttree.epinowcast.org/articles/model.html#errors)
describes it. The fits above start it on the first day of the onset
period, 2025-01-01. By default it is set from the `max_delay` of each
delay, here 2024-11-21.
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
describes how. This refit differs from the default curve fit above only
in `date_min`.

Click to expand for code to plot the two ranges

Code

``` r

# Estimates and imputed onset error of one fit, in one long table.
dmin_parts <- function(f) {
  err <- f |>
    pluck("onset") |>
    filter(window == "all") |>
    transmute(quantity = "imputed onset error (days)", value = error)
  return(bind_rows(pluck(f, "estimates"), err))
}
dmin_levels <- c(quantities, "imputed onset error (days)")
dmin_cmp <- bind_rows(
  "onset period start" = dmin_parts(pluck(fit_curve, dmin_list)),
  default = dmin_parts(fit_dmin),
  .id = "date_min"
) |>
  mutate(quantity = factor(quantity, dmin_levels))
dmin_truth <- truth |>
  filter(delays == "short") |>
  select(quantity, value) |>
  bind_rows(tibble(quantity = "imputed onset error (days)", value = 0)) |>
  mutate(quantity = factor(quantity, dmin_levels))
p_dmin <- ggplot(dmin_cmp, aes(x = value, y = date_min)) +
  geom_vline(
    data = dmin_truth, aes(xintercept = value),
    linetype = "dashed", colour = "grey50"
  ) +
  stat_pointinterval() +
  facet_wrap(~quantity, scales = "free_x", nrow = 1) +
  labs(x = "Posterior estimate", y = "date_min") +
  theme_epidist()
```

Code

``` r

p_dmin
```

![Posterior median and 66% and 95% credible intervals of each mean
delay, the error probability and the average error of imputed onsets,
for the default curve fit to the line list growing by 5% a day with
short delays. Rows are the two settings of \`date_min\`. The dashed
lines are the true values.](figures/growth-rates-date-min-plot-1.png)

Figure 7.1: Posterior median and 66% and 95% credible intervals of each
mean delay, the error probability and the average error of imputed
onsets, for the default curve fit to the line list growing by 5% a day
with short delays. Rows are the two settings of `date_min`. The dashed
lines are the true values.

Figure [7.1](#fig:date-min-plot) shows that the two ranges give the same
estimates. With the default `date_min` the error probability is 0.056
(90% interval 0.044 to 0.07), against 0.058 (90% interval 0.045 to
0.073) with `date_min` on the first day of the onset period. Imputed
onsets are 1.2 (0.5 to 1.8) days from the truth over everyone, against
1.2 (0.6 to 1.7).

## 8 Computation

This section compares the time each fit took and how well it sampled, in
Table [8.1](#tab:cost).

| Fit | Line lists | Seconds, short delays | Seconds, long delays | ESS per second | Leapfrog steps | Largest R-hat | Divergent transitions |
|:---|---:|---:|---:|---:|---:|---:|---:|
| curve | 8 | 21 | 35 | 77 | 9.8 | 1.005 | 0 |
| uniform | 8 | 15 | 28 | 101 | 5.9 | 1.004 | 0 |
| expgrowth | 8 | 46 | 94 | 36 | 7.2 | 1.006 | 0 |
| curve, k = 5 | 1 | 64 | NA | 28 | 24.1 | 1.002 | 0 |
| curve, k = 15 | 1 | 133 | NA | 19 | 56.1 | 1.002 | 0 |

Table 8.1: Cost and sampling of each fit, averaged over its line lists.
Seconds are the wall time of sampling with two chains in parallel. ESS
per second is the smallest bulk effective sample size of the `b_`
coefficients per second. Leapfrog steps are per iteration after warm-up.
{.table}

Table [8.1](#tab:cost) shows that a flat prior is the cheapest root
prior and exponential growth the dearest.

- The default curve takes 1.3 times as long as a flat prior, and
  exponential growth takes longer still.
- Long delays add days to sum over, so the default curve takes longer
  with long delays.
- On the peaked line list the curve took 21 seconds with the default
  `k = 3` and 133 with `k = 15`, so raise `k` when following changes in
  the growth rate matters more than speed.
- Every fit had an R-hat of at most 1.006.
- The number of divergent transitions over all fits was 0.
