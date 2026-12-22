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

1.  Simulate line lists that grow, decline, stay flat or peak.
2.  Fit each with three root priors and a few variants.
3.  Compare imputed onsets and delays with the truth.
4.  Compare the fitted root curves with the true onsets and the cost of
    each fit.

### 1.2 What you will learn

- How to fit `epidisttree` with a curve, flat or exponential growth root
  prior.
- How each root prior imputes onsets in growing, declining, flat and
  peaked line lists.
- How the root prior changes the delay estimates.
- How the fits compare in speed.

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
line list holds 400 people with onsets over a 90 day period, and their
later events recorded by its last day. Incidence grows or declines by 3%
or 5% a day, stays flat, or grows by 5% a day to a peak in the middle of
the period and then declines by 5% a day.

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
# The outbreak starts on the first day, so that is also the first day of the
# root window.
date_min <- start
# The line list is collected on the last day of the period, so the root
# window ends there too.
obs_date <- end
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
        perror = 0.05, obs_date = obs_date, date_min = date_min,
        max_delay = Inf
      ))
    }
  )
  true <- bind_rows(map(sides, "true"))
  # Everyone with an onset in the period and a date recorded by `obs_date`.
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

The outbreak starts on the first day of the period, and `date_min` is
that day. The default window starts before the first recorded date, so a
growth or curve prior would put onsets on days before the outbreak
began. Each line list is collected on the last day of the period, and
the fits set `obs_date` to it. The model accounts for events not yet
recorded, so the root prior is still the only thing that differs between
fits. The [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.md)
covers right censoring in more detail. Missingness differs by event in
the simulation, so the fits model it per event, as in the [missing and
wrong dates
article](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.html#covariates-and-open-pathways).
Each person is labelled by when their first date was recorded, to look
at the start, the peak and the end. Each line list is one simulated
dataset, so the intervals below are posterior intervals for that
dataset, not spread across repeated simulations.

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

# Missingness differs by event in the simulation, so each event has its own.
by_event <- bf(mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1)
fit_epidisttree <- function(sim, primary, formula = by_event) {
  model_data <- as_epidist_tree_model(
    pluck(sim, "observed"), delays,
    obs_date = obs_date, date_min = date_min, primary = primary,
    id = "id"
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
wrong dates included. With short delays it is 19 to 29 days for onset to
report and 27 to 33 days for onset to hospitalisation. With long delays
it is 42 to 64 and 46 to 76 days. Each fit runs two chains in parallel.

To let the curve change faster, give `lroot` its own formula with a
larger `k`. We do this for the line list with a peak, where the growth
rate turns from 5% to -5% a day, with `k = 5` and `k = 15`.

Code

``` r

peaked <- "peaked, short delays"
bendy <- bf(
  mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1, lroot ~ s(root_day, k = 5)
)
wiggly <- bf(
  mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1, lroot ~ s(root_day, k = 15)
)
fit_curve_k5 <- list(fit_epidisttree(pluck(sims, peaked), "curve", bendy)) |>
  set_names(peaked)
fit_curve_k <- list(fit_epidisttree(pluck(sims, peaked), "curve", wiggly)) |>
  set_names(peaked)
```

These two fits show what a more flexible curve gains at a peak and what
it costs. The default root curve is `lroot ~ s(root_day, k = 4)`. The
whole formula can be replaced, for example by
`lroot ~ s(root_day, k = 3)` for a smoother curve,
`lroot ~ gp(root_day, k = 10)` or `lroot ~ root_day` for exponential
growth. `k` is the number of basis functions, so a larger `k` lets the
curve bend more.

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

- A flat prior puts onsets too early in growth and too late in decline.
  With long delays and 5% growth it is -4.8 (-6.4 to -3.5) days out, and
  with a 5% decline 6 (4.6 to 7.4).
- The default curve and exponential growth are within about 1 day of the
  truth in both.
- With 3% growth and long delays all three fits are about 2 days out,
  the flat prior too early and the other two too late.

Exponential growth assumes one growth rate over the whole root window.

- In a decline at 5% a day exponential growth comes close to the
  simulated rate of -0.05, at -0.051 (-0.057 to -0.046) with long
  delays.
- In growth at 5% a day it is 0.049 (0.044 to 0.054) with long delays,
  against 0.05.
- Its imputed onsets over everyone are within 2.3 days of the truth in
  every line list (Figure [4.1](#fig:onset-plot)).

The growth rate differs between the start, the middle and the end of the
period, so the effect of the root prior does too. The next figure splits
people by when their first date was recorded to show this.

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

Figure [4.2](#fig:onset-when-plot) shows the error for each group.

- The first two weeks of growth hold few people, so the intervals there
  are wide.
- In growth at 5% with long delays, people first recorded then have
  imputed onsets -28.5 (-45.4 to -11.6) days out with a flat prior,
  against -3.9 (-18.8 to 7) with the default curve.
- In a decline at 5%, people first recorded in the last two weeks have
  onsets 5 (-1 to 9.9) days late with a flat prior and long delays. Few
  people are in that window, so the interval is wide.
- When incidence is flat a flat prior is close in the first two weeks.
- Near the peak the default curve and exponential growth are both close
  to the truth.
- In a decline at 5% with short delays, people first recorded in the
  last two weeks have onsets about 10 days early with the default curve
  and exponential growth, with wide intervals, and a flat prior is close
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
5% growth, the mean onset to report delay is 14 (90% interval 12 to 16)
days with the default curve and 15 (90% interval 13 to 18) with a flat
prior, against a truth of 15. In a decline at 5% with long delays it is
14 (90% interval 13 to 16) days with the default curve, 12 (90% interval
10 to 13) with a flat prior and 14 (90% interval 13 to 16) with
exponential growth. A flat prior puts the onsets of that decline too
late, which shortens the delays from onset. With long delays and 3%
growth the default curve and exponential growth give delays below the
truth, and a flat prior is near it.

## 6 The fitted root curve

This section compares the fitted root curves with the share of true
onsets on each day.

Click to expand for code to plot the root curves

Code

``` r

root <- collect("curve")
days <- seq(min(pull(root, date)), end, by = "day")
onsets <- map(sims, "people") |>
  bind_rows(.id = "line_list") |>
  select(line_list, date = onset) |>
  filter(date >= min(days), date <= end) |>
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
  onsets, against 21% of the true onsets.
- A larger `k` holds slightly more of them.
- Near the peak the imputed onsets were -0.1 (-0.9 to 0.8) days out with
  `k = 4` and -0.1 (-1 to 0.8) with `k = 15`, so the more flexible curve
  did not move them.

For the limits of the root curve, see the [model
vignette](https://epidisttree.epinowcast.org/articles/model.html#root-limitations).

## 7 Computation

This section compares the time each fit took and how well it sampled, in
Figure [7.1](#fig:cost).

![Sampling time with two chains in parallel and smallest bulk effective
sample size per second of the \`b\_\` coefficients, by root prior. Each
point is one fit to one line list, and the colour is the length of the
delays. Both axes are on a log scale.](figures/growth-rates-cost-1.png)

Figure 7.1: Sampling time with two chains in parallel and smallest bulk
effective sample size per second of the `b_` coefficients, by root
prior. Each point is one fit to one line list, and the colour is the
length of the delays. Both axes are on a log scale.

Figure [7.1](#fig:cost) shows that a flat prior is the cheapest root
prior.

- The default curve takes 2.4 times as long as a flat prior.
- Exponential growth takes a similar time to the default curve, and the
  default curve has the lowest effective sample size per second of the
  three.
- Long delays add days to sum over, so the default curve takes longer
  with long delays.
- On the peaked line list the curve took 57 seconds with the default
  `k = 4` and 105 with `k = 15`, so raise `k` when following changes in
  the growth rate matters more than speed.
- Every fit had an R-hat of at most 1.009.
- The number of divergent transitions over all fits was 6, 6 of them in
  the default curve. Check the divergences of a curve fit before using
  it.
