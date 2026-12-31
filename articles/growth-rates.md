# The prior on onset dates when incidence grows or declines

## 1 Introduction

This article is for users who want to know when the prior on onset dates
matters, and which prior to use (for a first fit, see the [getting
started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md)).

When a person’s onset date is missing, `epidisttree` imputes it from
their later dates. Where it lands depends on the *root prior*, the prior
on the date of the first event, here the onset. By default we assume
that onset dates follow the *root curve*, a smooth curve over calendar
time (see the [model
vignette](https://epidisttree.epinowcast.org/articles/model.html#root)).
A flat prior makes onsets equally likely on every day. It is also the
prior of
[`chronofix`](https://epidisttree.epinowcast.org/articles/chronofix.html#root),
so the flat-prior fits here show how `chronofix` behaves (see the [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.md) for both
packages fitted to one line list). An exponential growth prior makes
onsets grow or decline at one rate, estimated with the delays.

A person’s onset can fall anywhere in the spread of the delays before
their recorded dates. When incidence grows, later days in that spread
hold more onsets than earlier ones. A flat prior ignores this. So how
much the root prior matters depends on the growth rate and on the length
and spread of the delays.

### 1.1 What are we going to do in this article

1.  Simulate line lists that grow, decline, stay flat, peak or have two
    waves.
2.  Fit them with a flat prior, exponential growth and several kinds of
    curve.
3.  Compare imputed onsets and delays with the truth.
4.  Compare the fitted root curves with the true onsets, and how long
    each fit took.

### 1.2 What you will learn

- How to fit `epidisttree` with a flat or exponential growth root prior,
  and with several kinds of curve.
- How each root prior imputes onsets in growing, declining, flat and
  peaked line lists.
- How the root prior changes the delay estimates.
- How `k` sets how many waves the curve can follow.
- How long each fit takes, and how many effective samples it gives per
  second.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md) and
the [root date section of the model
vignette](https://epidisttree.epinowcast.org/articles/model.html#root).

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

## 2 Line lists with growth, decline and a peak

Each line list holds 400 people with onsets over a 90 day period, and
their later events recorded by its last day. Incidence grows or declines
by 3% or 5% a day, stays flat, or grows by 5% a day to a peak in the
middle of the period and then declines by 5% a day.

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
  short = list(mean = c(report = 5, hosp = 8), sd = c(report = 3, hosp = 4)),
  long = list(
    mean = c(report = 15, hosp = 20), sd = c(report = 10, hosp = 12)
  )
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

# Onsets grow by `rate` a day over each number of `days`, one after another.
# The line list is collected on the last of these days.
simulate_line_list <- function(rate, days, delays_set, seed) {
  set.seed(seed)
  d <- pluck(delay_sets, delays_set)
  to <- start + cumsum(days) - 1
  from <- to - days + 1
  last <- max(to)
  # Split onsets between the phases by their incidence.
  daily <- rep(rate, days)
  incidence <- exp(cumsum(daily) - daily[1])
  incidence <- incidence / sum(incidence)
  n <- round(20000 * rowsum(incidence, rep(seq_along(days), days))[, 1])
  sides <- pmap(
    list(n, from, to, rate),
    \(n, from, to, rate) {
      return(simulate_epidisttree(
        n, delays,
        mean = pluck(d, "mean"), sd = pluck(d, "sd"),
        family = Gamma(link = "log"),
        start = from, end = to,
        pgrowth = rate,
        pmiss = c(onset = 0.7, report = 0.1, hosp = 0.2),
        perror = 0.05, obs_date = last, date_min = date_min,
        max_delay = Inf
      ))
    }
  )
  true <- bind_rows(map(sides, "true"))
  # Everyone with an onset in the period and a date recorded by its end.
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
        first > last - 14 ~ "last two weeks",
        .default = "other"
      )
    ) |>
    select(id, when)
  # Each person's true onset and when they were first recorded.
  people <- true |>
    slice(rows) |>
    transmute(id = row_number(), onset) |>
    left_join(when, by = "id")
  return(list(
    observed = observed, people = people, last = last,
    incidence = tibble(date = start + seq_along(incidence) - 1, incidence)
  ))
}
# The days up to the peak, and those after it.
half <- c(as.numeric(peak - start) + 1, as.numeric(end - peak))
sims <- scenarios |>
  transmute(
    rate = map2(before, after, c), days = list(half), delays_set = delays,
    seed = row_number()
  ) |>
  pmap(simulate_line_list) |>
  set_names(pull(scenarios, line_list))
wave_sims <- list(
  "two waves" = simulate_line_list(
    c(0.08, -0.08, 0.08, -0.08), rep(30, 4), "short",
    seed = 9
  ),
  "just peaked" = simulate_line_list(
    c(0.05, -0.05), c(half[1], 10), "short",
    seed = 10
  )
)
```

Two more line lists test how far a curve can bend, both with short
delays. One has two waves, each growing by 8% a day for 30 days and then
declining by 8% a day for 30 days. The other has only just peaked: it is
the outbreak with a peak, collected 10 days after it.

The outbreak starts on the first day of the period. By default onsets
can fall before the first recorded date, so a growth or curve prior
would put onsets on days before the outbreak began. We therefore set
`date_min` to the first day of the period. Each line list is collected
on the last day of the period, and the fits set `obs_date` to it. The
model accounts for events not yet recorded, so the root prior is still
the only thing that differs between fits (see the [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.md) for
right censoring). Missingness differs by event in the simulation, so the
fits model it per event, as in the [missing and wrong dates
article](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.html#covariates-and-open-pathways).
Each person is labelled by when their first date was recorded, to look
at the start, the peak and the end. Each line list is one simulated
dataset, so the intervals below are posterior intervals for that
dataset, not spread across repeated simulations.

## 3 Fitting each root prior

We fit `epidisttree` with each root prior: the default curve
(`"curve"`), other kinds of curve, flat (`"uniform"`) and exponential
growth (`"expgrowth"`).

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
  if (primary == "curve") {
    root <- epidisttree_root_draws(fit, ndraws = 400) |>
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
    subset_draws("^(bs?|s|sds|sdgp|lscale|zgp)_", regex = TRUE) |>
    summarise_draws("rhat", "ess_bulk", "ess_tail")
  return(list(
    estimates = estimates,
    onset = onset_error(err),
    curve = root,
    # Wall time of sampling, with the chains in parallel.
    seconds = max(rowSums(rstan::get_elapsed_time(fit$fit))),
    rhat = max(pull(conv, rhat), na.rm = TRUE),
    ess = min(pull(conv, ess_bulk), na.rm = TRUE),
    ess_tail = min(pull(conv, ess_tail), na.rm = TRUE),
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
fit_epidisttree <- function(sim, primary, formula = by_event, prior = NULL) {
  model_data <- as_epidist_tree_model(
    pluck(sim, "observed"), delays,
    obs_date = pluck(sim, "last"), date_min = date_min, primary = primary,
    id = "id"
  )
  fit <- epidist(
    model_data,
    formula = formula, family = Gamma(link = "log"), prior = prior,
    backend = "cmdstanr", chains = 2, cores = 2, warmup = 1000,
    iter = 3000, seed = 1, refresh = 0, silent = 2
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

The prior on this growth rate is `normal(0, 0.25)` a day, as in
`epidist`. It is wider than the prior on the default curve, whose growth
has a standard deviation of 0.15 on the day it is largest. A difference
between these two sets of fits can therefore come from the prior as well
as from the shape of the curve.

Code

``` r

fit_curve <- map(sims, fit_epidisttree, primary = "curve")
```

The default curve is a thin plate spline,
`lroot ~ s(root_day, k = 8, fx = TRUE)`. With `fx = TRUE` only the prior
on growth holds back its bends. Without it, the model also estimates how
much the curve bends. The prior of 0.15 a day then covers only the
slope, and the bends have their own prior, a standard deviation from
`normal(0, 1)`.

Code

``` r

estimated_bend <- bf(
  mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1, lroot ~ s(root_day, k = 8)
)
fit_curve_bend <- map(
  sims, fit_epidisttree,
  primary = "curve", formula = estimated_bend
)
```

The curve can also be a *cubic*, a polynomial in the day with three
terms. It has room for one peak and one trough, so it suits a line list
with a single wave.

Code

``` r

cubic <- bf(
  mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1, lroot ~ poly(root_day, 3)
)
fit_curve_cubic <- map(
  sims, fit_epidisttree,
  primary = "curve", formula = cubic
)
```

A *natural spline* joins cubic pieces at days you choose, called knots,
and is a straight line beyond the first and last. It suits you when you
want to say where the curve can bend. Here they split the window into
thirds.

Code

``` r

natural <- bf(
  mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1,
  lroot ~ splines::ns(root_day, knots = max(root_day) * 1:2 / 3)
)
fit_curve_ns <- map(
  sims, fit_epidisttree,
  primary = "curve", formula = natural
)
```

The cubic regression spline `s(root_day, k = 4, bs = "cr", fx = TRUE)`
is a shorter way to write nearly the same natural spline.

Another choice is a *Gaussian process*, which `brms` fits with
[`gp()`](https://paulbuerkner.com/brms/reference/gp.html). It is a
random curve that takes similar values on nearby days, and it estimates
over how many days they stay similar. It can help when you do not know
how quickly incidence changes. We add a straight line in `root_day`, so
the Gaussian process describes how onsets depart from steady growth or
decline. We fit it to three of the eight line lists: flat, growing at 5%
a day and peaked, each with short delays.

Code

``` r

gp_curve <- bf(
  mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1,
  lroot ~ root_day + gp(root_day, k = 9, c = 3 / 4, scale = FALSE)
)
gp_prior <- c(
  # The growth per day of the straight line.
  set_prior("normal(0, 0.11)", class = "b", coef = "root_day", dpar = "lroot"),
  # The length scale, in days.
  set_prior(
    "inv_gamma(3.793, 118.358)",
    class = "lscale", coef = "gproot_day", dpar = "lroot"
  ),
  # Scaled by the length scale, so 0.11 is also a growth per day.
  set_prior(
    "normal(0, 0.11 * lscale_lroot_1[1][1])",
    class = "sdgp", dpar = "lroot"
  )
)
```

Code

``` r

gp_lists <- ll(c("flat", "growing 5%", "peaked"))
fit_curve_gp <- map(
  sims[gp_lists], fit_epidisttree,
  primary = "curve", formula = gp_curve, prior = gp_prior
)
```

The priors on the straight line and on the Gaussian process each have a
scale of 0.11 a day. Together they give growth a standard deviation of
about 0.15 a day, as for the default curve. The prior on the length
scale has a 95% interval of 14 to 120 days, as we assume that growth
does not turn round within two weeks.

These fits differ only in the root prior, so any difference in imputed
onsets between them comes from it.

Each delay uses its default `max_delay`, set from the recorded delays,
wrong dates included. With short delays it is 19 to 29 days for onset to
report and 27 to 33 days for onset to hospitalisation. With long delays
it is 42 to 64 and 46 to 76 days. Each fit runs two chains in parallel.

To let the curve change faster, give `lroot` its own formula with a
larger `k`. We do this for the line list with a peak, where the growth
rate turns from 5% to -5% a day, with `k = 15`. We fit it both as in the
default, with `fx = TRUE`, and with an estimated bend.

Code

``` r

peaked <- "peaked, short delays"
curve_k15 <- bf(
  mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1,
  lroot ~ s(root_day, k = 15, fx = TRUE)
)
bend_k15 <- bf(
  mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1, lroot ~ s(root_day, k = 15)
)
fit_curve_k15 <- map(
  sims[peaked], fit_epidisttree,
  primary = "curve", formula = curve_k15
)
fit_curve_bend_k15 <- map(
  sims[peaked], fit_epidisttree,
  primary = "curve", formula = bend_k15
)
```

We fit the default curve, and the same curve with `k = 4`, to the line
lists with two waves and with a recent peak. We also fit the curve with
an estimated bend to both, and the Gaussian process and exponential
growth to the one with a recent peak.

Code

``` r

curve_k4 <- bf(
  mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1,
  lroot ~ s(root_day, k = 4, fx = TRUE)
)
bend_k8 <- bf(
  mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1, lroot ~ s(root_day, k = 8)
)
fit_waves <- list(
  curve = map(wave_sims, fit_epidisttree, primary = "curve"),
  "estimated bend" = map(
    wave_sims, fit_epidisttree,
    primary = "curve", formula = bend_k8
  ),
  "Gaussian process" = map(
    wave_sims["just peaked"], fit_epidisttree,
    primary = "curve", formula = gp_curve, prior = gp_prior
  ),
  expgrowth = map(
    wave_sims["just peaked"], fit_epidisttree,
    primary = "expgrowth"
  ),
  "curve, k = 4" = map(
    wave_sims, fit_epidisttree,
    primary = "curve", formula = curve_k4
  )
)
```

The whole formula can be replaced, for example by
`lroot ~ s(root_day, k = 4, fx = TRUE)` for a smoother curve, or
`lroot ~ root_day` for exponential growth. `k` is the number of basis
functions, so a larger `k` lets the curve bend more. With `k = 4` it has
room for only one peak, and with the default `k = 8` it has room for two
waves.

Click to expand for code to combine the fits

Code

``` r

models <- c(
  "curve", "estimated bend", "cubic", "natural spline", "Gaussian process",
  "uniform", "expgrowth", "curve, k = 15", "estimated bend, k = 15"
)
by_model <- list(
  fit_curve, fit_curve_bend, fit_curve_cubic, fit_curve_ns, fit_curve_gp,
  fit_uniform, fit_expgrowth, fit_curve_k15, fit_curve_bend_k15
) |>
  set_names(models)
# Each root prior keeps its colour in every figure.
# Yellow, the seventh colour, is hard to see on white.
model_colours <- c(epidist_palette()[-7], "sienna4", "black", "purple4") |>
  set_names(c(
    "curve", "estimated bend", "cubic", "natural spline",
    "Gaussian process", "uniform", "expgrowth", "curve, k = 15",
    "estimated bend, k = 15", "curve, k = 4"
  ))
scale_models <- scale_colour_manual(
  values = model_colours, aesthetics = c("colour", "fill")
)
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

## 4 How close imputed onsets are to the truth

Click to expand for code to plot the imputed onsets

Code

``` r

onset <- collect("onset") |>
  mutate(window = factor(window, windows))
all_models <- setdiff(
  models, c("curve, k = 15", "estimated bend, k = 15")
)
# Four root priors, to keep the more detailed figures readable.
main_models <- c("curve", "estimated bend", "uniform", "expgrowth")
p_onset <- onset |>
  filter(window == "all", model %in% all_models) |>
  ggplot(aes(x = error, y = growth, colour = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(~delays, labeller = label_both) +
  scale_y_discrete(limits = rev) +
  labs(x = "Error of imputed onsets (days)", y = NULL, colour = NULL) +
  scale_models +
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
  scale_models +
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

- A flat prior puts onsets too early in growth and too late in decline,
  most of all with long delays (Figure [4.1](#fig:onset-plot)).
- The curves and exponential growth are close to the truth at 5% growth
  and decline.
- Averaged over everyone, the kinds of curve give nearly the same onsets
  as each other. They differ more among the few people recorded at the
  quiet end of an outbreak (Figure [4.2](#fig:onset-when-plot)).
- With 3% growth and long delays every fit is out, the flat prior too
  early and the others too late.
- On the peaked line list every fit is a little late, the flat prior
  least.
- The Gaussian process gives the same onsets as the other curves.
- The fits with an estimated bend give onsets close to those of the
  default curve. They can sample badly, likely because a line list with
  steady growth holds little information on how much the curve bends.
- Do not rely on these fits, which had an R-hat above 1.01, fewer than
  400 effective samples or more than 1% divergent transitions: the
  estimated bend (growing 3%, long delays) and the Gaussian process
  (flat, short delays).

Exponential growth assumes one growth rate over the whole period. It
comes close to the simulated rate in both growth and decline at 5% a day
with long delays.

The growth rate differs between the start, the middle and the end of the
period, so the effect of the root prior does too. We therefore split
people by when their first date was recorded.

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

- The first two weeks of growth hold few people, so the intervals there
  are wide (Figure [4.2](#fig:onset-when-plot)).
- In growth at 5% with long delays, people first recorded then have
  imputed onsets much too early with a flat prior, and closer to the
  truth with the other three.
- In a decline at 5% with long delays, people first recorded in the last
  two weeks have onsets too late with a flat prior. The other three put
  them 8 to 12 days too early, most with the default curve and least
  with exponential growth. Only 11 people are in that window, so the
  intervals are wide.
- When incidence is flat the four fits agree.
- On the peaked line list every fit is close to the truth near the peak.
  People first recorded in its first two weeks have onsets too late with
  both curves, which put too few onsets there.
- In a decline at 5% with short delays, people first recorded in the
  last two weeks have onsets too early with both curves and exponential
  growth, with wide intervals, and a flat prior is close to the truth.

## 5 Bias in the delays and the error probability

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
  labs(x = "Mean delay (days) or error probability", y = NULL, colour = NULL) +
  scale_models +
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
delays little when they are short and more when they are long. In a
decline with long delays a flat prior puts onsets too late, which
shortens the delays from onset. The error probability is then well above
the true value. With long delays and 3% growth both curves and
exponential growth give delays below the truth, and a flat prior is near
it.

## 6 How well the fitted curve follows true onsets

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
root <- root |>
  filter(model %in% all_models) |>
  mutate(line_list = factor(line_list, pull(scenarios, line_list)))
p_curve <- ggplot(onsets, aes(x = date)) +
  geom_col(aes(y = share), fill = "grey80", width = 1) +
  geom_ribbon(
    data = root, aes(ymin = lower, ymax = upper, fill = model),
    alpha = 0.3
  ) +
  geom_line(data = root, aes(y = median, colour = model)) +
  facet_wrap(~line_list, ncol = 3) +
  labs(x = NULL, y = "Share of onsets per day", fill = NULL, colour = NULL) +
  scale_models +
  theme_epidist()
# How far a curve can bend, with the default `k` and with a larger one.
bend_sims <- c(sims[peaked], wave_sims)
bend_models <- c("curve", "curve, k = 15", "estimated bend, k = 15")
bend_fits <- list_modify(discard_at(fit_waves, "expgrowth"), !!!map(
  set_names(bend_models), \(m) c(by_model[[m]][peaked], fit_waves[[m]])
))
# Stack one table of every line list.
stack_lists <- function(tables) {
  out <- bind_rows(tables, .id = "line_list") |>
    mutate(line_list = factor(line_list, names(bend_sims)))
  return(out)
}
bend_curves <- bend_fits |>
  map(\(fits) stack_lists(map(fits, "curve"))) |>
  bind_rows(.id = "model") |>
  mutate(model = factor(model, names(model_colours)))
bend_onsets <- stack_lists(map(bend_sims, "people")) |>
  count(line_list, date = onset) |>
  mutate(share = n / n_people)
bend_truth <- stack_lists(map(bend_sims, "incidence"))
p_waves <- ggplot(bend_curves, aes(x = date)) +
  geom_col(data = bend_onsets, aes(y = share), fill = "grey80", width = 1) +
  geom_line(data = bend_truth, aes(y = incidence), linetype = "dashed") +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = model), alpha = 0.2) +
  geom_line(aes(y = median, colour = model)) +
  facet_wrap(~line_list, ncol = 2, scales = "free") +
  labs(x = NULL, y = "Share of onsets per day", fill = NULL, colour = NULL) +
  scale_models +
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

Figure [6.1](#fig:curve-plot) shows that every kind of curve follows the
shape of the true onsets in each line list, and that they nearly
overlap.

- On the peaked line list the cubic and the natural spline have a lower,
  broader peak than the other curves.
- The default curve has more terms than those two, so it also shows
  small bends in the flat and steady line lists that were not simulated.
- The curves smooth the sharpest changes, such as the end of growth at
  5% a day and the peak (for its limits, see the [model
  vignette](https://epidisttree.epinowcast.org/articles/model.html#root-limitations)).
- In the week around the peak the default curve is close to the share we
  simulated. By chance more of these 400 people had their onset that
  week, so the curve is below the bars.
- In the last week the default curve is uncertain.

Code

``` r

p_waves
```

![Share of true onsets on each day (bars), the simulated share (dashed
line) and the fitted root curves with 90% credible intervals (coloured
lines), for the line lists with a peak, two waves and a recent
peak.](figures/growth-rates-waves-plot-1.png)

Figure 6.2: Share of true onsets on each day (bars), the simulated share
(dashed line) and the fitted root curves with 90% credible intervals
(coloured lines), for the line lists with a peak, two waves and a recent
peak.

Figure [6.2](#fig:waves-plot) shows how `k` and the kind of curve change
what it can follow.

- On the peaked line list, `k = 15` with `fx = TRUE` follows the peak
  more closely than the default curve. Its intervals are wider, and it
  turns up at the end of March, which was not simulated.
- With an estimated bend, `k = 15` is smoother and its peak is lower.
- Neither curve with `k = 15` moved the imputed onsets near the peak.
- With two waves, the default curve and the estimated bend find both, on
  about the right days, though they smooth the peaks. The estimated bend
  is the smoother of the two, with lower peaks and a shallower dip
  between them. The curve with `k = 4` is nearly flat and misses both
  waves.
- After a recent peak no curve turns down, though the simulated outbreak
  falls by 5% a day in the last week. The default curve and the same
  curve with `k = 4` level off, while the Gaussian process and the
  estimated bend keep growing. Only the 95% interval of the default
  curve for growth in that week includes the simulated rate, and only
  just.
- Exponential growth has one rate for the whole outbreak, so it cannot
  show a recent fall.
- Do not rely on these fits, which had an R-hat above 1.01, fewer than
  400 effective samples or more than 1% divergent transitions: the
  estimated bend (just peaked) and the Gaussian process (just peaked).
- Only 49 of the 400 people in that line list have an onset in the last
  week, because many people with later onsets had no date recorded yet.
  The imputed onsets of people first recorded in the last two weeks are
  still close to the truth in all five fits.

Use a larger `k` when an outbreak has more than two waves, and `k = 4`
when you know it has a single peak and want a smoother curve. If a
larger `k` follows bends you do not believe, leave out `fx = TRUE` to
make the curve smoother, though the fit takes longer. Check that such a
fit sampled well. In the last days of an outbreak that may have just
peaked, do not read the direction of the curve as the direction of the
outbreak.

## 7 Fit time and sampling efficiency

![Sampling time with two chains in parallel and smallest bulk effective
sample size per second of the coefficients and the parameters of the
curves, by root prior. Each point is one fit to one line list, and the
shape is the length of the delays. Both axes are on a log
scale.](figures/growth-rates-cost-1.png)

Figure 7.1: Sampling time with two chains in parallel and smallest bulk
effective sample size per second of the coefficients and the parameters
of the curves, by root prior. Each point is one fit to one line list,
and the shape is the length of the delays. Both axes are on a log scale.

Figure [7.1](#fig:cost) shows that the default curve, the cubic and the
natural spline take about as long as a flat prior.

- The curve with an estimated bend takes about 4 times as long as a flat
  prior, and has fewer effective samples per second than every root
  prior but the Gaussian process.
- The Gaussian process is the slowest.
- Exponential growth takes longer than the default curve, as its growth
  rate is also part of every delay distribution.
- Long delays add days to sum over, so the default curve takes longer
  with long delays.
