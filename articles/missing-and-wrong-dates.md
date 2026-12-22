# Missing and wrong dates

## 1 Introduction

This article is for people choosing how `epidisttree` models dates that
are missing or wrong. By default one probability that a date is missing
(`pmiss`) and one that it is wrong (`perror`) are shared by every event,
and we assume that a wrong date is equally likely to fall on any day of
the window. Each can be made richer: an *offset* gives an event its own
probability, a formula lets a probability vary with a covariate, and an
*error family* puts wrong dates near the true date. The [model
article](https://epidisttree.epinowcast.org/articles/model.html#missing)
defines these. Here we look at what each default assumes, when you might
want another setting, and how the options compare on simulated line
lists built to need them.

### 1.1 What are we going to do in this article

1.  Simulate five line lists with different patterns of missing and
    wrong dates.
2.  Fit each with the default model and with formulas for the patterns.
3.  Compare the estimated probabilities and delays with the truth.
4.  Compare the cost of each fit.

### 1.2 What you will learn

- How to set the probabilities of missing and wrong dates by event or
  covariate.
- How to use a Laplace or mixture kernel for wrong dates.
- How these choices change the estimated probabilities and delays.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md) and
the
[error](https://epidisttree.epinowcast.org/articles/model.html#errors)
and
[missingness](https://epidisttree.epinowcast.org/articles/model.html#missing)
sections of the model article. For missingness in a real line list, see
the [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.md), and for
line lists cut before every event has happened, the [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.md).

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

This section sets up the delays and simulates the five line lists. Each
line list holds about 600 people with onsets over 90 days, growing by 2%
a day. The delays run from onset to report, from onset to
hospitalisation and from hospitalisation to death. Each line list is
extracted on the last onset day, so recent cases have dates still to
come. One more copy of the per-event missing line list is extracted 120
days later, once every event has happened.

Code

``` r

delays <- epidisttree_delays(
  c("onset", "onset", "hosp"), c("report", "hosp", "death"),
  name = c("report", "hosp", "death")
)
```

These are the three delays of every line list.

Click to expand for code to simulate the line lists

Code

``` r

delay_names <- c("onset to report", "onset to hosp", "hosp to death")
true_delays <- tibble(
  delay = delay_names, mean = c(4, 6, 10), sd = c(2, 3, 5)
)
events <- c("onset", "report", "hosp", "death")
start <- as.Date("2025-01-01")
end <- start + 89
simulate_line_list <- function(seed, n = 600, pmiss = 0.2, perror = 0.05,
                               obs = end, ...) {
  set.seed(seed)
  sim <- simulate_epidisttree(
    n, delays,
    mean = pull(true_delays, mean), sd = pull(true_delays, sd),
    start = start, end = end, pgrowth = 0.02,
    pmiss = pmiss, perror = perror, obs_date = obs, max_delay = 60, ...
  )
  observed <- sim |>
    pluck("observed") |>
    mutate(id = row_number())
  return(observed)
}
sims <- list(
  shared = simulate_line_list(1),
  `per-event missing` = simulate_line_list(
    2,
    pmiss = c(onset = 0.4, report = 0.05, hosp = 0.15, death = 0.3)
  ),
  `two sites` = bind_rows(
    a = simulate_line_list(3, n = 300, pmiss = 0.1),
    b = simulate_line_list(4, n = 300, pmiss = 0.4),
    .id = "site"
  ) |>
    mutate(id = row_number()),
  `per-event errors` = simulate_line_list(
    5,
    perror = c(onset = 0.2, report = 0.02, hosp = 0.02, death = 0.02)
  ),
  `near and far errors` = simulate_line_list(
    6,
    perror = 0.15, error = c("uniform", "laplace"),
    errortheta = c(0.3, 0.7), errorscale = 2
  )
)
# The per-event missing line list extracted once every event has happened.
retro <- simulate_line_list(
  2,
  pmiss = c(onset = 0.4, report = 0.05, hosp = 0.15, death = 0.3),
  obs = end + 120
)
# The true probability of each event in each line list.
truth_probs <- bind_rows(
  tibble(
    line_list = "shared", event = events, pmiss = 0.2, perror = 0.05
  ),
  tibble(
    line_list = "per-event missing", event = events,
    pmiss = c(0.4, 0.05, 0.15, 0.3), perror = 0.05
  ),
  tibble(
    line_list = "two sites", site = rep(c("a", "b"), each = 4),
    event = rep(events, 2), pmiss = rep(c(0.1, 0.4), each = 4),
    perror = 0.05
  ),
  tibble(
    line_list = "per-event errors", event = events, pmiss = 0.2,
    perror = c(0.2, 0.02, 0.02, 0.02)
  ),
  tibble(
    line_list = "near and far errors", event = events, pmiss = 0.2,
    perror = 0.15
  )
)
```

The line lists hold 563 to 594 people, as people with no recorded date,
or with an onset after the extraction date, are left out. Each is one
simulated dataset, so the intervals below are posterior intervals for
that dataset, not spread across repeated simulations.

## 3 Fits

This section defines a function to fit and summarise a model, then fits
every model.

Click to expand for code to fit and summarise a model

Code

``` r

fit_epidisttree <- function(sim, formula = bf(mu ~ 1),
                           error = "uniform", obs = end, prior = NULL,
                           threads = NULL) {
  model_data <- as_epidist_tree_model(
    sim, delays,
    obs_date = obs, id = "id"
  )
  fit <- epidist(
    model_data,
    formula = formula, family = epidisttree_family(error = error),
    prior = prior, backend = "cmdstanr", chains = 2, cores = 2, seed = 1,
    threads = threads, refresh = 0, silent = 2
  )
  delay_draws <- epidisttree_delay_summary_draws(fit) |>
    filter(delay %in% delay_names) |>
    select(delay, .draw, mean, sd)
  probs <- epidisttree_prob_draws(fit)
  draws <- as_draws_df(fit)
  # The kernel's scale and its mixing weight, the uniform family being the
  # reference of the softmax.
  kernel <- NULL
  if ("b_errorscale_Intercept" %in% names(draws)) {
    mixture <- "b_errorthetalaplace_Intercept" %in% names(draws)
    kernel <- draws |>
      as_tibble() |>
      transmute(
        .draw = row_number(),
        scale = exp(b_errorscale_Intercept),
        weight = if (mixture) plogis(b_errorthetalaplace_Intercept) else 1
      )
  }
  conv <- draws |>
    subset_draws("^b_", regex = TRUE) |>
    summarise_draws("rhat", "ess_bulk")
  return(list(
    delays = delay_draws,
    probs = select(probs, any_of(c("site", "event", ".draw", "pmiss", "perror"))),
    kernel = kernel,
    max_delay = attr(model_data, "max_delay"),
    # Wall time of sampling, with the chains in parallel.
    seconds = max(rowSums(rstan::get_elapsed_time(fit$fit))),
    rhat = max(pull(conv, rhat), na.rm = TRUE),
    ess = min(pull(conv, ess_bulk), na.rm = TRUE)
  ))
}
```

Each fit is one job of the fit-epidisttree workflow, which stores its
draws for the knit to read. The declaration lists the line list and
model of every fit.

Code

``` r

by_event <- bf(mu ~ 1, pmissreport ~ 1, pmisshosp ~ 1, pmissdeath ~ 1)
model_specs <- list(
  default = list(),
  `pmiss by event` = list(formula = by_event),
  `pmiss by site` = list(formula = bf(mu ~ 1, pmiss ~ site)),
  `perror by event` = list(formula = bf(mu ~ 1, perroronset ~ 1)),
  laplace = list(
    error = "laplace",
    prior = prior(
      normal(log(10), 0.5),
      class = "Intercept", dpar = "errorscale"
    ),
    # Each chain takes two threads, so the fit uses the four cores of a runner.
    threads = threading(2)
  ),
  `uniform + laplace` = list(error = c("uniform", "laplace"))
)
# One fit of a model to a line list, as its draws.
fit_declared <- function(line_list, model) {
  retro_list <- line_list %in% c("retro default", "retro by event")
  sim <- if (retro_list) retro else pluck(sims, line_list)
  args <- c(list(sim), pluck(model_specs, model))
  if (retro_list) args$obs <- Inf
  return(do.call(fit_epidisttree, args))
}
edt_fits <- list(
  fn = fit_declared,
  dir = file.path("epidisttree-fits", "missing-and-wrong-dates"),
  args = c(
    map(names(sims), \(l) list(line_list = l, model = "default")),
    list(
      list(line_list = "per-event missing", model = "pmiss by event"),
      list(line_list = "two sites", model = "pmiss by site"),
      list(line_list = "per-event errors", model = "perror by event"),
      list(line_list = "near and far errors", model = "laplace"),
      list(line_list = "near and far errors", model = "uniform + laplace"),
      list(line_list = "retro default", model = "default"),
      list(line_list = "retro by event", model = "pmiss by event")
    )
  )
)
```

Code

``` r

fit_stored <- stored_edt_fits(
  edt_fits$fn, edt_fits$dir, "missing-and-wrong-dates.Rmd.orig"
)
fit_default <- map(
  set_names(names(sims)),
  \(l) fit_stored(line_list = l, model = "default")
)
```

The default model, with one shared `pmiss` and `perror` and uniform
errors, is fitted to every line list. Each fit runs two chains in
parallel and uses the default `max_delay` of each delay.

Code

``` r

fit_pmiss_event <- fit_stored(
  line_list = "per-event missing", model = "pmiss by event"
)
fit_pmiss_site <- fit_stored(line_list = "two sites", model = "pmiss by site")
fit_perror_event <- fit_stored(
  line_list = "per-event errors", model = "perror by event"
)
fit_laplace <- fit_stored(line_list = "near and far errors", model = "laplace")
fit_mixture <- fit_stored(
  line_list = "near and far errors", model = "uniform + laplace"
)
```

A Laplace kernel can only explain a wrong date within the distance it
extends, which is set from the prior on its scale. With the default
prior that distance is shorter than the far wrong dates in this line
list, so the kernel alone could not explain them. The Laplace-only fit
therefore uses a prior centred on a 10-day scale, which extends far
enough to cover every date in the line list.

Code

``` r

fit_retro_default <- fit_stored(
  line_list = "retro default", model = "default"
)
fit_retro_event <- fit_stored(
  line_list = "retro by event", model = "pmiss by event"
)
```

Each richer model is fitted to the line list it is built for. The line
list extracted after every event has happened is fitted with the default
and with the per-event offsets. Both fits use `obs_date = Inf`, which
turns off right censoring and right truncation. Onset takes the shared
`pmiss` in the per-event fit, and the other events each have an offset.

The default `max_delay` in the shared line list is 19 days for onset to
report, 61 for onset to hospitalisation and 38 for hospitalisation to
death.

Click to expand for code to combine the fits

Code

``` r

# One row per fit, with its results in a list column.
fits <- tribble(
  ~line_list, ~fit, ~res,
  "shared", "default", pluck(fit_default, "shared"),
  "per-event missing", "default", pluck(fit_default, "per-event missing"),
  "per-event missing", "pmiss by event", fit_pmiss_event,
  "two sites", "default", pluck(fit_default, "two sites"),
  "two sites", "pmiss by site", fit_pmiss_site,
  "per-event errors", "default", pluck(fit_default, "per-event errors"),
  "per-event errors", "perror by event", fit_perror_event,
  "near and far errors", "default", pluck(fit_default, "near and far errors"),
  "near and far errors", "laplace", fit_laplace,
  "near and far errors", "uniform + laplace", fit_mixture
)
fit_levels <- c(
  "default", "pmiss by event", "pmiss by site", "perror by event",
  "laplace", "uniform + laplace"
)
collect <- function(part) {
  out <- fits |>
    pmap(\(line_list, fit, res) {
      x <- pluck(res, part)
      if (is.null(x)) {
        return(NULL)
      }
      return(mutate(x, line_list = line_list, fit = fit))
    }) |>
    bind_rows() |>
    mutate(
      fit = factor(fit, fit_levels),
      line_list = factor(line_list, names(sims))
    )
  return(out)
}
delay_est <- collect("delays") |>
  pivot_longer(c(mean, sd), names_to = "summary", values_to = "value") |>
  mutate(delay = factor(delay, delay_names))
delay_truth <- true_delays |>
  pivot_longer(c(mean, sd), names_to = "summary", values_to = "value") |>
  mutate(delay = factor(delay, delay_names))
prob_est <- collect("probs") |>
  mutate(event = factor(event, events))
# Posterior median and 90% interval of a vector of draws.
mi <- function(x, digits = 2) {
  q <- round(quantile(x, c(0.5, 0.05, 0.95)), digits)
  return(sprintf("%s (%s to %s)", q[1], q[2], q[3]))
}
# One delay summary of one fit.
dl <- function(l, f, d, s = "mean", digits = 1) {
  x <- delay_est |>
    filter(line_list == l, fit == f, delay == d, summary == s) |>
    pull(value)
  return(mi(x, digits))
}
# One probability of one fit, for one event and optionally one site.
pr <- function(l, f, e, p = "pmiss", s = NULL) {
  x <- prob_est |>
    filter(line_list == l, fit == f, event == e)
  if (!is.null(s)) x <- filter(x, site == s)
  return(mi(pull(x, all_of(p))))
}
```

## 4 Missing dates

By default every event shares one probability that its date is missing.
When some events go unrecorded more often, such as outcomes, an offset
gives each event its own probability, and a formula lets it depend on
covariates such as site. We compare these options with the default once
every event has happened, and when recent events may still be to come.

When every event has happened, an unrecorded date can only be missing.
Each row’s likelihood is then its delays and errors times `pmiss` for
each unrecorded event and `1 - pmiss` for each recorded one, divided by
the probability that at least one date is recorded. The missingness
terms do not depend on the true dates, so `pmiss` cannot move the
delays, `perror` or the imputed dates. So `epidisttree` fixes `pmiss`
when no row is censored, unless the formula names it or one of its
offsets. In the per-event missing line list extracted after every event,
the default estimates a mean delay from hospitalisation to death of 10.7
(10.2 to 11.2) days and the per-event fit 10.6 (10.2 to 11.2), against a
truth of 10. Both are above 10 because the true delays drawn for this
line list average 10.5 days. So in a retrospective line list the shared
default is enough for the delays, and offsets only add per-event missing
rates.

Missingness matters when the line list is cut before every event has
happened. An unrecorded event near the extraction date is then either
missing or not yet happened, and `pmiss` sets the balance between the
two. The rest of this section uses line lists extracted on the last
onset day. The [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.md)
covers right censoring and truncation in more depth.

Click to expand for code to plot the missingness estimates

Code

``` r

miss_lists <- c("shared", "per-event missing", "two sites")
miss_truth <- truth_probs |>
  filter(line_list %in% miss_lists) |>
  mutate(
    line_list = factor(line_list, names(sims)), event = factor(event, events)
  )
p_pmiss <- prob_est |>
  filter(line_list %in% miss_lists) |>
  mutate(site = if_else(is.na(site), "", paste("site", site))) |>
  ggplot(aes(x = pmiss, y = interaction(site, event, sep = " "), colour = fit)) +
  geom_point(
    data = miss_truth |>
      mutate(site = if_else(is.na(site), "", paste("site", site))),
    aes(x = pmiss, y = interaction(site, event, sep = " ")),
    inherit.aes = FALSE, shape = 4, size = 3
  ) +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(~line_list, scales = "free_y") +
  scale_y_discrete(limits = rev) +
  labs(x = "Probability a date is missing", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_pmiss
```

![Posterior median and 66% and 95% credible intervals of the probability
that each event's date is missing, by line list and fit. Crosses are the
true values.](figures/missing-and-wrong-dates-pmiss-plot-1.png)

Figure 4.1: Posterior median and 66% and 95% credible intervals of the
probability that each event’s date is missing, by line list and fit.
Crosses are the true values.

Figure [4.1](#fig:pmiss-plot) shows the probability that each event is
missing.

- In the shared line list the default recovers the true missing
  probability of 0.2, estimating 0.19 (0.17 to 0.2).
- Where events are missing at different rates, the default puts every
  event at one rate, 0.21 (0.19 to 0.23), between the true rates.
- The per-event fit recovers each event’s rate.
- With two sites the default gives one rate between the two, and
  `pmiss ~ site` recovers the rate of each site.

Click to expand for code to plot the delays

Code

``` r

plot_delays <- function(lists) {
  p <- delay_est |>
    filter(line_list %in% lists) |>
    ggplot(aes(x = value, y = line_list, colour = fit)) +
    geom_vline(
      data = delay_truth,
      aes(xintercept = value), linetype = "dashed", colour = "grey50"
    ) +
    stat_pointinterval(position = position_dodge(width = 0.6)) +
    facet_wrap(summary ~ delay, scales = "free_x", nrow = 2) +
    scale_y_discrete(limits = rev) +
    labs(x = "Days", y = NULL, colour = NULL) +
    scale_colour_epidist() +
    theme_epidist()
  return(p)
}
p_miss_delays <- plot_delays(miss_lists)
```

Code

``` r

p_miss_delays
```

![Posterior median and 66% and 95% credible intervals of the mean and
standard deviation of each delay, by line list and fit, for the
missingness line lists. The dashed lines are the true
values.](figures/missing-and-wrong-dates-miss-delays-plot-1.png)

Figure 4.2: Posterior median and 66% and 95% credible intervals of the
mean and standard deviation of each delay, by line list and fit, for the
missingness line lists. The dashed lines are the true values.

Figure [4.2](#fig:miss-delays-plot) shows the delays.

- In the shared line list the default recovers the mean delay from
  hospitalisation to death, at 10.3 (9.7 to 10.9) days against a true
  10.
- Where events are missing at different rates, the default shifts the
  delays slightly. The shift is small against the width of either
  interval, in this one line list.
- The default and the per-event fit both recover the onset to
  hospitalisation delay.
- With two sites the default and `pmiss ~ site` give the same delays.

### 4.1 Covariates and open pathways

A formula for `pmiss` applies to every event. A formula for an event’s
offset adds terms for that event alone. For example, this gives the
missingness of every event a site effect and adds an age effect for
hospitalisation alone.

Code

``` r

bf(mu ~ 1, pmiss ~ site, pmisshosp ~ age)
```

With open pathways, such as died and recovered, the missingness of an
outcome that only some pathways have is confounded with the pathway
probabilities. A case with no outcome recorded long after onset may be a
death with its date missing or a recovery with its date missing. So the
probabilities of each outcome and the missingness of each outcome cannot
all be estimated from the data. There are three choices.

- Free at most one outcome’s offset, and let the other share `pmiss`
  with the events every pathway has, as those events inform it.
- Give one outcome’s offset an informative prior.
- Add a column that flags how each case’s outcome was followed up, and
  use it in the `pmiss` formula.

Code

``` r

# One outcome has its own missingness.
bf(mu ~ 1, pmissdeath ~ 1)
# Both outcomes can be missing at their own rates, with an informative prior.
bf(mu ~ 1, pmissdeath ~ 1, pmissrecovered ~ 1)
prior(normal(0, 0.5), class = "Intercept", dpar = "pmissrecovered")
# A follow-up flag explains the missing outcomes.
bf(mu ~ 1, pmiss ~ followed_up)
```

## 5 Wrong dates

By default a wrong date falls uniformly over the outbreak, with one
probability shared by every event. If one event is wrong more often, an
offset gives it its own probability. If wrong dates fall near the true
date, such as a slip of a day or two, a Laplace or normal error family,
or a mixture with the uniform, describes them better. We compare these
options with the default on a line list where onset is wrong more often,
and one where wrong dates fall near the true date.

Click to expand for code to plot the error estimates

Code

``` r

err_lists <- c("per-event errors", "near and far errors")
err_truth <- truth_probs |>
  filter(line_list %in% err_lists) |>
  mutate(
    line_list = factor(line_list, names(sims)), event = factor(event, events)
  )
p_perror <- prob_est |>
  filter(line_list %in% err_lists) |>
  ggplot(aes(x = perror, y = event, colour = fit)) +
  geom_point(
    data = err_truth, aes(x = perror, y = event),
    inherit.aes = FALSE, shape = 4, size = 3
  ) +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(~line_list, scales = "free_x") +
  scale_y_discrete(limits = rev) +
  labs(x = "Probability a date is wrong", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
p_err_delays <- plot_delays(err_lists)
kernel <- collect("kernel")
```

Code

``` r

p_perror
```

![Posterior median and 66% and 95% credible intervals of the probability
that each event's date is wrong, by line list and fit. Crosses are the
true values.](figures/missing-and-wrong-dates-perror-plot-1.png)

Figure 5.1: Posterior median and 66% and 95% credible intervals of the
probability that each event’s date is wrong, by line list and fit.
Crosses are the true values.

Figure [5.1](#fig:perror-plot) shows the probability that each event’s
date is wrong.

- Where onset is wrong more often, the default puts every event at one
  probability, 0.06 (0.05 to 0.07), between the true 0.2 for onset and
  0.02 for the other events.
- `perroronset ~ 1` recovers the probability of each event.
- In the line list with dates near and far from the truth, the uniform
  default misses most of the errors, estimating 0.05 (0.04 to 0.06)
  against a truth of 0.15.
- The mixture and the Laplace kernel alone estimate more of them, and
  the mixture comes closest.

The mixture puts 0.74 (0.61 to 0.83) of wrong dates near the true date,
against a truth of 0.7, with a kernel scale of 2.08 (1.23 to 3.68) days
against 2. The Laplace kernel alone has a scale of 23.61 (18.27 to
31.89) days, as it must also explain the dates that are far off.

Code

``` r

p_err_delays
```

![Posterior median and 66% and 95% credible intervals of the mean and
standard deviation of each delay, by line list and fit, for the error
line lists. The dashed lines are the true
values.](figures/missing-and-wrong-dates-err-delays-plot-1.png)

Figure 5.2: Posterior median and 66% and 95% credible intervals of the
mean and standard deviation of each delay, by line list and fit, for the
error line lists. The dashed lines are the true values.

Figure [5.2](#fig:err-delays-plot) shows the delays.

- Where onset is wrong more often, the default and the per-event fit
  both recover the mean delay from onset to report.
- With dates near the truth, the uniform default overstates the standard
  deviation from onset to report, at 2.6 (2.3 to 3) days against a
  true 2. The mixture and the Laplace kernel alone come closer.
- For hospitalisation to death the three give similar standard
  deviations, near the true 5.

## 6 Cost

This section compares the time each fit took.

Code

``` r

fits |>
  mutate(seconds = map_dbl(res, "seconds")) |>
  ggplot(aes(x = seconds, y = line_list, colour = fit)) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(x = "Seconds (log scale)", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

![Sampling time with two chains in parallel, by line list and fit. Each
point is a single run.](figures/missing-and-wrong-dates-cost-plot-1.png)

Figure 6.1: Sampling time with two chains in parallel, by line list and
fit. Each point is a single run.

Richer models take longer, and error kernels most of all (Figure
[6.1](#fig:cost-plot)). On the same line list the mixture of a uniform
and a Laplace kernel took 12.6 times as long as the default. The Laplace
kernel alone took longest, 16.7 times as long, as its wide scale makes
it sum over many days. It also ran on four cores where the other fits
used two, so it needed still more computing time than that. Each fit is
a single run, so only large differences say something.

## 7 Summary

- The shared default is enough for the delays when every event has
  happened by the extraction date, as `pmiss` then does not affect them.
- It is also enough when events are missing at similar rates.
- When events are missing at different rates and the line list is
  recent, free an offset for each event that differs, such as
  `pmisshosp ~ 1`, to estimate each event’s rate. In this line list it
  moved the delays little.
- When missingness differs by a known group, give `pmiss` a formula,
  such as `pmiss ~ site`.
- A shared `perror` is enough when wrong dates are uniform, even if one
  event is wrong more often.
- When wrong dates fall near the true date, use
  `epidisttree_family(error = c("uniform", "laplace"))`. A kernel alone
  has no room for dates that are far off.
