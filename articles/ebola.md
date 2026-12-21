# Ebola: comparing epidisttree with chronofix

## 1 Introduction

This article fits `epidisttree` and
[chronofix](https://epic-ic.github.io/chronofix/) to the West African
Ebola line list analysed in
[chronofix-analysis](https://github.com/epic-ic/chronofix-analysis). It
is for users who want to compare the two packages on real data. For a
first fit, see the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md)
instead.

### 1.1 What are we going to do in this article

1.  Load 500 cases from the line list.
2.  Fit `epidisttree` with its defaults, `epidisttree` with the settings
    of `chronofix` and `chronofix` to the cases that chronofix-analysis
    keeps.
3.  Compare delays, flagged dates and imputed onsets.
4.  Compare speed as the line list grows.

### 1.2 What you will learn

- How to fit `epidisttree` and `chronofix` to the same Ebola cases.
- How their delays, imputed onset dates and error probabilities compare.
- How fast each fit is as the line list grows.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md) and
[epidisttree and
chronofix](https://epidisttree.epinowcast.org/articles/chronofix.md).

### 1.4 Packages used in this article

We use `epidisttree`, `epidist`, `chronofix`
(`remotes::install_github("epic-ic/chronofix")`), CmdStan, `brms`,
`dplyr`, `tidyr`, `purrr`, `ggplot2`, `patchwork`, `tidybayes` and
`posterior`.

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
library(patchwork)
```

## 2 Data

The line list is the supplementary data of Garske et al. (2017),
compiled by the WHO Ebola Response Team. We download it from
chronofix-analysis and select cases as chronofix-analysis does. Each
case has up to four dates and follows one of four pathways: community or
hospitalised, alive or dead.

Click to expand for code to download and prepare the line list

Code

``` r

url <- file.path(
  "https://raw.githubusercontent.com/epic-ic/chronofix-analysis",
  "3c1317d859772a83b46045efc48c47d153bdb808", "src", "ebola_fit",
  "rstb20160308supp1.csv"
)
events <- c("onset", "case_report", "hospitalisation", "outcome_report")
ebola <- read.csv(url) |>
  mutate(row_id = row_number()) |>
  filter(EpiCaseDef == "confirmed", !retrospective) |>
  transmute(
    row_id,
    country = Country,
    # An unknown hospitalisation or outcome stays NA, so that the cases
    # chronofix-analysis drops can be kept as open rows.
    setting = if_else(HospitalizedEver == "Yes", "hospitalised", "community"),
    outcome = if_else(FinalStatus == "Dead", "dead", "alive"),
    onset = as.Date(DateOnset),
    case_report = as.Date(DateReport),
    hospitalisation = as.Date(DateHospitalCurrentAdmit),
    outcome_report = as.Date(DateOutcomeComp)
  ) |>
  mutate(
    # The pathways that agree with what is known about each case.
    pathway = map2(setting, outcome, \(s, o) {
      s <- if (is.na(s)) c("community", "hospitalised") else s
      o <- if (is.na(o)) c("alive", "dead") else o
      return(as.vector(outer(s, o, paste, sep = "-")))
    }),
    # chronofix-analysis drops the outcome report of community survivors.
    outcome_report = if_else(
      map_lgl(pathway, identical, "community-alive"), as.Date(NA),
      outcome_report
    )
  ) |>
  select(-setting) |>
  filter(if_any(all_of(events), \(x) !is.na(x)))

# The cases whose pathway is known, with it as a character column. These
# are the cases that `filter_data()` of chronofix-analysis keeps.
known <- function(cases) {
  out <- cases |>
    filter(lengths(pathway) == 1) |>
    mutate(pathway = unlist(pathway))
  return(out)
}

# A sample within each set of possible pathways, so each keeps its share.
sample_cases <- function(n, from = ebola, seed = 20161208) {
  set.seed(seed)
  # Sample each set in turn, keeping the line list order.
  out <- from |>
    mutate(
      .row = row_number(), .key = map_chr(pathway, paste, collapse = " ")
    ) |>
    group_by(.key) |>
    slice(sample.int(n(), round(n * n() / nrow(from)))) |>
    ungroup() |>
    arrange(.row) |>
    select(-.row, -.key)
  return(out)
}
# The main comparison uses known pathways, as chronofix-analysis does.
cases <- sample_cases(500, known(ebola))
# Sizes of the line lists of known-pathway cases for the speed comparison.
sizes <- c(250, 500, 1000, 2000, 5000)
# Cases whose pathway is open, as chronofix-analysis drops them.
n_open_all <- sum(lengths(ebola$pathway) > 1)
```

Of the 13202 cases, 7439 have a known outcome and hospitalisation. These
are the cases chronofix-analysis keeps, and the main comparison fits all
three models to a sample of 500 of them. The other 5763 cases have an
unknown outcome or hospitalisation. `epidisttree` can keep each as an
*open row*, a case whose possible pathways are those that agree with
what is known. The [speed section](#speed) fits larger line lists, up to
all 13202 cases for `epidisttree`.

chronofix-analysis drops cases with an unknown outcome or
hospitalisation. Dropping them can bias estimates, most of all pathway
probabilities such as the case fatality ratio, when status is unknown
more often for some pathways. The `epidisttree` defaults can keep these
cases as cases with several possible pathways. The [cfrnow
article](https://epidisttree.epinowcast.org/articles/cfrnow.md) shows
this, and the [pathways section of the model
vignette](https://epidisttree.epinowcast.org/articles/model.html#pathways)
explains the model.

## 3 Model

chronofix-analysis gives each pathway its own copy of every delay.
`epidisttree` defines each delay once and puts pathway differences in
the formula.

Code

``` r

hosp <- c("hospitalised-alive", "hospitalised-dead")
delays <- epidisttree_delays(
  from = c("onset", "onset", "hospitalisation", "onset"),
  to = c("case_report", "hospitalisation", "outcome_report", "outcome_report"),
  pathway = list(
    c("community-alive", "community-dead", hosp), hosp, hosp,
    "community-dead"
  ),
  name = c("report", "hosp", "outcome", "death")
)
formula_known <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome, shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1, perror ~ 1
)
# Which events of an open row are missing depends on its pathway, so the fits
# of the full line list also model the probability that a date is missing.
formula_open <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome, shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1, perror ~ 1,
  pmiss ~ 1, pmissoutcomereport ~ 0 + place
)
# `0 + x` terms have flat priors by default.
prior <- c(
  prior(normal(2, 1), class = "b"),
  prior(normal(1, 1), class = "b", dpar = "shape"),
  prior(normal(2, 1), class = "b", dpar = "muhosp"),
  prior(normal(1, 1), class = "b", dpar = "shapehosp"),
  prior(normal(2, 1), class = "b", dpar = "muoutcome"),
  prior(normal(1, 1), class = "b", dpar = "shapeoutcome")
)
```

The three fits are:

- *epidisttree, defaults*: a smooth curve over calendar time as the
  prior on each onset date, and wrong dates over the default range;
- *epidisttree, chronofix settings*: `epidisttree` with the settings of
  `chronofix`: a flat prior on onset dates and wrong dates from 15 days
  before the earliest date;
- *chronofix*: `chronofix` itself, with the settings of
  chronofix-analysis.

Both `epidisttree` fits share these settings.

- No right censoring (`obs_date = Inf`), as in `chronofix`. The [Ebola
  real-time
  article](https://epidisttree.epinowcast.org/articles/ebola-real-time.md)
  fits cuts of this line list in real time.
- Known pathways, so there is no missingness term. A recorded or missing
  date does not depend on the true dates when nothing is censored, so
  the probability that a date is missing leaves the model.
- The default maximum delay for each delay: onset to case report 21,
  onset to hospitalisation 23, hospitalisation to outcome report 83, and
  onset to outcome report 221 days.
- The pathway formulas above, which share delays across pathways.
- Two chains in parallel.

Click to expand for code to fit chronofix

Code

``` r

# Earliest recorded date of each case.
first_recorded <- function(cases, cols = events) {
  return(reduce(select(cases, all_of(cols)), pmin, na.rm = TRUE))
}

fit_chronofix <- function(cases) {
  chains <- 2
  cf_data <- cases |>
    transmute(row_id, group = pathway, across(all_of(events), as.character)) |>
    chronofix::chronofix_prepare_data(id = "row_id")
  delay_map <- data.frame(
    from = rep(c("onset", "onset", "hospitalisation"), c(5, 2, 2)),
    to = c(
      rep("case_report", 4), "outcome_report", rep("hospitalisation", 2),
      rep("outcome_report", 2)
    ),
    group = c(
      "community-alive", "community-dead", hosp, "community-dead", hosp,
      hosp
    ),
    distribution = "gamma"
  )
  control <- chronofix::chronofix_mcmc_control(
    n_steps = 6000, burnin = 2000, thinning_factor = 8, date_buffer = 15,
    n_chains = chains, parallel = TRUE, n_workers = chains
  )
  hyper <- chronofix::chronofix_hyperparameters(
    gamma_shape_prior_shape = 1, gamma_shape_prior_rate = 0.1,
    gamma_mean_prior_shape = 2, gamma_mean_prior_scale = 10
  )
  set.seed(1)
  started <- Sys.time()
  fit <- chronofix::chronofix_mcmc(cf_data, delay_map, hyper,
    control = control
  )
  seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  # Keep only what the comparisons use, so the summary is small: all draws
  # of the parameters the article reports, each recorded date's probability
  # of being wrong and the imputed onsets of cases with no onset date.
  pars <- fit$pars[
    grepl("^delay[0-9]+_(mean|shape)$|^prob_error$", rownames(fit$pars)),
  ]
  # Draws of both chains, one after the other.
  ess <- as_tibble(t(pars)) |>
    select(starts_with("delay")) |>
    map_dbl(\(x) posterior::ess_bulk(matrix(x, ncol = chains)))
  p_error <- rowMeans(fit$augmented_data$error_indicators, dims = 2) |>
    as_tibble(rownames = "id") |>
    pivot_longer(-id, names_to = "event", values_to = "p_error_cf")
  # Draws of each imputed onset, as days since 1970-01-01.
  onset_draws <- fit$augmented_data$estimated_dates[, "onset", ] |>
    as_tibble(rownames = "row_id", .name_repair = "unique_quiet") |>
    pivot_longer(-row_id, names_to = ".draw", values_to = "onset") |>
    mutate(
      row_id = as.integer(row_id), .draw = match(.draw, unique(.draw)),
      onset = as.numeric(onset)
    ) |>
    semi_join(filter(cases, is.na(onset)), by = "row_id")
  out <- structure(
    list(
      pars = pars, ess = ess, delay_map = fit$delay_map,
      p_error = p_error, onset_draws = onset_draws
    ),
    class = "chronofix_summary", seconds = seconds
  )
  return(out)
}
```

Click to expand for code to fit epidisttree

Code

``` r

# The place of care, community or hospitalised, where a case's possible
# pathways agree on it.
place_of_care <- function(pathway) {
  places <- unique(sub("-.*", "", pathway))
  return(if (length(places) == 1) places else NA_character_)
}

fit_epidisttree <- function(cases, formula = formula_known, ...) {
  model_data <- as_epidist_tree_model(
    mutate(cases, place = map_chr(pathway, place_of_care)), delays,
    pathway = "pathway", obs_date = Inf, id = "row_id",
    ...
  )
  fit <- epidist(
    model_data,
    formula = formula, family = Gamma(link = "log"), prior = prior,
    backend = "cmdstanr", chains = 2, cores = 2, iter = 1000, seed = 1,
    refresh = 0, silent = 2
  )
  attr(fit, "data") <- model_data
  # Wall time of sampling, with the chains in parallel.
  attr(fit, "seconds") <- max(rowSums(rstan::get_elapsed_time(fit$fit)))
  return(fit)
}
```

Code

``` r

fits <- list(
  "epidisttree, defaults" = fit_epidisttree(cases),
  "epidisttree, chronofix settings" = fit_epidisttree(
    cases,
    primary = "uniform",
    date_min = min(first_recorded(cases), na.rm = TRUE) - 15
  ),
  chronofix = fit_chronofix(cases)
)
```

## 4 Delay estimates

This section compares the delay estimates of the three fits, then the
probability that a recorded date is wrong.

Click to expand for code to plot the delays

Code

``` r

p_delays <- draws |>
  pivot_longer(
    c(mean, sd),
    names_to = "summary", values_to = "value"
  ) |>
  mutate(summary = if_else(summary == "mean", "Mean", "Standard deviation")) |>
  ggplot(aes(x = value, y = label(pathway), colour = model)) +
  stat_pointinterval(position = position_dodge(width = 0.6)) +
  facet_wrap(vars(label(delay), summary), ncol = 2, scales = "free") +
  scale_y_discrete(limits = rev) +
  labs(x = "Delay (days)", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_delays
```

![Posterior median and 66% and 95% credible intervals of the mean and
standard deviation of each delay, by pathway and fit. Each panel has its
own axis.](figures/ebola-delay-plot-1.png)

Figure 4.1: Posterior median and 66% and 95% credible intervals of the
mean and standard deviation of each delay, by pathway and fit. Each
panel has its own axis.

All three fits give nearly the same delays (Figure
[4.1](#fig:delay-plot), Table [5.1](#tab:summary-table)). The exception
is the mean of the community-death delay from onset to outcome report,
which rests on 27 cases, 3 of them with a delay of 100 days or more. The
fits give those long delays different probabilities of being wrong
dates, so compare the medians for this delay. The line list is
retrospective, so every event has happened and right censoring does not
apply. The fits differ mainly in where they impute missing onsets
(Figure [5.2](#fig:onset-plot)). `chronofix` also estimates a lower
probability that a recorded date is wrong (Table
[5.1](#tab:summary-table)).

## 5 Flagged errors and imputed onsets

This section compares which recorded dates each fit flags as wrong, then
the onsets each fit imputes for cases with no onset date.

Click to expand for code to plot the flagged dates

Code

``` r

cf_error <- fits$chronofix$p_error
flags <- map(fits[1:2], \(f) {
  out <- epidisttree_date_draws(f, attr(f, "data"), ndraws = 200) |>
    filter(!is.na(recorded)) |>
    group_by(id, event) |>
    summarise(p_error = mean(error), .groups = "drop") |>
    mutate(id = as.character(id)) |>
    inner_join(cf_error, by = c("id", "event")) |>
    select(event, p_error, p_error_cf)
  return(out)
}) |>
  bind_rows(.id = "model")
p_flags <- ggplot(flags, aes(x = p_error_cf, y = p_error, colour = model)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.4) +
  facet_wrap(~ label(event), nrow = 1) +
  coord_equal() +
  labs(x = "P(error), chronofix", y = "P(error), epidisttree", colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_flags
```

![Probability that each recorded date is wrong in each epidisttree fit
against chronofix, by event. The dashed line marks equal
probabilities.](figures/ebola-flags-plot-1.png)

Figure 5.1: Probability that each recorded date is wrong in each
epidisttree fit against chronofix, by event. The dashed line marks equal
probabilities.

Figure [5.1](#fig:flags-plot) plots each recorded date’s probability of
being wrong in each `epidisttree` fit against `chronofix`. At a
probability of at least 0.5, `epidisttree` defaults flags 31,
`epidisttree` with the settings of `chronofix` 30 and `chronofix` 17 of
the 1643 recorded dates. At that threshold both `epidisttree` fits agree
with `chronofix` on at least 99% of recorded dates.

Click to expand for code to plot the imputed onsets

Code

``` r

no_onset <- cases |>
  mutate(first = first_recorded(cases, events[-1])) |>
  filter(is.na(onset)) |>
  select(row_id, first)
# Draws of each imputed onset, as days since 1970-01-01.
cf_draws <- semi_join(fits$chronofix$onset_draws, no_onset, by = "row_id")
onset_draws <- c(
  list(chronofix = cf_draws),
  map(fits[1:2], \(f) {
    out <- epidisttree_date_draws(f, attr(f, "data"), ndraws = 200) |>
      filter(event == "onset", is.na(recorded)) |>
      transmute(row_id = as.integer(id), .draw, onset = as.numeric(date))
    return(out)
  })
)
imputed <- onset_draws |>
  map(\(d) summarise(d, onset = mean(onset), .by = row_id)) |>
  bind_rows(.id = "model") |>
  inner_join(no_onset, by = "row_id") |>
  mutate(
    onset = onset - as.numeric(first), model = factor(model, names(fits))
  )
# Both panels share the x axis, the first recorded date of each case.
first_range <- range(first_recorded(cases), na.rm = TRUE)
p_gap <- ggplot(imputed, aes(x = first, y = -onset, colour = model)) +
  geom_point() +
  coord_cartesian(xlim = first_range) +
  labs(
    x = NULL, y = "Days from imputed onset\nto first recorded date",
    colour = NULL
  ) +
  scale_colour_epidist() +
  theme_epidist() +
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank()
  )
# The epidemic curve of the sample, in weekly counts.
p_curve <- tibble(first = first_recorded(cases)) |>
  filter(!is.na(first)) |>
  ggplot(aes(x = first)) +
  geom_histogram(binwidth = 7, boundary = 0) +
  coord_cartesian(xlim = first_range) +
  labs(x = "First recorded date", y = "Cases per week") +
  theme_epidist()
p_onset <- p_gap / p_curve + plot_layout(heights = c(2, 1))
```

Code

``` r

p_onset
```

![Top: days from the imputed onset to the first recorded date for each
case with no onset date, against that first date. Each point is the
posterior mean over draws. Bottom: weekly counts of cases in the sample
by first recorded date, on the same
axis.](figures/ebola-onset-plot-1.png)

Figure 5.2: Top: days from the imputed onset to the first recorded date
for each case with no onset date, against that first date. Each point is
the posterior mean over draws. Bottom: weekly counts of cases in the
sample by first recorded date, on the same axis.

The fits impute onsets differently over the epidemic (Figure
[5.2](#fig:onset-plot)). The default curve follows the rise and fall of
cases in the lower panel, so it moves onsets most where incidence
changes fast, while the flat prior of the other two fits treats every
day alike. The [growth-rate
article](https://epidisttree.epinowcast.org/articles/growth-rates.md)
shows on simulated data how a flat prior, as in `chronofix`, biases
imputed onsets while incidence grows or falls. For the limits of the
root curve, see the [model
vignette](https://epidisttree.epinowcast.org/articles/model.html#root-limitations).

Table [5.1](#tab:summary-table) brings the main measures of the three
fits together.

| Measure | epidisttree, defaults | epidisttree, chronofix settings | chronofix |
|:---|:---|:---|:---|
| Community-death mean onset to outcome report (days) | 19 (90% interval 9.4 to 35) | 20 (90% interval 10 to 36) | 15 (90% interval 9.4 to 29) |
| P(recorded date is wrong) | 0.021 (90% interval 0.016 to 0.029) | 0.021 (90% interval 0.015 to 0.027) | 0.014 (90% interval 0.0087 to 0.02) |
| Days from imputed onset to first recorded date | 3.6 (90% interval 2.1 to 6.7) | 3.9 (90% interval 2.2 to 7.8) | 3.2 (90% interval 1.6 to 5.9) |
| ESS per second relative to chronofix, 500 known-pathway cases | 20 | 31 | 1 |

Table 5.1: Posterior median and 90% interval of each measure by fit, and
ESS per second relative to chronofix. {.table}

## 6 Speed

This section compares how fast each fit samples, and how that changes
with the size of the line list. We fit all three to 250, 500, 1000,
2000, and 5000 of the 7439 cases whose pathway is known, so the
comparison is like for like. We also fit both `epidisttree` fits to all
13202 cases, open rows included (Figure [6.1](#fig:scaling-plot)). We do
not fit `chronofix` to the full line list, as it needs a known pathway
and would take hours.

Click to expand for code to fit each size

Code

``` r

# chronofix needs a known pathway, so all three fits use known-pathway cases.
scaling <- map(sizes, \(n) {
  sampled <- sample_cases(n, known(ebola))
  fits <- list(
    "epidisttree, defaults" = fit_epidisttree(sampled),
    "epidisttree, chronofix settings" = fit_epidisttree(
      sampled,
      primary = "uniform",
      date_min = min(first_recorded(sampled), na.rm = TRUE) - 15
    ),
    chronofix = fit_chronofix(sampled)
  )
  return(list(n = nrow(sampled), fits = fits))
})
# The full line list, open rows included, with epidisttree only.
full <- list(
  n = nrow(ebola),
  fits = list(
    "epidisttree, defaults" = fit_epidisttree(ebola, formula_open),
    "epidisttree, chronofix settings" = fit_epidisttree(
      ebola, formula_open,
      primary = "uniform",
      date_min = min(first_recorded(ebola), na.rm = TRUE) - 15
    )
  )
)
scaling <- c(scaling, list(full))
```

Click to expand for code to measure speed and plot it

Code

``` r

ess_per_second <- function(fit) {
  if (inherits(fit, "chronofix_summary")) {
    ess <- fit$ess
  } else {
    ess <- fit |>
      as_draws_df() |>
      subset_draws("^b_(mu|shape)", regex = TRUE) |>
      summarise_draws("ess_bulk") |>
      pull(ess_bulk)
  }
  return(min(ess) / attr(fit, "seconds"))
}
speed <- scaling |>
  map(\(s) {
    return(tibble(
      model = names(s$fits), n = s$n,
      seconds = map_dbl(s$fits, attr, "seconds"),
      ess_per_s = map_dbl(s$fits, ess_per_second)
    ))
  }) |>
  bind_rows()
speed_long <- speed |>
  pivot_longer(
    c(seconds, ess_per_s),
    names_to = "what", values_to = "value"
  ) |>
  mutate(
    what = if_else(
      what == "seconds", "Run time (seconds)", "Minimum bulk ESS per second"
    ),
    model = factor(model, names(fits))
  )
p_speed <- ggplot(speed_long, aes(x = n, y = value, colour = model)) +
  geom_vline(xintercept = nrow(ebola), linetype = "dashed", colour = "grey50") +
  geom_line() +
  geom_point() +
  scale_x_log10() +
  scale_y_log10() +
  facet_wrap(~what, scales = "free_y") +
  labs(x = "Cases in the line list", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_speed
```

![Run time and smallest bulk ESS per second of the delay parameters of
each fit, by the number of cases. The sizes up to the dashed line are
cases whose pathway is known. The dashed line marks the full line list,
open rows included, which only the epidisttree fits use, so chronofix
has no point there. Both axes are on the log
scale.](figures/ebola-scaling-plot-1.png)

Figure 6.1: Run time and smallest bulk ESS per second of the delay
parameters of each fit, by the number of cases. The sizes up to the
dashed line are cases whose pathway is known. The dashed line marks the
full line list, open rows included, which only the epidisttree fits use,
so chronofix has no point there. Both axes are on the log scale.

| Fit | ESS per second relative to chronofix | Run time growth, smallest to largest known-pathway line list | Full line list, seconds | Full line list, ESS per second |
|:---|:---|:---|:---|:---|
| epidisttree, defaults | 6 to 28 | 3.7x | 1549 | 0.65 |
| epidisttree, chronofix settings | 11 to 69 | 2.3x | 1009 | 1.04 |
| chronofix | 1 | 16x | Not fitted | Not fitted |

Table 6.1: Speed of each fit. The ESS per second ratio is the range over
the 5 known-pathway sizes. The run time growth is from 250 to 5000
cases. {.table}

Figure [6.1](#fig:scaling-plot) shows run time and ESS per second at
each size, and Table [6.1](#tab:speed-table) gives the comparison. Here
we measure speed as the smallest bulk effective sample size (ESS) of the
delay parameters, divided by the wall time of sampling with two chains
in parallel, warm-up included. `epidisttree` is faster than `chronofix`
at every size, and its run time grows more slowly with the number of
cases. Its ESS per second falls as the line list grows, and is lowest on
the full line list, where each case with an unknown pathway is fitted
once for each possible pathway.

## 7 Going further

- The [Ebola covariates
  article](https://epidisttree.epinowcast.org/articles/ebola-covariates.md)
  for onset to hospitalisation over time and by country on this line
  list.
- The `epidist` [Ebola
  vignette](https://epidist.epinowcast.org/articles/ebola.html) for more
  on covariates such as sex and location, and delays that change over
  time.
- [epidisttree and
  chronofix](https://epidisttree.epinowcast.org/articles/chronofix.md)
  for how the two models differ.
- The [Ebola real-time
  article](https://epidisttree.epinowcast.org/articles/ebola-real-time.md)
  for fits to cuts of this line list, with right censoring and
  truncation.
- The [growth-rate
  article](https://epidisttree.epinowcast.org/articles/growth-rates.md)
  for a flat prior on onset dates against the default curve.
- The [model
  vignette](https://epidisttree.epinowcast.org/articles/model.md) for
  the likelihood.
- The `epidist` [FAQ](https://epidist.epinowcast.org/articles/faq.html)
  and [approximate inference
  vignette](https://epidist.epinowcast.org/articles/approx-inference.html)
  for fitting questions and faster fits.

## 8 Acknowledgements

The data are from Garske et al. (2017), the WHO Ebola Response Team and
the ministries of health of Guinea, Liberia and Sierra Leone who
collected them. The data selection, model structure and `chronofix`
settings are those of
[chronofix-analysis](https://github.com/epic-ic/chronofix-analysis) (MIT
licence) and [chronofix](https://github.com/epic-ic/chronofix) by Ed
Knock and Rebecca Nash.

## 9 References

- Garske T, et al. (2017). Heterogeneities in the case fatality ratio in
  the West African Ebola outbreak 2013-2016. *Philosophical Transactions
  of the Royal Society B* 372: 20160308.
  [doi:10.1098/rstb.2016.0308](https://doi.org/10.1098/rstb.2016.0308).
