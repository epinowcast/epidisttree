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

1.  Load 500 cases from the line list, keeping those with an unknown
    outcome or hospitalisation.
2.  Fit `epidisttree` with its defaults.
3.  Fit `epidisttree` with the settings of `chronofix`.
4.  Fit `chronofix` with the settings of chronofix-analysis to the cases
    whose pathway is known.
5.  Compare delays, pathway probabilities, flagged dates and imputed
    onsets.
6.  Fit all three to line lists of 250 to 5000 cases whose pathway is
    known, and both `epidisttree` fits to the full line list, to compare
    speed.

### 1.2 What you will learn

- The fits agree on most delays, for example a mean onset to outcome
  report in community deaths of 13 (90% interval 9.5 to 19) days with
  `epidisttree` defaults.
- `epidisttree` defaults and `epidisttree` with the settings of
  `chronofix` differ in the prior on the onset date, a curve over
  calendar time against the flat prior of `chronofix`, and in the range
  of wrong dates. Comparing them shows the effect of these settings,
  which is on where missing onsets are imputed rather than on the
  delays.
- The root prior changes where onsets are imputed over the epidemic,
  most for cases recorded when incidence changes fast (Figure
  [6.2](#fig:onset-plot)). With `epidisttree` defaults they fall 8.2
  (90% interval 4.3 to 14) days before the first recorded date, a little
  earlier than with the other two fits. The [growth-rate
  article](https://epidisttree.epinowcast.org/articles/growth-rates.md)
  shows that the root prior matters when incidence grows or falls
  quickly.
- `epidisttree` keeps the cases of the sample with an unknown outcome or
  hospitalisation, and estimates how likely each pathway is (Figure
  [5.1](#fig:pathway-plot)). With them, hospitalised cases have
  probability 0.69 (90% interval 0.65 to 0.72), below their share among
  cases whose pathway is known.
- `epidisttree` is faster than `chronofix` at every size from 250 to
  5000 cases whose pathway is known, by 67 times the ESS per second at
  500 cases with the settings of `chronofix` (Table
  [7.1](#tab:speed-table)).

### 1.3 What might I need to know before starting

Read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md) and
[epidisttree and
chronofix](https://epidisttree.epinowcast.org/articles/chronofix.md).

### 1.4 Packages used in this article

We use `epidisttree`, `epidist`, `chronofix`
(`remotes::install_github("epic-ic/chronofix")`), CmdStan, `brms`,
`dplyr`, `tidyr`, `purrr`, `ggplot2`, `tidybayes` and `posterior`.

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

## 2 Data

The line list is the supplementary data of Garske et al. (2017),
compiled by the WHO Ebola Response Team. We download it from
chronofix-analysis and filter it as chronofix-analysis does. Each case
has up to four dates and follows one of four pathways: community or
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
    # An unknown hospitalisation or outcome stays NA.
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

# The cases whose pathway is known, with it as a character column.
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
cases <- sample_cases(500)
# Sizes of the line lists of known-pathway cases for the speed comparison.
sizes <- c(250, 500, 1000, 2000, 5000)
```

We use 499 of the 13202 cases, as fitting `chronofix` to all of them
takes hours. 218 of them have an unknown outcome or hospitalisation.
`epidisttree` keeps each of these as an *open row*, a case whose
possible pathways are those that agree with what is known. `chronofix`
needs a known pathway, so it is fitted to the 281 cases of the sample
whose pathway is known.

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
formula <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome, shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1, perror ~ 1,
  # Which events of an open row are missing depends on its pathway, so the
  # probability that a date is missing is modelled.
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

Both `epidisttree` fits use `obs_date = Inf`, which turns off right
censoring and right truncation, so an unrecorded date is missing. Which
events of an open row are missing depends on its pathway, so the fits
model the probability that a date is missing. It has a shared value,
with an offset for outcome reports by place of care, as outcome reports
are missing more often for community cases. The offset does not differ
by outcome. For an open case a missing death and a missing discharge
would explain the same data, and the fit could trade the probability of
each outcome against missingness. Hospital admissions take the shared
value, as only hospitalised cases have one, so an offset for them would
trade against the probability of being hospitalised. `chronofix` does
not model right censoring either. None of the models in this article are
set up for a real-time outbreak. For `epidisttree` set up for real-time
use, see the [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.html).
Both `epidisttree` fits use the default `max_delay` of each delay, which
comes from its recorded delays: onset to case report 27, onset to
hospitalisation 25, hospitalisation to outcome report 51, and onset to
outcome report 81 days. The limit for onset to outcome report covers
every recorded community-death delay, the longest of which is 47 days.
Both also use the pathway formulas above in place of the separate delays
per pathway of chronofix-analysis. An open row’s likelihood mixes over
its possible pathways, each weighted by its probability, which the fit
estimates. Its outcome, which the formulas use, then depends on the
pathway, so the fit gives each open row a row for each possible pathway
and runs without threading. Each runs two chains in parallel.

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

fit_epidisttree <- function(cases, ...) {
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
  # chronofix needs a known pathway, so it takes those cases.
  chronofix = fit_chronofix(known(cases))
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

The fits differ most for onset to outcome report in community deaths
(Figure [4.1](#fig:delay-plot)). Its mean is 13 (90% interval 9.5 to 19)
days with `epidisttree` defaults, 13 (90% interval 9.4 to 19) with
`epidisttree` with the settings of `chronofix` and 13 (90% interval 9.1
to 19) with `chronofix` (Table [6.1](#tab:summary-table)). The 90%
intervals of all three overlap, so the line list does not separate these
estimates. The posterior median probability that a recorded date is
wrong is 0.02 (90% interval 0.014 to 0.027), 0.02 (90% interval 0.014 to
0.027) and 0.0071 (90% interval 0.003 to 0.014) in the same order.

## 5 Pathway probabilities

This section shows how likely each pathway is in the `epidisttree` fits,
which estimate the pathway of the cases with an unknown outcome or
hospitalisation.

Click to expand for code to plot the pathway probabilities

Code

``` r

# Probability of each pathway in each epidisttree fit.
path_draws <- map(fits[1:2], \(f) {
  out <- epidisttree_pathway_draws(f) |>
    distinct(.draw, pathway, prob)
  return(out)
}) |>
  bind_rows(.id = "model") |>
  mutate(model = factor(model, names(fits)))
# Share of each pathway among the cases whose pathway is known.
known_share <- known(cases) |>
  count(pathway) |>
  mutate(share = n / sum(n))
p_paths <- ggplot(path_draws, aes(x = prob, y = label(pathway))) +
  stat_pointinterval(
    aes(colour = model),
    position = position_dodge(width = 0.5)
  ) +
  geom_point(
    data = known_share, aes(x = share), shape = 4, size = 3
  ) +
  scale_y_discrete(limits = rev) +
  labs(x = "Probability", y = NULL, colour = NULL) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_paths
```

![Posterior median and 66% and 95% credible intervals of the probability
of each pathway in each epidisttree fit. Crosses mark the share of each
pathway among the cases whose pathway is
known.](figures/ebola-pathway-plot-1.png)

Figure 5.1: Posterior median and 66% and 95% credible intervals of the
probability of each pathway in each epidisttree fit. Crosses mark the
share of each pathway among the cases whose pathway is known.

Figure [5.1](#fig:pathway-plot) shows the probability of each pathway in
both `epidisttree` fits, against the share of each pathway among the
cases whose pathway is known. With `epidisttree` defaults, community
survivors have probability 0.044 (90% interval 0.024 to 0.074), against
a share of 0.014 among known cases. Hospitalised cases have probability
0.69 (90% interval 0.65 to 0.72) in total, against 0.85 among known
cases. The largest posterior correlation between a pathway probability
and a missingness term is 0.22.

## 6 Flagged errors and imputed onsets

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
    # chronofix fitted only the known-pathway cases.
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

Figure 6.1: Probability that each recorded date is wrong in each
epidisttree fit against chronofix, by event. The dashed line marks equal
probabilities.

Figure [6.1](#fig:flags-plot) plots each recorded date’s probability of
being wrong in each `epidisttree` fit against `chronofix`. At a
probability of at least 0.5, `epidisttree` defaults flags 18,
`epidisttree` with the settings of `chronofix` 18 and `chronofix` 4 of
the 938 recorded dates of cases whose pathway is known. At that
threshold both `epidisttree` fits agree with `chronofix` on at least 98%
of recorded dates.

Click to expand for code to plot the imputed onsets

Code

``` r

# The cases chronofix fitted, so the fits are compared on the same cases.
no_onset <- known(cases) |>
  mutate(first = first_recorded(known(cases), events[-1])) |>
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
p_onset <- ggplot(imputed, aes(x = first, y = -onset, colour = model)) +
  geom_point() +
  labs(
    x = "First recorded date", y = "Days from imputed onset",
    colour = NULL
  ) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_onset
```

![Days from the imputed onset to the first recorded date for each case
with no onset date whose pathway is known, against that first date. Each
point is the posterior mean over draws.](figures/ebola-onset-plot-1.png)

Figure 6.2: Days from the imputed onset to the first recorded date for
each case with no onset date whose pathway is known, against that first
date. Each point is the posterior mean over draws.

The fits impute onsets differently over the epidemic (Figure
[6.2](#fig:onset-plot)). The default curve follows the rise and fall of
cases, so it moves onsets for cases recorded when incidence changes
fast, while the flat prior of the other two fits treats every day alike.
On average the imputed onsets fall 7.3 to 8.2 days before the first
recorded date. The flat prior assumes onsets are as likely on every day,
while the root curve follows the rise and fall of the epidemic. The
[growth-rate
article](https://epidisttree.epinowcast.org/articles/growth-rates.md)
shows on simulated data how a flat prior, as in `chronofix`, biases
imputed onsets while incidence grows or falls. For the limits of the
root curve, see the [model
vignette](https://epidisttree.epinowcast.org/articles/model.html#root-limitations).

Table [6.1](#tab:summary-table) brings the main measures of the three
fits together.

| Measure | epidisttree, defaults | epidisttree, chronofix settings | chronofix |
|:---|:---|:---|:---|
| Community-death mean onset to outcome report (days) | 13 (90% interval 9.5 to 19) | 13 (90% interval 9.4 to 19) | 13 (90% interval 9.1 to 19) |
| P(recorded date is wrong) | 0.02 (90% interval 0.014 to 0.027) | 0.02 (90% interval 0.014 to 0.027) | 0.0071 (90% interval 0.003 to 0.014) |
| Days from imputed onset to first recorded date | 8.2 (90% interval 4.3 to 14) | 7.7 (90% interval 4 to 13) | 7.3 (90% interval 3.8 to 13) |
| ESS per second relative to chronofix, 500 known-pathway cases | 15 | 67 | 1 |

Table 6.1: Posterior median and 90% interval of each measure by fit, and
ESS per second relative to chronofix. {.table}

## 7 Speed

This section compares how fast each fit samples, and how that changes
with the size of the line list. We measure speed as the smallest bulk
effective sample size (ESS) of the delay parameters, divided by the wall
time of sampling with two chains in parallel, warm-up included. We fit
all three to 250, 500, 1000, 2000, and 5000 of the 7439 cases whose
pathway is known, so the comparison is like for like. We also fit both
`epidisttree` fits to all 13202 cases, open rows included (Figure
[7.1](#fig:scaling-plot)). We do not fit `chronofix` to the full line
list, as it needs a known pathway and would take hours.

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
    "epidisttree, defaults" = fit_epidisttree(ebola),
    "epidisttree, chronofix settings" = fit_epidisttree(
      ebola,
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

Figure 7.1: Run time and smallest bulk ESS per second of the delay
parameters of each fit, by the number of cases. The sizes up to the
dashed line are cases whose pathway is known. The dashed line marks the
full line list, open rows included, which only the epidisttree fits use,
so chronofix has no point there. Both axes are on the log scale.

Figure [7.1](#fig:scaling-plot) shows run time and ESS per second at
each size, and Table [7.1](#tab:speed-table) gives the comparison.
`epidisttree` is faster than `chronofix` at every size.

| Fit | ESS per second relative to chronofix | Run time growth, smallest to largest known-pathway line list | Full line list, seconds | Full line list, ESS per second |
|:---|:---|:---|:---|:---|
| epidisttree, defaults | 5 to 17 | 13.7x | 1873 | 0.71 |
| epidisttree, chronofix settings | 18 to 104 | 7.4x | 1045 | 0.91 |
| chronofix | 1 | 15x | Not fitted | Not fitted |

Table 7.1: Speed of each fit. The ESS per second ratio is the range over
the 5 known-pathway sizes. The run time growth is from 250 to 5000
cases. {.table}

The full line list costs more per case, as each of its 5763 open rows
has a row for every possible pathway: 28172 rows in the fit, of which
7043 hold a case. These fits also run without threading. `chronofix`
updates every case’s dates at each step, so its cost grows with the
number of cases. `epidisttree` sums over the dates of each unique
pattern of recorded dates and calendar position, and the number of these
also grows with the number of cases. Almost every case is its own row:
250, 498, 993, 1970, 4818, and 7043 rows for 250, 500, 1000, 2000, 5000,
and 13202 cases. In the full line list these rows share 0 patterns of
recorded dates, but a pattern and its first recorded date together are
nearly unique. The flat prior used with the settings of `chronofix`
factorises across calendar position, as does the exponential-growth
prior, so each row’s root sum is one lookup in a sum shared by its
pattern. The root curve of the defaults does not factorise, so each row
sums over its own window. So with the defaults each extra row adds a sum
over its window, and with the flat prior only a lookup. Summing out the
dates and the compiled No-U-Turn sampler of Stan both contribute to the
gain. A root curve with a larger `k` follows faster changes but is
slower to fit (see the [growth-rate
article](https://epidisttree.epinowcast.org/articles/growth-rates.md)).

## 8 Going further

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
- The [real-time
  article](https://epidisttree.epinowcast.org/articles/real-time.md) for
  fits to the data available at each date, with right censoring and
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

## 9 Acknowledgements

The data are from Garske et al. (2017), the WHO Ebola Response Team and
the ministries of health of Guinea, Liberia and Sierra Leone who
collected them. The data selection, model structure and `chronofix`
settings are those of
[chronofix-analysis](https://github.com/epic-ic/chronofix-analysis) (MIT
licence) and [chronofix](https://github.com/epic-ic/chronofix) by Ed
Knock and Rebecca Nash.

## 10 References

- Garske T, et al. (2017). Heterogeneities in the case fatality ratio in
  the West African Ebola outbreak 2013-2016. *Philosophical Transactions
  of the Royal Society B* 372: 20160308.
  [doi:10.1098/rstb.2016.0308](https://doi.org/10.1098/rstb.2016.0308).
