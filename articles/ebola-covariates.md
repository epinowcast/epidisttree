# Ebola: delays over time and by country

## 1 Introduction

This article is for users who want delays that change over time or with
covariates (for a first fit, see the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md)).

### 1.1 What are we going to do in this article

1.  Load 500 cases from the West African Ebola line list of the [Ebola
    article](https://epidisttree.epinowcast.org/articles/ebola.md).
2.  Give the log mean of onset to hospitalisation a smooth over time and
    a partially pooled effect for each country.
3.  Plot the mean delay by country and period.

### 1.2 What you will learn

- How to give a delay parameter a `brms` formula with a smooth and a
  random effect.
- How to plot the mean delay by country and period.
- How coarse covariates keep a fit fast.

### 1.3 What might I need to know before starting

Read the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.md) and
the [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.md), which
uses the same data and delays. The fit uses the `cmdstanr` backend, so
it needs CmdStan, as the
[README](https://epidisttree.epinowcast.org/#installation) describes.

### 1.4 Packages used in this article

Code

``` r

library(epidisttree)
library(epidist)
library(brms)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(tidybayes)
```

## 2 A sample of the West African Ebola line list

The line list is the supplementary data of Garske et al. (2017),
compiled by the WHO Ebola Response Team. We download it from
chronofix-analysis, filter it as chronofix-analysis does and sample 500
cases within pathway, as in the [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.md). Time is
the two-month period of each case’s earliest recorded date, usually the
onset.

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
  filter(
    EpiCaseDef == "confirmed", !is.na(FinalStatus), !retrospective,
    !is.na(HospitalizedEver)
  ) |>
  transmute(
    row_id,
    country = Country,
    outcome = if_else(FinalStatus == "Dead", "dead", "alive"),
    pathway = paste(
      if_else(HospitalizedEver == "Yes", "hospitalised", "community"),
      outcome,
      sep = "-"
    ),
    onset = as.Date(DateOnset),
    case_report = as.Date(DateReport),
    hospitalisation = as.Date(DateHospitalCurrentAdmit),
    outcome_report = as.Date(DateOutcomeComp)
  ) |>
  mutate(
    outcome_report = if_else(
      pathway == "community-alive", as.Date(NA), outcome_report
    )
  ) |>
  filter(if_any(all_of(events), \(x) !is.na(x)))

# A sample within pathway, so each pathway keeps its share of cases.
set.seed(20161208)
# Sample each pathway in turn, keeping the line list order.
cases <- ebola |>
  mutate(.row = row_number()) |>
  group_by(pathway) |>
  slice(sample.int(n(), round(500 * n() / nrow(ebola)))) |>
  ungroup() |>
  arrange(.row) |>
  select(-.row) |>
  # Two-month periods keep the number of delay strata small.
  mutate(
    recorded = reduce(pick(all_of(events)), pmin, na.rm = TRUE),
    period = as.numeric(recorded - min(recorded)) %/% 56,
    country = factor(country)
  )
```

## 3 Delays, formulas and priors

The delays are those of the [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.html#model).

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
```

Any delay parameter takes a `brms` formula. Here the log mean of onset
to hospitalisation has a smooth over period and a random effect for each
country, `(1 | country)`, as in the `epidist` [Ebola
vignette](https://epidist.epinowcast.org/articles/ebola.html). The
random effect partially pools the countries, so each is pulled towards
their shared mean (for many districts, some with few cases, see the
[partial pooling
article](https://epidisttree.epinowcast.org/articles/ebola-pooling.md)).
The other delays differ by pathway or outcome only, as in the Ebola
article.

Code

``` r

formula <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome + (1 | country) + s(period, k = 4),
  shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1, perror ~ 1
)
```

Each distinct value of a covariate adds a set of delay distributions to
compute, so coarse periods keep the fit fast.

Click to expand for code to set the priors

Code

``` r

# `0 + x` terms have flat priors by default.
prior <- c(
  prior(normal(2, 1), class = "b"),
  prior(normal(1, 1), class = "b", dpar = "shape"),
  prior(normal(2, 1), class = "b", dpar = "muhosp"),
  prior(normal(0, 1), class = "b", dpar = "muhosp", coef = "speriod_1"),
  prior(normal(1, 1), class = "b", dpar = "shapehosp"),
  prior(normal(2, 1), class = "b", dpar = "muoutcome"),
  prior(normal(1, 1), class = "b", dpar = "shapeoutcome"),
  prior(normal(0, 0.25), class = "sd", dpar = "muhosp", group = "country"),
  prior(normal(0, 1), class = "sds", dpar = "muhosp")
)
```

For a mean delay of 5 days, the prior on the country effects puts 90% of
countries between about 3.4 and 7.4 days. The prior on the smooth mostly
keeps its bends within a range such as 3 to 8 days. Three countries give
little information on the country standard deviation, so its prior has a
large effect.

## 4 Fitting the delays with a smooth and country effects

Code

``` r

model_data <- as_epidist_tree_model(
  cases, delays,
  pathway = "pathway", obs_date = Inf, id = "row_id"
)
fit <- epidist(
  model_data,
  formula = formula, family = Gamma(link = "log"), prior = prior,
  backend = "cmdstanr", chains = 2, cores = 2, seed = 1, refresh = 0,
  silent = 2
)
```

As in the Ebola article, we set `obs_date = Inf`, which turns off right
censoring and right truncation, so an unrecorded date is missing. This
fit is not set up for a real-time outbreak (see the [Ebola real-time
article](https://epidisttree.epinowcast.org/articles/ebola-real-time.md)).

Each delay uses the default `max_delay`, which comes from its recorded
delays: onset to case report 21, onset to hospitalisation 23,
hospitalisation to outcome report 83, and onset to outcome report 221
days.

## 5 Delays over time and by country

We ask for hospitalised survivors in each country and period.

Click to expand for code to plot the delays over time

Code

``` r

first_date <- min(pull(cases, recorded))
strata <- expand(cases, country, period = seq(0, max(period)))
newdata <- model_data |>
  filter(pathway == "hospitalised-alive") |>
  slice(1) |>
  select(-c(period, country)) |>
  cross_join(strata) |>
  relocate(all_of(names(model_data)))
draws <- fit |>
  epidisttree_delay_summary_draws(newdata = newdata, ndraws = 200) |>
  filter(delay == "onset to hospitalisation") |>
  mutate(date = first_date + 56 * period)
p_covariates <- ggplot(draws, aes(x = date, y = mean, colour = country)) +
  stat_pointinterval(
    position = position_dodge(width = 24), .width = c(0.66, 0.9)
  ) +
  scale_x_date(date_breaks = "4 months", date_labels = "%b %Y") +
  labs(
    x = "Start of two-month period of earliest recorded date",
    y = "Mean onset to hospitalisation (days)", colour = NULL
  ) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_covariates
```

![Posterior median and 66% and 90% credible intervals of the mean onset
to hospitalisation delay of hospitalised cases who survived, by country
and two-month period. The countries of a period are drawn side by
side.](figures/ebola-covariates-covariates-plot-1.png)

Figure 5.1: Posterior median and 66% and 90% credible intervals of the
mean onset to hospitalisation delay of hospitalised cases who survived,
by country and two-month period. The countries of a period are drawn
side by side.

[`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md)
gives draws of each delay at the rows of `newdata`.

The mean delay of hospitalised cases who survived is shortest in Sierra
Leone and similar in Guinea and Liberia, but the intervals of all three
overlap (Figure [5.1](#fig:covariates-plot)). The countries share one
trend over time, so their delays rise and fall together. The intervals
are narrowest in late 2014 and widen towards the first and last periods,
which hold few cases.

## 6 Related articles

- The `epidist` [Ebola
  vignette](https://epidist.epinowcast.org/articles/ebola.html) for more
  on covariates such as sex and location, and delays that change over
  time.
- The [Ebola
  article](https://epidisttree.epinowcast.org/articles/ebola.md) for the
  same line list fitted with `epidisttree` and `chronofix`.
- The [Ebola real-time
  article](https://epidisttree.epinowcast.org/articles/ebola-real-time.md)
  for fits to cuts of this line list, with right censoring and
  truncation.
- The [model
  vignette](https://epidisttree.epinowcast.org/articles/model.md) for
  the likelihood.

## 7 Acknowledgements

The data are from Garske et al. (2017), the WHO Ebola Response Team and
the ministries of health of Guinea, Liberia and Sierra Leone who
collected them. The data selection and model structure are those of
[chronofix-analysis](https://github.com/epic-ic/chronofix-analysis) (MIT
licence).

## 8 References

- Garske T, et al. (2017). Heterogeneities in the case fatality ratio in
  the West African Ebola outbreak 2013-2016. *Philosophical Transactions
  of the Royal Society B* 372: 20160308.
  [doi:10.1098/rstb.2016.0308](https://doi.org/10.1098/rstb.2016.0308).
