# Real-time delays in the West African Ebola line list

## 1 Introduction

This article is for users who want to see the right censoring and
truncation adjustment on a real line list (see the [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.md) for
the method and a simulated outbreak where the truth is known).

Each cut holds the cases whose case report is recorded by the date, with
the dates after it removed. We compare the same three fits as the
real-time article.

- **Real-time, adjusted**: that line list, with the correction.
- **Real-time, unadjusted**: that line list without it, so every
  unrecorded date is treated as missing.
- **Retrospective**: the final data of the same cases. It is the target
  for the delays after the case report.

### 1.1 What are we going to do in this article

1.  Cut the West African Ebola line list on three dates.
2.  Fit the three models at each cut and compare the delays.
3.  Compare the pathway, error and missingness probabilities.

### 1.2 What you will learn

- How the cut date changes the gap between the real-time and
  retrospective fits.
- Where the adjusted fit moves towards the retrospective fit.
- How the pathway, error and missingness probabilities change in real
  time.

### 1.3 What might I need to know before starting

- The [real-time
  article](https://epidisttree.epinowcast.org/articles/real-time.md),
  which explains the three fits.
- The [Ebola
  article](https://epidisttree.epinowcast.org/articles/ebola.md), whose
  line list, delays, formula and priors this article uses.
- The [cfrnow
  article](https://epidisttree.epinowcast.org/articles/cfrnow.md), for
  the case fatality ratio.
- CmdStan for the `cmdstanr` backend, installed as the
  [README](https://epidisttree.epinowcast.org/#installation) describes.

### 1.4 Packages used in this article

Code

``` r

library(epidisttree)
library(epidist)
library(brms)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)
library(tidybayes)
```

Click to expand for code to cut a line list and set up the three fits

Code

``` r

# The line list as it stood on a date: dates after it are removed.
cut_linelist <- function(data, cut, events) {
  out <- data |>
    mutate(across(all_of(events), \(x) if_else(x > cut, as.Date(NA), x)))
  return(out)
}
# The three fits of one cut: the cut line list with and without the
# adjustment, and the final data of the same people.
cut_data <- function(data, cut_cases, cut) {
  out <- list(
    "real-time, adjusted" = list(cases = cut_cases, obs_date = cut),
    "real-time, unadjusted" = list(cases = cut_cases, obs_date = Inf),
    retrospective = list(
      cases = semi_join(data, cut_cases, by = "id"), obs_date = Inf
    )
  )
  return(out)
}
fit_levels <- c(
  "retrospective", "real-time, unadjusted", "real-time, adjusted"
)
```

## 2 The Ebola line list

We cut the line list on three dates and compare the three fits at each.

### 2.1 Data

The line list, pathways, delays, formula and priors are those of the
[Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.html#data).
We keep cases whose earliest recorded date is before December 2014,
sample 1500 of them and cut the line list on 10 August, 7 September and
30 November 2014. Outcome reports still to come are most common in
August, while the outbreak is growing, and few remain by the end of
November. Each cut holds the cases whose case report is recorded by
then, and the fits set the case report as the entry event.

Click to expand for code to prepare the line list, delays, formula and
priors

Code

``` r

url <- file.path(
  "https://raw.githubusercontent.com/epic-ic/chronofix-analysis",
  "3c1317d859772a83b46045efc48c47d153bdb808", "src", "ebola_fit",
  "rstb20160308supp1.csv"
)
ebola_events <- c("onset", "case_report", "hospitalisation", "outcome_report")
ebola_pathways <- c(
  "community-alive", "community-dead", "hospitalised-alive",
  "hospitalised-dead"
)
# The pathways consistent with what is known of hospital admission (TRUE,
# FALSE or NA) and outcome ("alive", "dead" or NA).
possible_pathways <- function(hospitalised, outcome) {
  places <- if (is.na(hospitalised)) {
    c("community", "hospitalised")
  } else if (hospitalised) {
    "hospitalised"
  } else {
    "community"
  }
  outcomes <- if (is.na(outcome)) c("alive", "dead") else outcome
  out <- as.vector(outer(places, outcomes, paste, sep = "-"))
  return(intersect(ebola_pathways, out))
}
# Community survivors have no outcome report in the delays, so a row known
# to be on that pathway keeps no outcome report date.
drop_alive_report <- function(data) {
  community_alive <- map_lgl(
    data$pathway, \(p) identical(p, "community-alive")
  )
  data$outcome_report[community_alive] <- as.Date(NA)
  return(data)
}
# Whether a case was cared for in hospital or the community, where its
# possible pathways agree on it.
place_of_care <- function(pathway) {
  places <- unique(sub("-.*", "", pathway))
  return(if (length(places) == 1) places else NA_character_)
}
# Final status and hospital admission are used only where the line list
# would hold them: in the final data, and at a cut once the outcome is
# reported.
ebola <- read.csv(url) |>
  filter(EpiCaseDef == "confirmed", !retrospective) |>
  transmute(
    final_hospitalised = case_when(
      HospitalizedEver == "Yes" ~ TRUE,
      HospitalizedEver == "No" ~ FALSE
    ),
    final_outcome = case_when(
      FinalStatus == "Dead" ~ "dead",
      !is.na(FinalStatus) ~ "alive"
    ),
    onset = as.Date(DateOnset),
    case_report = as.Date(DateReport),
    hospitalisation = as.Date(DateHospitalCurrentAdmit),
    outcome_report = as.Date(DateOutcomeComp)
  ) |>
  mutate(first = pmin(!!!syms(ebola_events), na.rm = TRUE)) |>
  filter(!is.na(first), first < as.Date("2014-12-01"))
set.seed(20161208)
ebola_raw <- ebola |>
  slice_sample(n = 1500) |>
  mutate(id = row_number())
ebola <- ebola_raw |>
  mutate(
    outcome = final_outcome,
    pathway = map2(final_hospitalised, final_outcome, possible_pathways),
    place = map_chr(pathway, place_of_care)
  ) |>
  drop_alive_report()
# The line list on a cut: the cases reported by it. A case is closed once
# its outcome is reported, and its final status and admission are then
# known. An open case is known to be hospitalised only if its admission is
# recorded by the cut.
cut_ebola <- function(cut) {
  out <- ebola_raw |>
    filter(case_report <= cut) |>
    mutate(
      closed = !is.na(outcome_report) & outcome_report <= cut,
      hospitalised = case_when(
        !is.na(hospitalisation) & hospitalisation <= cut ~ TRUE,
        closed ~ final_hospitalised
      ),
      outcome = if_else(closed, final_outcome, NA_character_),
      pathway = map2(hospitalised, outcome, possible_pathways),
      place = map_chr(pathway, place_of_care)
    ) |>
    drop_alive_report() |>
    cut_linelist(cut, ebola_events)
  return(out)
}
ebola_cuts_dates <- as.Date(c("2014-08-10", "2014-09-07", "2014-11-30"))
ebola_cuts <- map(ebola_cuts_dates, \(cut) {
  return(cut_data(ebola, cut_ebola(cut), cut))
}) |>
  set_names(format(ebola_cuts_dates, "%B"))

hosp <- c("hospitalised-alive", "hospitalised-dead")
ebola_delays <- epidisttree_delays(
  from = c("onset", "onset", "hospitalisation", "onset"),
  to = c("case_report", "hospitalisation", "outcome_report", "outcome_report"),
  pathway = list(
    c("community-alive", "community-dead", hosp), hosp, hosp,
    "community-dead"
  ),
  name = c("report", "hosp", "outcome", "death")
)
ebola_formula <- bf(
  mu ~ 0 + pathway, shape ~ 0 + pathway,
  muhosp ~ 0 + outcome, shapehosp ~ 0 + outcome,
  muoutcome ~ 0 + outcome, shapeoutcome ~ 0 + outcome,
  mudeath ~ 1, shapedeath ~ 1,
  perror ~ 1, pmissoutcomereport ~ 0 + place,
  ppathcommunitydead ~ 1, ppathhospitalisedalive ~ 1,
  ppathhospitaliseddead ~ 1
)
ebola_prior <- c(
  prior(normal(2, 1), class = "b"),
  prior(normal(1, 1), class = "b", dpar = "shape"),
  prior(normal(2, 1), class = "b", dpar = "muhosp"),
  prior(normal(1, 1), class = "b", dpar = "shapehosp"),
  prior(normal(2, 1), class = "b", dpar = "muoutcome"),
  prior(normal(1, 1), class = "b", dpar = "shapeoutcome"),
  prior(normal(0, 1), class = "b", dpar = "pmissoutcomereport")
)
```

![Weekly cases by report date in the sample of the Ebola line list. The
dashed lines are the three
cuts.](figures/ebola-real-time-ebola-epicurve-1.png)

Figure 2.1: Weekly cases by report date in the sample of the Ebola line
list. The dashed lines are the three cuts.

### 2.2 Fits

We fit the three models at each cut, which is nine fits. Each runs two
chains of 500 warmup and 500 sampling iterations.

Code

``` r

fit_ebola <- function(model_data) {
  return(epidist(
    model_data,
    formula = ebola_formula, family = Gamma(link = "log"),
    prior = ebola_prior, backend = "cmdstanr", chains = 2, cores = 2,
    warmup = 500, iter = 1000, seed = 101, refresh = 0, silent = 2
  ))
}
```

Code

``` r

ebola_fits <- expand_grid(cut = names(ebola_cuts), fit = fit_levels) |>
  mutate(fit_obj = map2(cut, fit, \(cut, fit) {
    x <- pluck(ebola_cuts, cut, fit)
    model_data <- as_epidist_tree_model(
      pluck(x, "cases"), ebola_delays,
      pathway = "pathway", obs_date = pluck(x, "obs_date"),
      entry = "case_report",
      id = "id"
    )
    return(fit_ebola(model_data))
  }))
```

### 2.3 Estimates

We take the mean of each delay for hospitalised survivors, and of onset
to outcome report for community deaths.

Click to expand for code to extract and plot the mean delays

Code

``` r

ebola_means <- function(fit) {
  # The strata hold every combination of the covariates, so keep the rows
  # whose outcome and place are those of their pathway.
  rows <- epidist_strata(fit) |>
    filter(
      pathway %in% c("hospitalised-alive", "community-dead"),
      outcome == sub(".*-", "", pathway),
      place == sub("-.*", "", pathway)
    ) |>
    distinct(pathway, .keep_all = TRUE)
  out <- epidisttree_delay_summary_draws(fit, newdata = rows, ndraws = 500) |>
    filter(
      pathway == if_else(
        delay == "onset to outcome_report", "community-dead",
        "hospitalised-alive"
      )
    ) |>
    select(.draw, delay, mean)
  return(out)
}
ebola_draws <- ebola_fits |>
  mutate(draws = map(fit_obj, ebola_means)) |>
  select(-fit_obj) |>
  unnest(draws) |>
  mutate(
    delay = sub("_", " ", delay, fixed = TRUE),
    cut = factor(cut, names(ebola_cuts)),
    fit = factor(fit, fit_levels)
  )
p_ebola <- ggplot(ebola_draws, aes(x = cut, y = mean, colour = fit)) +
  stat_pointinterval(
    position = position_dodge(width = 0.5), .width = c(0.66, 0.95)
  ) +
  facet_wrap(vars(delay), scales = "free_y") +
  scale_colour_epidist() +
  labs(x = "Cut", y = "Mean delay (days)", colour = NULL) +
  theme_epidist()
```

![Posterior median and 66% and 95% credible intervals of the mean of
each delay in the Ebola line list, for the retrospective, real-time
unadjusted and real-time adjusted fits at each cut. Delays are for
hospitalised survivors, except onset to outcome report, which is for
community deaths.](figures/ebola-real-time-ebola-estimates-1.png)

Figure 2.2: Posterior median and 66% and 95% credible intervals of the
mean of each delay in the Ebola line list, for the retrospective,
real-time unadjusted and real-time adjusted fits at each cut. Delays are
for hospitalised survivors, except onset to outcome report, which is for
community deaths.

The real-time unadjusted fit is furthest from the retrospective fit for
onset to outcome report in September (Figure
[2.2](#fig:ebola-estimates)). There the real-time adjusted fit is no
nearer the retrospective fit. At the November cut the adjusted fit is
close to the retrospective fit for both delays to the outcome report,
and the unadjusted fit is not. Each `max_delay` takes its default.

### 2.4 Other estimates

The fits also estimate the probability of each pathway, that a date is
wrong and that an outcome report is missing. We show the probabilities
of being hospitalised and of dying, the [case fatality
ratio](https://epidisttree.epinowcast.org/articles/cfrnow.md), the error
probability and the missingness of outcome reports for hospitalised
cases.

Click to expand for code to extract and plot the other estimates

Code

``` r

ebola_other <- function(fit) {
  paths <- epidisttree_pathway_draws(fit, ndraws = 500) |>
    distinct(.draw, pathway, prob) |>
    summarise(
      `Probability hospitalised` = sum(
        prob[startsWith(pathway, "hospitalised")]
      ),
      `Probability of dying` = sum(prob[endsWith(pathway, "dead")]),
      .by = .draw
    )
  probs <- epidisttree_prob_draws(fit, ndraws = 500)
  error <- probs |>
    filter(event == "onset") |>
    distinct(.draw, perror) |>
    transmute(.draw, `Probability a date is wrong` = perror)
  missing <- probs |>
    filter(event == "outcome_report", place == "hospitalised") |>
    distinct(.draw, pmiss) |>
    transmute(.draw, `Probability an outcome report is missing` = pmiss)
  out <- paths |>
    left_join(error, by = ".draw") |>
    left_join(missing, by = ".draw") |>
    pivot_longer(-.draw, names_to = "quantity", values_to = "value")
  return(out)
}
ebola_other_draws <- ebola_fits |>
  mutate(draws = map(fit_obj, ebola_other)) |>
  select(-fit_obj) |>
  unnest(draws) |>
  mutate(
    cut = factor(cut, names(ebola_cuts)),
    fit = factor(fit, fit_levels)
  )
p_ebola_other <- ggplot(
  ebola_other_draws, aes(x = cut, y = value, colour = fit)
) +
  stat_pointinterval(
    position = position_dodge(width = 0.5), .width = c(0.66, 0.95)
  ) +
  facet_wrap(
    vars(quantity), scales = "free_y", labeller = label_wrap_gen(30)
  ) +
  scale_colour_epidist() +
  labs(x = "Cut", y = "Probability", colour = NULL) +
  theme_epidist()
```

![Posterior median and 66% and 95% credible intervals of the pathway,
error and missingness probabilities in the Ebola line list, for the
retrospective, real-time unadjusted and real-time adjusted fits at each
cut.](figures/ebola-real-time-ebola-other-1.png)

Figure 2.3: Posterior median and 66% and 95% credible intervals of the
pathway, error and missingness probabilities in the Ebola line list, for
the retrospective, real-time unadjusted and real-time adjusted fits at
each cut.

At a cut a case’s pathway is known only once its outcome is reported, or
it is hospitalised if its admission is recorded. The fits average over
the pathways still possible for each case, and the retrospective fit
uses each case’s final pathway where the final data hold it. Gaps
between the real-time and retrospective fits show what the cut hides
about each probability (Figure [2.3](#fig:ebola-other)). In August and
September the real-time fits put the probability of being hospitalised
far above the retrospective fit and the probability that an outcome
report is missing far below it, with or without the adjustment. A
community survivor has no outcome report and no admission date. At a cut
it looks like a hospitalised case whose admission or outcome report has
not come in yet. The fits cannot separate the two, so the probabilities
of the community pathways are not recovered in real time.

## 3 Limits

- We use one sample of 1500 Ebola cases and three cuts.
- The delays do not change over time (for delays that do, see the [Ebola
  covariates
  article](https://epidisttree.epinowcast.org/articles/ebola-covariates.md)).
- The retrospective fit is itself a model fit, so it shares the model’s
  assumptions about delays and errors.
