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
- **Real-time, unadjusted**: each delay fitted on its own with
  `epidist`, to the people with both of its dates recorded by the cut,
  with no correction. It leaves out everything unrecorded and drops
  negative delays, so it has no pathway, missing date or wrong date
  probabilities. It corrects neither for the cut nor for wrong dates,
  and the two can push the mean in opposite directions (see the [joint
  delays
  article](https://epidisttree.epinowcast.org/articles/joint-delays.md)
  for wrong dates on their own).
- **Retrospective**: the people in the cut, with everything recorded
  about them by the end of the outbreak. It is the target for the delays
  after the case report.

### 1.1 What are we going to do in this article

1.  Cut the West African Ebola line list on three dates.
2.  Fit the three models at each cut and compare the delays.
3.  Compare the pathway, error and missingness probabilities of the
    adjusted and retrospective fits.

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
# The pairs of dates of a delay with both recorded, as `epidist` takes them.
# A negative delay is impossible, so it is dropped. An extraction date long
# after the last date leaves the pairs uncorrected.
recorded_pairs <- function(cases, from, to) {
  out <- cases |>
    transmute(pdate = .data[[from]], sdate = .data[[to]]) |>
    filter(!is.na(pdate), !is.na(sdate), sdate >= pdate) |>
    mutate(obs_date = max(sdate) + 365) |>
    as_epidist_linelist_data(
      pdate_lwr = "pdate", sdate_lwr = "sdate", obs_date = "obs_date"
    ) |>
    as_epidist_marginal_model()
  return(out)
}
# How many people have both dates of a delay recorded, in order.
count_pairs <- function(cases, from, to) {
  return(sum(cases[[to]] >= cases[[from]], na.rm = TRUE))
}
# The data of the three fits of one cut: the cut line list for both
# real-time fits, and the final data of the same people.
cut_data <- function(data, cut_cases, cut) {
  out <- list(
    "real-time, adjusted" = list(cases = cut_cases, obs_date = cut),
    "real-time, unadjusted" = list(cases = cut_cases),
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

Some people never get an outcome, even in the final data: 30 of 211 in
August, 87 of 442 in September and 408 of 1267 in November. The
retrospective fit averages over the pathways still possible for them.

Click to expand for code to plot the weekly cases

Code

``` r

p_ebola_curve <- ebola_raw |>
  filter(!is.na(case_report)) |>
  ggplot(aes(x = case_report)) +
  geom_histogram(binwidth = 7, fill = "grey60") +
  geom_vline(xintercept = ebola_cuts_dates, linetype = "dashed") +
  labs(x = "Report date", y = "Cases per week") +
  theme_epidist()
```

![Weekly cases by report date in the sample of the Ebola line list. The
dashed lines are the three
cuts.](figures/ebola-real-time-ebola-epicurve-1.png)

Figure 2.1: Weekly cases by report date in the sample of the Ebola line
list. The dashed lines are the three cuts.

Weekly case reports rise up to the September cut and stay high until the
November one (Figure [2.1](#fig:ebola-epicurve)).

### 2.2 Fits

We fit the three models at each cut, each with four chains of 1000
warmup and 2000 sampling iterations.

The adjusted fit does not work at the November cut, as the data there
fit more than one explanation of the missing outcome reports of
community cases about equally well. Its chains disagree about how likely
each explanation is, so its interval for the case fatality ratio of
community cases should not be relied on (see [what would separate
them](#ebola-other)).

Code

``` r

fit_ebola <- function(model_data, formula = ebola_formula,
                      prior = ebola_prior) {
  return(epidist(
    model_data,
    formula = formula, family = Gamma(link = "log"),
    prior = prior, backend = "cmdstanr", chains = 4, cores = 4,
    warmup = 1000, iter = 3000, seed = 101, refresh = 0, silent = 2
  ))
}
```

The unadjusted fit takes the same delays as the figures below. Survivors
and deaths are known at a cut only once their outcome is reported, so
these pairs come from people with a recorded outcome.

Code

``` r

ebola_shown <- tibble(
  from = c("onset", "onset", "hospitalisation", "onset"),
  to = c("case_report", "hospitalisation", "outcome_report", "outcome_report"),
  pathway = c(rep("hospitalised-alive", 3), "community-dead")
) |>
  mutate(delay = paste(from, "to", to))
unadjusted_prior <- c(
  prior(normal(2, 1), class = "Intercept"),
  prior(normal(1, 1), class = "Intercept", dpar = "shape")
)
fit_unadjusted <- function(cases) {
  out <- ebola_shown |>
    mutate(fit_obj = pmap(list(from, to, pathway), \(from, to, path) {
      recorded <- cases |>
        filter(map_lgl(pathway, identical, path)) |>
        recorded_pairs(from, to)
      return(fit_ebola(recorded, formula = mu ~ 1, prior = unadjusted_prior))
    }))
  return(out)
}
```

Code

``` r

fit_cut <- function(cut, fit) {
  x <- pluck(ebola_cuts, cut, fit)
  if (fit == "real-time, unadjusted") {
    return(fit_unadjusted(pluck(x, "cases")))
  }
  model_data <- as_epidist_tree_model(
    pluck(x, "cases"), ebola_delays,
    pathway = "pathway", obs_date = pluck(x, "obs_date"),
    entry = "case_report",
    id = "id"
  )
  return(fit_ebola(model_data))
}
```

We keep draws of the mean delays from every fit, and draws of the
probabilities from the adjusted and retrospective fits.

Click to expand for code to take the draws of a fit

Code

``` r

ebola_means <- function(fit) {
  # The unadjusted fit is a table with one `epidist` fit per delay.
  if (is.data.frame(fit)) {
    out <- fit |>
      transmute(delay, draws = map(fit_obj, \(f) {
        out <- delay_summary_draws(f, ndraws = 500) |>
          ungroup() |>
          distinct(.draw, mean)
        return(out)
      })) |>
      unnest(draws)
    return(out)
  }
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
ebola_other <- function(fit) {
  paths <- epidisttree_pathway_draws(fit, ndraws = 500) |>
    distinct(.draw, pathway, prob) |>
    separate_wider_delim(pathway, "-", names = c("place", "outcome")) |>
    mutate(cfr = prob / sum(prob), .by = c(.draw, place)) |>
    filter(outcome == "dead") |>
    transmute(.draw, quantity = paste("CFR,", place), value = cfr)
  hospitalised <- epidisttree_pathway_draws(fit, ndraws = 500) |>
    distinct(.draw, pathway, prob) |>
    filter(startsWith(as.character(pathway), "hospitalised")) |>
    summarise(value = sum(prob), .by = .draw) |>
    mutate(quantity = "Hospitalised")
  probs <- epidisttree_prob_draws(fit, ndraws = 500)
  error <- probs |>
    filter(event == "onset") |>
    distinct(.draw, perror) |>
    transmute(.draw, quantity = "Date is wrong", value = perror)
  missing <- probs |>
    filter(event == "outcome_report", !is.na(place)) |>
    distinct(.draw, place, pmiss) |>
    transmute(
      .draw, quantity = paste("Outcome report missing,", place), value = pmiss
    )
  return(bind_rows(paths, hospitalised, error, missing))
}
ebola_fit_draws <- function(fit) {
  out <- list(means = ebola_means(fit))
  if (!is.data.frame(fit)) {
    out$other <- ebola_other(fit)
  }
  return(out)
}
# One fit of one cut, as its draws.
fit_cut_draws <- function(cut, fit) {
  return(ebola_fit_draws(fit_cut(cut, fit)))
}
```

The nine fits take too long to run in this article, so it reads their
saved draws.

Click to expand for code to read the fits

Code

``` r

fit_stored <- stored_edt_fits(
  edt_fits$fn, edt_fits$dir, "ebola-real-time.Rmd.orig"
)
ebola_fits <- fit_grid |>
  mutate(draws = map2(cut, fit, \(cut, fit) {
    return(fit_stored(cut = cut, fit = fit))
  }))
```

### 2.3 Estimates

We take the mean of each delay for hospitalised survivors, and of onset
to outcome report for community deaths.

Click to expand for code to plot the mean delays

Code

``` r

ebola_draws <- ebola_fits |>
  mutate(draws = map(draws, "means")) |>
  unnest(draws) |>
  mutate(
    delay = sub("_", " ", delay, fixed = TRUE),
    cut = factor(cut, names(ebola_cuts)),
    fit = factor(fit, fit_levels)
  )
ebola_pairs <- fit_grid |>
  expand_grid(ebola_shown) |>
  mutate(
    pairs = pmap_int(
      list(cut, fit, from, to, pathway), \(cut, fit, from, to, path) {
        out <- pluck(ebola_cuts, cut, fit, "cases") |>
          filter(map_lgl(pathway, identical, path)) |>
          count_pairs(from, to)
        return(out)
      }
    ),
    # The adjusted fit also uses people without both dates.
    pairs = if_else(fit == "real-time, adjusted", "", as.character(pairs)),
    delay = sub("_", " ", delay, fixed = TRUE),
    cut = factor(cut, names(ebola_cuts)),
    fit = factor(fit, fit_levels)
  )
p_ebola <- ggplot(ebola_draws, aes(x = fit, y = mean, colour = fit)) +
  stat_pointinterval(.width = c(0.66, 0.95)) +
  geom_text(
    data = ebola_pairs, aes(y = -Inf, label = pairs),
    vjust = -0.5, size = 2.8, show.legend = FALSE
  ) +
  facet_grid(
    delay ~ cut, scales = "free_y",
    labeller = labeller(delay = label_wrap_gen(18))
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.25, 0.05))) +
  scale_colour_epidist() +
  labs(x = NULL, y = "Mean delay (days)", colour = NULL) +
  theme_epidist() +
  theme(axis.text.x = element_blank(), legend.position = "bottom")
```

![Posterior median and 66% and 95% credible intervals of the mean of
each delay in the Ebola line list, for the retrospective, real-time
unadjusted and real-time adjusted fits. Each row is a delay, with its
own scale, and each column a cut. Delays are for hospitalised survivors,
except onset to outcome report, which is for community deaths. The
numbers at the foot of each panel count the pairs of recorded dates
behind the retrospective and unadjusted
estimates.](figures/ebola-real-time-ebola-estimates-1.png)

Figure 2.2: Posterior median and 66% and 95% credible intervals of the
mean of each delay in the Ebola line list, for the retrospective,
real-time unadjusted and real-time adjusted fits. Each row is a delay,
with its own scale, and each column a cut. Delays are for hospitalised
survivors, except onset to outcome report, which is for community
deaths. The numbers at the foot of each panel count the pairs of
recorded dates behind the retrospective and unadjusted estimates.

For hospitalisation to outcome report, the median of the real-time
adjusted fit is nearer the retrospective fit than that of the unadjusted
fit at every cut (Figure [2.2](#fig:ebola-estimates)). In August the
interval of the adjusted fit is much wider than those of the other two
fits. The unadjusted fit makes this delay shorter than the retrospective
fit does, and the gap closes as more outcomes are reported. For onset to
hospitalisation the adjusted fit is nearer in September and November,
and about as near as the unadjusted fit in August. The intervals of all
three fits overlap for every delay and cut, so this line list alone does
not show that the adjustment works. The [simulated
outbreak](https://epidisttree.epinowcast.org/articles/real-time.html#sim-estimates)
tests that against known delays.

For onset to outcome report of community deaths, the adjusted fit is
further from the retrospective fit than the unadjusted fit is in
September. This delay cannot be estimated from the September cut, as few
community deaths have both dates by then and the longest delays are
recorded later. In August and November the adjusted fit is nearer,
although August rests on very few community deaths.

People enter a cut only once their case report is in, so the
retrospective fit also misses people with long reporting delays and
cannot show which fit is right for onset to case report.

### 2.4 Pathway, wrong date and missing date probabilities

The fits also estimate the probability of each pathway, that a date is
wrong and that an outcome report is missing. We show the [case fatality
ratio](https://epidisttree.epinowcast.org/articles/cfrnow.md) (CFR) of
hospitalised and of community cases, the probability of being
hospitalised, the missingness of outcome reports by place of care and
the error probability.

Click to expand for code to plot the other estimates

Code

``` r

ebola_other_levels <- c(
  "CFR, hospitalised", "CFR, community", "Hospitalised",
  "Outcome report missing, hospitalised", "Outcome report missing, community",
  "Date is wrong"
)
ebola_other_fits <- c("retrospective", "real-time, adjusted")
ebola_other_draws <- ebola_fits |>
  filter(fit != "real-time, unadjusted") |>
  mutate(draws = map(draws, "other")) |>
  unnest(draws) |>
  mutate(
    cut = factor(cut, names(ebola_cuts)),
    fit = factor(fit, ebola_other_fits),
    quantity = factor(quantity, ebola_other_levels)
  )
# The share who died among the people of each cut whose place of care and
# outcome are both recorded in the final data.
ebola_counted <- map(ebola_cuts, \(x) {
  out <- ebola_raw |>
    semi_join(pluck(x, "retrospective", "cases"), by = "id") |>
    filter(!is.na(final_hospitalised), !is.na(final_outcome)) |>
    summarise(
      value = mean(final_outcome == "dead"), .by = final_hospitalised
    )
  return(out)
}) |>
  bind_rows(.id = "cut") |>
  mutate(
    cut = factor(cut, names(ebola_cuts)),
    quantity = factor(
      if_else(final_hospitalised, "CFR, hospitalised", "CFR, community"),
      ebola_other_levels
    )
  )
p_ebola_other <- ggplot(ebola_other_draws, aes(x = cut, y = value)) +
  stat_pointinterval(
    aes(colour = fit),
    position = position_dodge(width = 0.5), .width = c(0.66, 0.95)
  ) +
  geom_point(data = ebola_counted, shape = 4, size = 3) +
  facet_wrap(
    vars(quantity), scales = "free_y", labeller = label_wrap_gen(30)
  ) +
  scale_colour_epidist() +
  labs(x = "Cut", y = "Probability", colour = NULL) +
  theme_epidist()
```

![Posterior median and 66% and 95% credible intervals of the case
fatality ratio (CFR) by place of care, and of the pathway, missingness
and error probabilities, for the retrospective fit and the real-time
adjusted fit at each cut. The crosses are the share who died among
people whose place of care and outcome are recorded in the final
data.](figures/ebola-real-time-ebola-other-1.png)

Figure 2.3: Posterior median and 66% and 95% credible intervals of the
case fatality ratio (CFR) by place of care, and of the pathway,
missingness and error probabilities, for the retrospective fit and the
real-time adjusted fit at each cut. The crosses are the share who died
among people whose place of care and outcome are recorded in the final
data.

At a cut a case’s pathway is known only once its outcome is reported, or
it is hospitalised if its admission is recorded. The fits average over
the pathways still possible for each case, and the retrospective fit
uses each case’s final pathway where the final data hold it. The
adjusted fit puts the probabilities of being hospitalised and of a wrong
date below the retrospective fit at every cut (Figure
[2.3](#fig:ebola-other)). At a cut, a person outside hospital with no
outcome could have survived or died unreported, and the data cannot tell
these apart. So the CFR of community cases cannot be estimated from
these data at a cut, and the adjusted fit’s estimate of it should not be
used. In September the interval for this CFR is much narrower than in
November, but that comes from the prior on missing outcome reports, not
from the data. The retrospective estimate is not the truth either, as it
rests on the model for people whose place of care or outcome was never
recorded. The crosses leave those people out, and they may differ from
the people with both recorded.

The adjusted fit puts the missingness of outcome reports of hospitalised
cases above the retrospective fit in August and below it in September
and November. In September these missing reports became more common
shortly before the cut, and as those cases still look pending the
adjusted fit gives too low a probability.

If you know by the cut who has died and who has survived, you can give
the model this without a date, by limiting each person to the pathways
that match. For example, a death with an unknown place of care gets
`pathway = list(c("community-dead", "hospitalised-dead"))`. Give it both
the deaths and the survivals, as the deaths alone can make the CFR too
high.
