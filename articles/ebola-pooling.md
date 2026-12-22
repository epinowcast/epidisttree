# Partial pooling of Ebola delays by district in real time

## 1 Introduction

This article is for users who want delays that differ by place when some
places have few cases. A district with only a handful of cases cannot
pin down its own delays. The chronofix analysis found that groups with
fewer than about 20 individuals gave less precise delay estimates, and
that the coefficient of variation and the 95th quantile tended to be
underestimated. Partial pooling lets each district borrow strength from
the others, so that small districts are pulled towards the overall delay
and large districts keep their own.

We fit the real-time adjusted model of the [Ebola real-time
article](https://epidisttree.epinowcast.org/articles/ebola-real-time.md)
at three cuts of the West African Ebola line list. At each cut we fit
the same formula three ways.

- **No pooling**: each district has its own delays, with no link between
  districts.
- **Partial pooling**: district effects drawn from a shared normal
  distribution, as in the [epidist Ebola
  article](https://epidist.epinowcast.org/articles/ebola.html).
- **Complete pooling**: one set of delays for every district.

### 1.1 What are we going to do in this article

1.  Cut the line list on three dates and count the cases of each
    district.
2.  Fit the three pooling models at each cut.
3.  Compare the district delays, and see which districts move most under
    partial pooling.

### 1.2 What you will learn

- How to put a random effect on every delay of a pathway model with
  `(1 | district)`.
- How district estimates sharpen as reports arrive.
- That small districts move towards the overall delay and gain the most
  precision.

### 1.3 What might I need to know before starting

- The [real-time
  article](https://epidisttree.epinowcast.org/articles/real-time.md) and
  the [Ebola real-time
  article](https://epidisttree.epinowcast.org/articles/ebola-real-time.md),
  whose cuts and adjusted fit this article uses.
- The [Ebola
  article](https://epidisttree.epinowcast.org/articles/ebola.md), whose
  line list, delays and priors this article uses.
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

Click to expand for code to cut a line list

Code

``` r

# The line list as it stood on a date: dates after it are removed.
cut_linelist <- function(data, cut, events) {
  out <- data |>
    mutate(across(all_of(events), \(x) if_else(x > cut, as.Date(NA), x)))
  return(out)
}
pooling_levels <- c("no pooling", "partial pooling", "complete pooling")
```

## 2 The Ebola line list by district

The line list, pathways and delays are those of the [Ebola real-time
article](https://epidisttree.epinowcast.org/articles/ebola-real-time.html#ebola-model),
with each case’s district of residence added. We keep cases whose
earliest recorded date is before December 2014 and sample 1500 of them.
We cut the line list on 10 August, 7 September and 30 November 2014, and
each cut holds the cases whose case report is recorded by then.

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
    outcome_report = as.Date(DateOutcomeComp),
    district = tools::toTitleCase(tolower(CL_DistrictRes))
  ) |>
  mutate(first = pmin(!!!syms(ebola_events), na.rm = TRUE)) |>
  filter(!is.na(first), first < as.Date("2014-12-01"), !is.na(district))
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

![Cases of each district in the sample at each cut. The dashed line
marks 20 cases.](figures/ebola-pooling-district-counts-1.png)

Figure 2.1: Cases of each district in the sample at each cut. The dashed
line marks 20 cases.

The sample has 44 districts. 17 of the districts with cases have fewer
than 20 of them at the first cut, and 28 at the last (Figure
[2.1](#fig:district-counts)). Most districts are small, and the small
ones gain most from pooling.

## 3 Fits

We give the `mu` and `shape` of every delay of the model a district
term, so a district can shift the mean or the spread of any delay. The
three models differ only in how the district terms are tied together.

- With **no pooling**, `(1 | district)` has its standard deviation fixed
  at 1, so each district’s effect has an independent normal(0, 1) prior
  and districts do not inform one another.
- With **partial pooling**, `(1 | district)` draws district effects from
  a normal distribution whose standard deviation is estimated, as in the
  epidist Ebola article.
- With **complete pooling**, there is no district term, which is the
  formula of the [Ebola real-time
  article](https://epidisttree.epinowcast.org/articles/ebola-real-time.md).

Click to expand for code to build the three formulas and priors

Code

``` r

delay_params <- c(
  mu = "0 + pathway", shape = "0 + pathway",
  muhosp = "0 + pathway", shapehosp = "0 + pathway",
  muoutcome = "0 + pathway", shapeoutcome = "0 + pathway",
  mudeath = "1", shapedeath = "1"
)
pooled_formula <- function(pooling) {
  term <- if (pooling == "complete pooling") "" else " + (1 | district)"
  delays <- imap(delay_params, \(rhs, par) {
    return(as.formula(paste(par, "~", rhs, term)))
  })
  rest <- list(
    perror ~ 1, pmissoutcomereport ~ 0 + pathway,
    ppathcommunitydead ~ 1, ppathhospitalisedalive ~ 1,
    ppathhospitaliseddead ~ 1
  )
  return(do.call(bf, unname(c(delays, rest))))
}
pooled_prior <- function(pooling) {
  out <- ebola_prior
  if (pooling == "partial pooling") {
    out <- c(out, prior(normal(0, 0.5), class = "sd"))
  }
  if (pooling == "no pooling") {
    # A fixed standard deviation keeps the districts independent.
    out <- c(out, do.call(c, lapply(names(delay_params), \(par) {
      return(prior_string(
        "constant(1)", class = "sd", dpar = if (par == "mu") "" else par
      ))
    })))
  }
  return(out)
}
```

Each fit runs two chains of 500 warmup and 500 sampling iterations.

Code

``` r

fit_pooled <- function(model_data, pooling) {
  return(epidist(
    model_data,
    formula = pooled_formula(pooling), family = Gamma(link = "log"),
    prior = pooled_prior(pooling), backend = "cmdstanr", chains = 2,
    cores = 2, warmup = 500, iter = 1000, seed = 101, refresh = 0, silent = 2
  ))
}
# The draws of the mean delays of hospitalised survivors in each district.
pooled_means <- function(fit) {
  rows <- epidist_strata(fit) |>
    filter(pathway == "hospitalised-alive") |>
    distinct(across(any_of(c("pathway", "district"))), .keep_all = TRUE)
  out <- epidisttree_delay_summary_draws(fit, newdata = rows, ndraws = 500) |>
    filter(delay %in% c("onset to case_report", "onset to hospitalisation"))
  # Complete pooling has no district, so every district shares its estimate.
  if (!"district" %in% names(out)) {
    out <- cross_join(out, tibble(district = sort(unique(ebola_raw$district))))
  }
  return(select(out, .draw, district, delay, mean))
}
# One fit of one cut and pooling model, as its draws.
fit_pooled_draws <- function(cut, pooling) {
  cut_date <- ebola_cuts_dates[match(cut, format(ebola_cuts_dates, "%B"))]
  model_data <- as_epidist_tree_model(
    cut_ebola(cut_date), ebola_delays,
    pathway = "pathway", obs_date = cut_date, entry = "case_report",
    id = "id"
  )
  return(pooled_means(fit_pooled(model_data, pooling)))
}
```

Each of the nine fits is too slow for a knit. The fit-epidisttree
workflow fits each one and stores its draws, and the knit reads them.

Code

``` r

edt_fits <- list(
  fn = fit_pooled_draws,
  dir = file.path("epidisttree-fits", "ebola-pooling"),
  args = pmap(
    expand_grid(
      cut = format(ebola_cuts_dates, "%B"), pooling = pooling_levels
    ),
    \(cut, pooling) list(cut = cut, pooling = pooling)
  )
)
```

Code

``` r

fit_stored <- stored_edt_fits(
  edt_fits$fn, edt_fits$dir, "ebola-pooling.Rmd.orig"
)
pooled_draws <- expand_grid(
  cut = format(ebola_cuts_dates, "%B"), pooling = pooling_levels
) |>
  mutate(draws = map2(cut, pooling, \(cut, pooling) {
    return(fit_stored(cut = cut, pooling = pooling))
  }))
```

## 4 District delays

We take the mean of the delay from onset to case report and of the delay
from onset to hospital admission for hospitalised survivors in each
district. We show the 8 districts with the fewest cases at the last cut
and the 8 with the most.

Click to expand for code to extract and plot the district means

Code

``` r

pooled_draws <- pooled_draws |>
  unnest(draws) |>
  mutate(
    delay = sub("_", " ", delay, fixed = TRUE),
    cut = factor(cut, format(ebola_cuts_dates, "%B")),
    pooling = factor(pooling, pooling_levels)
  )
# Districts with cases at each cut, in the order of their cases at the last.
pooled_draws <- pooled_draws |>
  semi_join(district_counts, by = c("cut", "district")) |>
  mutate(district = factor(district, district_order))
# The 8 districts with the fewest cases at the last cut and the 8 with the
# most, with ties in size in the order of their names.
shown <- district_counts |>
  filter(cut == last(levels(cut))) |>
  arrange(n, district) |>
  slice(c(1:8, (n() - 7):n())) |>
  mutate(
    label = paste0(district, " (", n, ")"),
    label = factor(label, rev(label))
  )
shown_draws <- pooled_draws |>
  filter(pooling != "complete pooling") |>
  inner_join(select(shown, district, label), by = "district")
# Every district shares one complete pooling estimate at a cut.
complete <- pooled_draws |>
  filter(pooling == "complete pooling") |>
  group_by(cut, delay) |>
  summarise(mean = median(mean), .groups = "drop")
p_pooled <- shown_draws |>
  ggplot(aes(x = mean, y = label, colour = pooling)) +
  geom_vline(
    data = complete, aes(xintercept = mean), linetype = "dashed",
    colour = "grey40"
  ) +
  stat_pointinterval(
    position = position_dodge(width = 0.5), .width = c(0.66, 0.95),
    point_size = 1.5
  ) +
  facet_grid(cols = vars(cut), rows = vars(delay), scales = "free_x") +
  scale_colour_epidist() +
  labs(x = "Mean delay (days)", y = NULL, colour = NULL) +
  theme_epidist()
```

![Posterior median and 66% and 95% credible intervals of the mean delay
from onset to case report and from onset to hospital admission for
hospitalised survivors, at each cut, with no pooling and partial
pooling. The dashed line is the complete pooling median. The districts
shown are the 8 with the fewest cases at the last cut (top) and the 8
with the most (bottom), with their cases at the last cut in brackets. A
district with no cases at a cut has no estimate in that
column.](figures/ebola-pooling-estimates-1.png)

Figure 4.1: Posterior median and 66% and 95% credible intervals of the
mean delay from onset to case report and from onset to hospital
admission for hospitalised survivors, at each cut, with no pooling and
partial pooling. The dashed line is the complete pooling median. The
districts shown are the 8 with the fewest cases at the last cut (top)
and the 8 with the most (bottom), with their cases at the last cut in
brackets. A district with no cases at a cut has no estimate in that
column.

Under no pooling the interval of a district with a few cases is very
wide (Figure [4.1](#fig:estimates)). Several districts have intervals
past 40 days for both delays. Partial pooling pulls these districts
towards the complete pooling estimate and shortens their intervals.
Under partial pooling the districts with 1 or 2 cases sit close to the
dashed complete pooling line. Districts with many cases keep estimates
close to their no pooling values. The estimates settle at the later
cuts, as the districts gain cases and the intervals narrow.

## 5 Which districts borrow strength

For each district, delay and cut we compare partial pooling with no
pooling. We take the width of the 95% interval and the distance of the
median from the complete pooling estimate.

Click to expand for code to compute and plot the change

Code

``` r

pooled_summ <- pooled_draws |>
  group_by(cut, delay, district, pooling) |>
  median_qi(mean, .width = 0.95) |>
  ungroup() |>
  mutate(width = .upper - .lower)
# Every district shares one complete pooling estimate at a cut.
shrinkage <- pooled_summ |>
  mutate(
    complete = mean[pooling == "complete pooling"][1],
    distance = abs(mean - complete),
    .by = c(cut, delay)
  ) |>
  filter(pooling != "complete pooling") |>
  left_join(district_counts, by = c("cut", "district")) |>
  filter(!is.na(n))
p_width <- shrinkage |>
  select(cut, delay, district, pooling, width, n) |>
  pivot_wider(names_from = pooling, values_from = width) |>
  mutate(ratio = `partial pooling` / `no pooling`) |>
  ggplot(aes(x = n, y = ratio, colour = cut)) +
  geom_point(alpha = 0.7) +
  scale_x_log10() +
  facet_wrap(vars(delay)) +
  scale_colour_epidist() +
  labs(
    x = "Cases in the district",
    y = "Interval width, partial over no pooling", colour = NULL
  ) +
  theme_epidist()
p_distance <- shrinkage |>
  ggplot(aes(x = n, y = distance, colour = pooling)) +
  geom_point(alpha = 0.7) +
  scale_x_log10() +
  scale_y_log10() +
  facet_grid(rows = vars(cut), cols = vars(delay)) +
  scale_colour_epidist() +
  labs(
    x = "Cases in the district",
    y = "Distance of the median from complete pooling (days)", colour = NULL
  ) +
  theme_epidist()
```

![Width of the 95% interval of the mean delay under partial pooling as a
share of that under no pooling, by the number of cases in the
district.](figures/ebola-pooling-shrinkage-width-1.png)

Figure 5.1: Width of the 95% interval of the mean delay under partial
pooling as a share of that under no pooling, by the number of cases in
the district.

Partial pooling shortens the interval most for the districts with the
fewest cases (Figure [5.1](#fig:shrinkage-width)). For districts with 1
to 5 cases the partial pooling interval is mostly 0.1 to 0.5 of the no
pooling interval, with a few near 1. For districts with more than 30
cases it is close to 1, and a few are wider.

![Distance of the posterior median of the mean delay from the complete
pooling estimate, under no pooling and partial pooling, by the number of
cases in the district.](figures/ebola-pooling-shrinkage-distance-1.png)

Figure 5.2: Distance of the posterior median of the mean delay from the
complete pooling estimate, under no pooling and partial pooling, by the
number of cases in the district.

Partial pooling moves the median of a small district towards the
complete pooling estimate (Figure [5.2](#fig:shrinkage-distance)). For
districts with fewer than 10 cases, no pooling medians are up to about
10 days from the complete pooling estimate, and most partial pooling
medians are within 1 to 3 days of it. For districts with more than 30
cases the two models give medians that are within about 2 days of the
complete pooling estimate.

## 6 Limits

- We use one sample of 1500 Ebola cases and three cuts.
- The no pooling model gives each district an independent normal(0, 1)
  prior, so it shrinks a little towards the pathway mean.
- Districts are not independent in an outbreak, and the model does not
  link neighbouring districts.
