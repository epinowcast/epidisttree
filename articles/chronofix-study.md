# epidisttree and chronofix on simulated line lists

## 1 Introduction

This article is for users who want to know how `epidisttree` and
[chronofix](https://epic-ic.github.io/chronofix/) compare over many
simulated line lists, rather than one (see the [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.md) for one
real line list, and [epidisttree and
chronofix](https://epidisttree.epinowcast.org/articles/chronofix.md) for
how the two differ). This article checks that both recover the truth
when `chronofix`’s assumptions hold, and how the estimates change when
onsets follow an outbreak or the outbreak is still growing. It also
compares how long each takes.

We simulate three settings. In the *flat* setting onsets are equally
likely on every day, as `chronofix` assumes. In the *finished* setting
onsets rise and then fall, and the line list is extracted once every
event has happened. In the *growing* setting the same outbreak is
extracted before its peak, so recent cases still have events to come. We
fit both packages to every line list. We also fit the latent model of
`epidisttree` to the *flat* lists of 100 and 300 people, and to the
first five lists of each other setting to check that it agrees with the
marginal model there. The latent model samples a time for every event,
where the marginal model sums over the dates. The fits take too long to
run in this article, so it reads their saved results (see [Reproducing
the results](#reproduce)).

### 1.1 What are we going to do in this article

1.  Simulate 30 line lists of each kind, with gamma delays and wrong and
    missing dates. The *flat* lists have 100, 300 or 1000 people, and
    the *finished* and *growing* lists have 300.
2.  Fit both packages to every list, and the latent model to some of
    them.
3.  Compare the bias and the 90% interval coverage of the delays by size
    of line list, and then by setting.
4.  Check that the latent and marginal models agree when onsets rise and
    fall.
5.  Compare the onset dates `epidisttree` and `chronofix` give to people
    with no recorded onset.
6.  Compare how many effective samples each fit gives per second.

### 1.2 What you will learn

- With flat onsets all three models recover the delays, and their 90%
  intervals cover the truth about 90% of the time.
- When onsets rise and fall and every event has happened, both still
  recover the delays.
- When the outbreak is still growing, `chronofix` gives delays that are
  too short, and the marginal model of `epidisttree` stays close to the
  truth.
- `epidisttree` places missing onsets closer to the truth than
  `chronofix` when onsets follow an outbreak, and about as close when
  they are flat.
- The marginal model of `epidisttree` gives more effective samples per
  second than the other two in every setting and at every size.
- The latent model gives more effective samples per second than
  `chronofix` on the *flat* lists, and fewer on the *finished* and
  *growing* ones.
- The latent model gives almost the same estimates as the marginal model
  in every setting.

### 1.3 Packages used in this article

This article only plots results, so it needs `epidist` for its plot
theme, `dplyr`, `tidyr`, `ggplot2` and an internet connection to read
the results.

Code

``` r

library(epidist)
library(dplyr)
library(tidyr)
library(ggplot2)
```

## 2 Simulated line lists and fits

Every line list has four events and three gamma delays. Onset to report
has mean 4 days and standard deviation 2, onset to hospitalisation 6 and
3, and hospitalisation to death 10 and 5. Each date is missing with
probability 0.2 and, if recorded, wrong with probability 0.05. The
settings differ in their onsets and in the day the list is extracted
(Figure [2.1](#fig:settings-plot)).

- *Flat*: onsets are uniform over 90 days, and every event has happened.
- *Finished*: onsets grow at 0.1 a day up to day 45 and then fall at 0.1
  a day, and every event has happened.
- *Growing*: the same outbreak, extracted on day 40.

Click to expand for code to plot the settings

Code

``` r

settings <- c(flat = "Flat", finished = "Finished", growing = "Growing")
onset_days <- expand_grid(
  setting = factor(settings, settings), day = 1:90
) |>
  mutate(
    rate = if_else(setting == "Flat", 1, exp(-0.1 * abs(day - 45))),
    extracted = if_else(setting == "Growing" & day > 40, "After", "Before")
  ) |>
  group_by(setting) |>
  mutate(rate = rate / max(rate)) |>
  ungroup()
p_settings <- onset_days |>
  ggplot(aes(x = day, y = rate, fill = extracted)) +
  geom_col(width = 1) +
  geom_vline(
    data = tibble(setting = factor("Growing", settings), day = 40.5),
    aes(xintercept = day), linetype = "dashed"
  ) +
  facet_wrap(vars(setting)) +
  scale_fill_manual(
    values = c(Before = "grey40", After = "grey85"), guide = "none"
  ) +
  labs(x = "Day of onset", y = "Onsets relative to the highest day") +
  theme_epidist()
```

Code

``` r

p_settings
```

![Expected onsets by day in each setting. The dashed line is the day the
growing line list is extracted, and onsets after it (light grey) are not
in the list.](chronofix-study_files/figure-html/settings-plot-1.png)

Figure 2.1: Expected onsets by day in each setting. The dashed line is
the day the growing line list is extracted, and onsets after it (light
grey) are not in the list.

In the *flat* and *finished* settings we fit `epidisttree` with
`obs_date = Inf`, so neither package needs right censoring or
truncation. Each missing date is then missing completely at random, and
`epidisttree` drops `pmiss` from the model. In the *growing* setting we
give `epidisttree` the day of extraction as `obs_date`, so it accounts
for events that have not happened yet. `epidisttree` warns on each of
these line lists that its default `max_delay` may be too short, because
few people have been followed for long. We keep the default, as in the
other settings. `chronofix` is built for line lists where every event
has happened and onsets are equally likely on every day, so it has no
setting for either. We do not simulate dates whose chance of being
missing depends on the date. Every model fits the same list in each
replicate.

The results are one row per fit and parameter, and one row per fit for
the onsets of people with no recorded onset.

Click to expand for code to read the results

Code

``` r

release <- paste0(
  "https://github.com/epinowcast/epidisttree/releases/download/",
  "chronofix-study-202612-k4"
)
read_asset <- function(name) {
  path <- file.path(tempdir(), name)
  if (!file.exists(path)) {
    download.file(
      file.path(release, name), path,
      quiet = TRUE, mode = "wb"
    )
  }
  return(as_tibble(read.csv(path)))
}
models <- c(
  epidisttree = "epidisttree, marginal",
  latent = "epidisttree, latent",
  chronofix = "chronofix"
)
fits <- read_asset("fits-all.csv") |>
  mutate(
    tool = factor(models[tool], models),
    setting = factor(settings[setting], settings),
    covered = lower <= truth & truth <= upper
  )
onsets <- read_asset("onsets-all.csv") |>
  mutate(
    tool = factor(models[tool], models),
    setting = factor(settings[setting], settings)
  )
flat <- filter(fits, setting == "Flat")
delay_means <- paste0("mean_", c("report", "hosp", "death"))
```

We fit three models.

- *epidisttree, marginal*:
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
  with its default priors, a gamma family and its default sampling
  settings, with 4 chains of 2000 iterations.
- *epidisttree, latent*:
  [`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md)
  with the same priors, family, chains and iterations, and its own
  default sampling settings (see the [latent model
  page](https://epidisttree.epinowcast.org/articles/latent-model.md)).
- *chronofix*: `chronofix` 0.1.0 at commit `c6b8cdf` with the settings
  of the [Ebola
  article](https://epidisttree.epinowcast.org/articles/ebola.md), 2
  chains of 6000 steps with 2000 of burn-in and a thinning factor of 8.

Both `epidisttree` models use a smooth curve for when onsets happen, the
*root curve*. Its formula is `lroot ~ s(root_day, k = 4, fx = TRUE)`,
where the package default has `k = 8`. We use the settings of the Ebola
article for `chronofix` because its package defaults are one chain of
1000 steps with no burn-in. Both packages are told the first day a date
can take. In the *growing* setting `chronofix` can also place dates up
to 15 days after the latest recorded one, as it has no censoring and
needs room for events that have not happened. The time of a fit is the
time spent sampling, with its chains run one after another. We did not
fit *epidisttree, latent* to the lists of 1000 people, as each fit would
take too long. We do not compare `pmiss`, as `chronofix` has no
parameter for it.

## 3 How well the fits sampled

We ask each fit for an R-hat below 1.01 and a bulk effective sample size
of at least 400 for every parameter we compare.

Click to expand for code to find the fits that miss a limit

Code

``` r

misses <- fits |>
  group_by(tool, setting, size, rep) |>
  mutate(min_ess = min(ess)) |>
  filter(max(rhat) >= 1.01 | min_ess < 400) |>
  filter(rhat >= 1.01 | ess < 400) |>
  ungroup() |>
  arrange(tool, setting, size, rep)
```

Every fit of the two `epidisttree` models meets both limits, and none
has a divergent transition. Five `chronofix` fits miss one of them, each
for one parameter (Table [3.1](#tab:misses-table)). We keep these fits
in every figure.

| Model     | Setting | People | Line list | Parameter  | R-hat | Bulk effective sample size |
|:----------|:--------|-------:|----------:|:-----------|------:|---------------------------:|
| chronofix | Flat    |    100 |        11 | mean death | 1.011 |                       1041 |
| chronofix | Flat    |   1000 |        14 | sd report  | 1.012 |                        790 |
| chronofix | Growing |    300 |        20 | mean death | 1.007 |                        312 |
| chronofix | Growing |    300 |        26 | sd report  | 1.011 |                        788 |
| chronofix | Growing |    300 |        30 | mean death | 1.008 |                        368 |

Table 3.1: Fits that miss a sampling limit, with the parameter that
misses it. {.table}

In three of them the two chains differ slightly on that parameter, and
in the other two they move slowly through the mean delay to death.

## 4 Flat onsets, by size of line list

### 4.1 Bias in the delay means

Click to expand for code to plot the errors

Code

``` r

all_errors <- fits |>
  filter(parameter %in% delay_means) |>
  mutate(
    error = median - truth,
    parameter = factor(
      parameter, delay_means,
      c(
        "Onset to report", "Onset to hospitalisation",
        "Hospitalisation to death"
      )
    )
  )
errors <- filter(all_errors, setting == "Flat")
p_bias <- errors |>
  ggplot(aes(x = factor(size), y = error, colour = tool)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_boxplot(
    position = position_dodge(width = 0.8, preserve = "single"),
    outlier.size = 0.8
  ) +
  facet_wrap(vars(parameter), scales = "free_y") +
  labs(
    x = "People in the line list", y = "Posterior median minus truth (days)",
    colour = NULL
  ) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_bias
```

![Error of the posterior median of each delay mean, over 30 flat line
lists of each size. The boxes mark the quartiles and the dashed line
marks no error. The latent model was not fitted at 1000 people. Each
panel has its own
axis.](chronofix-study_files/figure-html/bias-plot-1.png)

Figure 4.1: Error of the posterior median of each delay mean, over 30
flat line lists of each size. The boxes mark the quartiles and the
dashed line marks no error. The latent model was not fitted at 1000
people. Each panel has its own axis.

The errors of all three models are centred on zero and narrow as the
line list grows (Figure [4.1](#fig:bias-plot)). The two `epidisttree`
models give almost the same estimates, with posterior medians at most
0.06 days apart on any line list.

### 4.2 How often the intervals hold the truth

Click to expand for code to plot the coverage

Code

``` r

all_coverage <- fits |>
  group_by(tool, setting, size, parameter) |>
  summarise(coverage = mean(covered), reps = n(), .groups = "drop") |>
  mutate(
    se = sqrt(coverage * (1 - coverage) / reps),
    parameter = sub("_", " ", parameter, fixed = TRUE)
  )
coverage <- filter(all_coverage, setting == "Flat")
p_coverage <- coverage |>
  ggplot(aes(x = factor(size), y = coverage, colour = tool)) +
  geom_hline(yintercept = 0.9, linetype = "dashed") +
  geom_pointrange(
    aes(ymin = coverage - 1.96 * se, ymax = pmin(coverage + 1.96 * se, 1)),
    position = position_dodge(width = 0.6), size = 0.3
  ) +
  facet_wrap(vars(parameter), nrow = 2) +
  labs(
    x = "People in the line list",
    y = "Share of line lists with the truth in the 90% interval",
    colour = NULL
  ) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_coverage
```

![Coverage of the central 90% interval of each parameter, over 30 flat
line lists of each size. The bars mark 1.96 Monte Carlo standard errors
and the dashed line marks 90%. The latent model was not fitted at 1000
people.](chronofix-study_files/figure-html/coverage-plot-1.png)

Figure 4.2: Coverage of the central 90% interval of each parameter, over
30 flat line lists of each size. The bars mark 1.96 Monte Carlo standard
errors and the dashed line marks 90%. The latent model was not fitted at
1000 people.

All three models cover the truth about as often as they should, at every
size (Figure [4.2](#fig:coverage-plot)). With 30 line lists a single
point can fall between 0.8 and 1 by chance.

### 4.3 Speed as the line list grows

We measure speed as the effective sample size per second of the least
well sampled parameter.

Click to expand for code to plot the speed

Code

``` r

all_speed <- fits |>
  group_by(tool, setting, size, rep) |>
  summarise(
    min_ess = min(ess), seconds = first(seconds), .groups = "drop"
  ) |>
  mutate(ess_per_second = min_ess / seconds)
# Each epidisttree model against chronofix on the same line lists.
speed_ratios <- all_speed |>
  select(tool, setting, size, rep, ess_per_second) |>
  pivot_wider(names_from = tool, values_from = ess_per_second) |>
  pivot_longer(
    starts_with("epidisttree"),
    names_to = "tool", values_drop_na = TRUE
  ) |>
  group_by(tool, setting, size) |>
  summarise(ratio = median(value / chronofix), .groups = "drop")
speed <- filter(all_speed, setting == "Flat")
speed_medians <- speed |>
  group_by(tool, size) |>
  summarise(
    seconds = median(seconds), min_ess = median(min_ess),
    ess_per_second = median(ess_per_second), .groups = "drop"
  )
p_speed <- speed |>
  ggplot(aes(x = factor(size), y = ess_per_second, colour = tool)) +
  geom_point(
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
    alpha = 0.5, size = 1
  ) +
  stat_summary(
    fun = median, geom = "crossbar", width = 0.5,
    position = position_dodge(width = 0.8)
  ) +
  scale_y_log10() +
  labs(
    x = "People in the line list",
    y = "Minimum effective sample size per second",
    colour = NULL
  ) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_speed
```

![Minimum bulk effective sample size per second of each fit to flat
onsets, by size of line list. Each point is one line list and the bars
mark the medians. The latent model was not fitted at 1000 people. The
axis is on a log
scale.](chronofix-study_files/figure-html/speed-plot-1.png)

Figure 4.3: Minimum bulk effective sample size per second of each fit to
flat onsets, by size of line list. Each point is one line list and the
bars mark the medians. The latent model was not fitted at 1000 people.
The axis is on a log scale.

*epidisttree, marginal* is much faster than the other two at every size
(Figure [4.3](#fig:speed-plot)). On the same line lists it gives 101 to
140 times as many effective samples per second as *chronofix* at the
median. *epidisttree, latent* gives 1.35 times as many as *chronofix* at
100 people and 1.14 times as many at 300. Each of its fits takes longer
than one of *chronofix*, and gives enough more effective samples to make
up for it (Table [4.1](#tab:speed-table)).

| People | Model | Time (s) | Minimum effective sample size | Effective samples per second |
|---:|:---|---:|---:|---:|
| 100 | epidisttree, marginal | 52 | 6368 | 123.67 |
| 100 | epidisttree, latent | 2662 | 3994 | 1.52 |
| 100 | chronofix | 718 | 833 | 1.19 |
| 300 | epidisttree, marginal | 116 | 6770 | 58.70 |
| 300 | epidisttree, latent | 7310 | 3436 | 0.48 |
| 300 | chronofix | 2083 | 868 | 0.42 |
| 1000 | epidisttree, marginal | 399 | 6897 | 16.69 |
| 1000 | chronofix | 6125 | 801 | 0.14 |

Table 4.1: Time and sampling of each fit, as medians over 30 flat line
lists of each size. {.table}

## 5 Onsets that rise and fall

The *finished* and *growing* line lists have 300 people, so we compare
them with the *flat* lists of that size. The comparisons of bias,
coverage and onset dates are between *epidisttree, marginal* and
*chronofix*, which we fit to all 30 lists of each setting.

### 5.1 Delays

Click to expand for code to plot the errors by setting

Code

``` r

two_models <- c("epidisttree, marginal", "chronofix")
p_bias_setting <- all_errors |>
  filter(size == 300, tool != "epidisttree, latent") |>
  ggplot(aes(x = setting, y = error, colour = tool)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_boxplot(
    position = position_dodge(width = 0.8, preserve = "single"),
    outlier.size = 0.8
  ) +
  facet_wrap(vars(parameter), scales = "free_y") +
  labs(
    x = NULL, y = "Posterior median minus truth (days)", colour = NULL
  ) +
  scale_colour_epidist(drop = FALSE, breaks = two_models) +
  theme_epidist()
```

Code

``` r

p_bias_setting
```

![Error of the posterior median of each delay mean in each setting, over
30 line lists of 300 people. The boxes mark the quartiles and the dashed
line marks no error. Each panel has its own
axis.](chronofix-study_files/figure-html/bias-setting-plot-1.png)

Figure 5.1: Error of the posterior median of each delay mean in each
setting, over 30 line lists of 300 people. The boxes mark the quartiles
and the dashed line marks no error. Each panel has its own axis.

In the *finished* setting the errors of both models are centred near
zero, as with flat onsets (Figure [5.1](#fig:bias-setting-plot)).
`chronofix` takes every onset day as equally likely, which does little
to its delays once every event has happened. In the *growing* setting
`chronofix` gives means that are too short, most of all for the delay to
death. At extraction the short delays of recent cases have been seen and
their long ones have not, and `chronofix` does not account for that.
*epidisttree, marginal* does, and its errors stay close to zero. They
vary more than in the other settings, and lean slightly towards delays
that are too long.

Click to expand for code to plot the coverage by setting

Code

``` r

p_coverage_setting <- all_coverage |>
  filter(size == 300, tool != "epidisttree, latent") |>
  ggplot(aes(x = setting, y = coverage, colour = tool)) +
  geom_hline(yintercept = 0.9, linetype = "dashed") +
  geom_pointrange(
    aes(
      ymin = pmax(coverage - 1.96 * se, 0),
      ymax = pmin(coverage + 1.96 * se, 1)
    ),
    position = position_dodge(width = 0.6), size = 0.3
  ) +
  facet_wrap(vars(parameter), nrow = 2) +
  labs(
    x = NULL, y = "Share of line lists with the truth in the 90% interval",
    colour = NULL
  ) +
  scale_colour_epidist(drop = FALSE, breaks = two_models) +
  theme_epidist()
```

Code

``` r

p_coverage_setting
```

![Coverage of the central 90% interval of each parameter in each
setting, over 30 line lists of 300 people. The bars mark 1.96 Monte
Carlo standard errors and the dashed line marks
90%.](chronofix-study_files/figure-html/coverage-setting-plot-1.png)

Figure 5.2: Coverage of the central 90% interval of each parameter in
each setting, over 30 line lists of 300 people. The bars mark 1.96 Monte
Carlo standard errors and the dashed line marks 90%.

In the *finished* setting both models hold the truth about as often as
they should (Figure [5.2](#fig:coverage-setting-plot)). In the *growing*
setting the intervals of `chronofix` hold the mean delays to
hospitalisation and death on none of the line lists, and miss the other
delay parameters too often. Those of *epidisttree, marginal* hold most
parameters about as often as they should. They hold the mean delay to
report least often. With 30 line lists and this many comparisons, some
of that may be chance.

### 5.2 Agreement of the latent and marginal models

We compare the latent and marginal models list by list, on the first
five line lists of 300 people in each setting. Five lists are enough to
see whether the two agree, as both fit the same lists. They are too few
to measure how often the intervals of the latent model hold the truth.

Click to expand for code to plot the agreement

Code

``` r

p_agreement <- all_errors |>
  filter(size == 300, rep <= 5, tool != "chronofix") |>
  mutate(tool = if_else(tool == "epidisttree, latent", "latent", "marginal")) |>
  select(tool, setting, rep, parameter, median, lower, upper) |>
  pivot_wider(names_from = tool, values_from = c(median, lower, upper)) |>
  ggplot(aes(x = median_marginal, y = median_latent)) +
  geom_abline(linetype = "dashed") +
  geom_linerange(
    aes(ymin = lower_latent, ymax = upper_latent),
    alpha = 0.4
  ) +
  geom_linerange(
    aes(xmin = lower_marginal, xmax = upper_marginal),
    alpha = 0.4
  ) +
  geom_point(size = 1) +
  facet_wrap(vars(setting, parameter), scales = "free") +
  labs(x = "Marginal model (days)", y = "Latent model (days)") +
  theme_epidist()
```

Code

``` r

p_agreement
```

![Mean of each delay from the latent and marginal models of
\*epidisttree\*, for the first five line lists of 300 people in each
setting. Points are posterior medians and lines are 90% intervals. The
two models agree on the dashed line. Each panel has its own
axes.](chronofix-study_files/figure-html/agreement-plot-1.png)

Figure 5.3: Mean of each delay from the latent and marginal models of
*epidisttree*, for the first five line lists of 300 people in each
setting. Points are posterior medians and lines are 90% intervals. The
two models agree on the dashed line. Each panel has its own axes.

The two models agree closely on the delay means in every setting (Figure
[5.3](#fig:agreement-plot)). Over every list and delay parameter that
both were fitted to, their posterior medians differ by 0.02 posterior
standard deviations at the median and by 0.27 at most.

The largest gaps are in standard deviations of delays, and come from how
each model applies `max_delay`. The latent model cuts the time between
two events at `max_delay`, and the marginal model cuts the number of
days between their dates. Two dates exactly `max_delay` days apart can
therefore both be right in the latent model, while the marginal model
takes at least one to be wrong. The three lists with the largest gaps
each have one recorded delay of exactly that length, and the gap is in
the standard deviation of that delay. We refitted the marginal model to
these three lists with each `max_delay` one day longer, and the gaps
closed (`max-delay-refits.csv` in the [saved
results](https://github.com/epinowcast/epidisttree/releases/tag/chronofix-study-202612-k4)).
A gap of this kind means that the default `max_delay` is close to a
delay in the data, which is a reason to raise it if such a delay can be
real.

### 5.3 Onset dates of people with no recorded onset

Each model gives a distribution for the onset date of a person whose
onset is missing. We compare it with the true date, and count how often
its 90% interval holds the true date.

Click to expand for code to plot the onset dates

Code

``` r

p_onsets <- onsets |>
  filter(size == 300, tool != "epidisttree, latent") |>
  select(tool, setting, rep, mean_error, mean_absolute_error, coverage) |>
  pivot_longer(c(mean_error, mean_absolute_error, coverage)) |>
  mutate(
    name = factor(
      name, c("mean_error", "mean_absolute_error", "coverage"),
      c(
        "Mean error (days)", "Mean absolute error (days)",
        "Share in the 90% interval"
      )
    )
  ) |>
  ggplot(aes(x = setting, y = value, colour = tool)) +
  geom_hline(
    data = tibble(
      name = factor(c("Mean error (days)", "Share in the 90% interval")),
      value = c(0, 0.9)
    ),
    aes(yintercept = value), linetype = "dashed"
  ) +
  geom_boxplot(
    position = position_dodge(width = 0.8, preserve = "single"),
    outlier.size = 0.8
  ) +
  facet_wrap(vars(name), scales = "free_y") +
  labs(x = NULL, y = NULL, colour = NULL) +
  scale_colour_epidist(drop = FALSE, breaks = two_models) +
  theme_epidist()
```

Code

``` r

p_onsets
```

![Onset dates given to people with no recorded onset in each setting,
over 30 line lists of 300 people. Each line list gives one value to each
panel. The mean error is the posterior mean minus the true date, and the
mean absolute error is that of the posterior median. The dashed lines
mark no error and 90%. Each panel has its own
axis.](chronofix-study_files/figure-html/onsets-plot-1.png)

Figure 5.4: Onset dates given to people with no recorded onset in each
setting, over 30 line lists of 300 people. Each line list gives one
value to each panel. The mean error is the posterior mean minus the true
date, and the mean absolute error is that of the posterior median. The
dashed lines mark no error and 90%. Each panel has its own axis.

With *flat* onsets the two models place missing onsets about equally
close to the truth (Figure [5.4](#fig:onsets-plot)). In the *finished*
and *growing* settings *epidisttree, marginal* is closer. Its root curve
moves the likely onset of a person towards the days with more onsets,
and the flat onsets of `chronofix` do not. In the *growing* setting
`chronofix` also places onsets too early on average. The intervals of
both models hold the true date at least about 90% of the time in every
setting.

### 5.4 Speed

Click to expand for code to plot the speed by setting

Code

``` r

p_speed_setting <- all_speed |>
  filter(size == 300) |>
  ggplot(aes(x = setting, y = ess_per_second, colour = tool)) +
  geom_point(
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
    alpha = 0.5, size = 1
  ) +
  stat_summary(
    fun = median, geom = "crossbar", width = 0.5,
    position = position_dodge(width = 0.8)
  ) +
  scale_y_log10() +
  labs(
    x = NULL, y = "Minimum effective sample size per second", colour = NULL
  ) +
  scale_colour_epidist() +
  theme_epidist()
```

Code

``` r

p_speed_setting
```

![Minimum bulk effective sample size per second of each fit in each
setting, for line lists of 300 people. Each point is one line list and
the bars mark the medians. The latent model has 5 line lists in the
finished and growing settings. The axis is on a log
scale.](chronofix-study_files/figure-html/speed-setting-plot-1.png)

Figure 5.5: Minimum bulk effective sample size per second of each fit in
each setting, for line lists of 300 people. Each point is one line list
and the bars mark the medians. The latent model has 5 line lists in the
finished and growing settings. The axis is on a log scale.

*epidisttree, marginal* is much faster than the other two in every
setting, but the order of the other two changes (Figure
[5.5](#fig:speed-setting-plot)). *epidisttree, latent* is faster than
*chronofix* on the *flat* lists and slower on the others. On the same
line lists it gives 0.71 times as many effective samples per second as
*chronofix* in the *finished* setting and 0.45 times as many in the
*growing* one. These two ratios come from five line lists each, so they
are less certain than those of the *flat* lists.

## 6 Reproducing the results

The code is in `inst/dev/chronofix-comparison` of the repository, and
its README describes it. These commands install the packages, fit the
models and summarise the fits on a Slurm cluster. For the latent model,
run the last one twice more, with
`CC_TOOLS=latent CC_SETTINGS=flat CC_SIZES=100,300` and then with
`CC_TOOLS=latent CC_SETTINGS=finished,growing CC_REPS=5` set before it.

``` sh
# From the clone of epidisttree
export CC_LIB=$HOME/R/chronofix-study CC_REPO=$HOME/chronofix-repo
module load R/4.4.0
Rscript inst/dev/chronofix-comparison/slurm/prepare-chronofix.R "$CC_LIB" "$CC_REPO"
inst/dev/chronofix-comparison/slurm/submit.sh
```
