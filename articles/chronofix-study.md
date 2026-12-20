# epidisttree and chronofix on 30 simulated line lists per size

## Introduction

This article is for users who want to know how `epidisttree` and
[chronofix](https://epic-ic.github.io/chronofix/) compare over many
simulated line lists, rather than one. The [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.md) fits both
to one real line list, and the [`epidisttree` and `chronofix`
page](https://epidisttree.epinowcast.org/articles/chronofix.md) lists
how the two differ. This article checks that both recover the truth when
`chronofix`’s assumptions hold, and how long each takes to do it.

We simulate line lists of 100, 300 and 1000 people, 30 of each size, and
fit both packages to each list. The study is too large for the article
build. It runs as Slurm jobs on a cluster from the
`inst/dev/chronofix-comparison` folder of the package, and this article
reads its summaries from the `chronofix-study` release.

### What are we going to do in this article

1.  Simulate 30 line lists at each of three sizes, with gamma delays and
    wrong and missing dates.
2.  Fit `epidisttree` with its defaults and `chronofix` with the
    settings of the Ebola article to every list.
3.  Compare the bias and the 90% interval coverage of the delay means.
4.  Compare how many effective samples each fit gives per second.

### What will you learn from this article

- Both packages recover the delay means, with a bias of at most 0.13
  days.
- The 90% intervals of both packages cover the truth about 90% of the
  time.
- `epidisttree` gives more effective samples per second at every size,
  and the gap narrows as the line list grows.

### Packages used in this article

This article only plots results, so it needs `epidist` for its plot
theme, `dplyr`, `ggplot2` and an internet connection to read the
results.

``` r

library(epidist)
library(dplyr)
library(ggplot2)
```

## Simulated line lists and fits

This section describes the simulation and the settings of each package.

Every line list has four events and three gamma delays. Onset to report
has mean 4 days and standard deviation 2, onset to hospitalisation 6 and
3, and hospitalisation to death 10 and 5. Onsets are uniform over 90
days. Each date is missing with probability 0.2 and, if recorded, wrong
with probability 0.05. Every event has happened when the list is
extracted. We take the line list with `obs_date = Inf`, so neither
package needs right censoring or truncation. Each missing date is
therefore missing completely at random, and `epidisttree` drops `pmiss`
from the model. The comparison is like for like, and it says nothing
about missingness that is not random. Both packages fit the same list in
each replicate.

The results are one row per fit and parameter. This code reads them.

``` r

release <- paste0(
  "https://github.com/epinowcast/epidisttree/releases/download/",
  "chronofix-study"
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
fits <- read_asset("fits.csv") |>
  mutate(
    tool = factor(
      if_else(tool == "chronofix", "chronofix", "epidisttree, defaults"),
      c("epidisttree, defaults", "chronofix")
    ),
    covered = lower <= truth & truth <= upper
  )
delay_means <- paste0("mean_", c("report", "hosp", "death"))
```

We fit two models.

- *epidisttree, defaults*: `epidisttree` at commit `9fd6cc66` with its
  default priors and a gamma family, and the `epidist` and `brms`
  sampler defaults of 4 chains of 2000 iterations.
- *chronofix*: `chronofix` at commit `18dfb87` with the settings of the
  [Ebola article](https://epidisttree.epinowcast.org/articles/ebola.md),
  2 chains of 6000 steps with 2000 of burn-in and a thinning factor of
  8.

We use the settings of the Ebola article for `chronofix` because its
package defaults are one chain of 1000 steps with no burn-in. Both fits
run on one core with their chains one after another, and the time of a
fit is the time spent sampling. We do not compare `pmiss`, as
`chronofix` has no parameter for it.

## Bias

This section asks whether the posterior median of each delay mean is
close to the truth, and how the error changes with the size of the line
list.

``` r

errors <- fits |>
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
p_bias <- errors |>
  ggplot(aes(x = factor(size), y = error, colour = tool)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.size = 0.8) +
  facet_wrap(vars(parameter), scales = "free_y") +
  labs(
    x = "People in the line list", y = "Posterior median minus truth (days)",
    colour = NULL
  ) +
  scale_colour_epidist() +
  theme_epidist()
```

``` r

bias_table <- fits |>
  filter(parameter %in% delay_means) |>
  group_by(tool, size) |>
  summarise(
    `Mean absolute bias (days)` = mean(abs(
      tapply(median - truth, parameter, mean)
    )),
    `Coverage of the 90% interval` = mean(covered),
    .groups = "drop"
  ) |>
  rename(Model = tool, People = size)
```

``` r

p_bias
```

![Error of the posterior median of each delay mean, over 30 line lists
of each size. The boxes mark the quartiles and the dashed line marks no
error. Each panel has its own
axis.](chronofix-study_files/figure-html/bias-plot-1.png)

Error of the posterior median of each delay mean, over 30 line lists of
each size. The boxes mark the quartiles and the dashed line marks no
error. Each panel has its own axis.

Figure @ref(fig:bias-plot) shows that the errors of both models are
centred on zero and narrow as the line list grows. The standard
deviation of the error falls from 0.42 days at 100 people to 0.14 days
at 1000, averaged over the delays and models. At 1000 people the mean
error is at most 0.05 days for *epidisttree, defaults* and 0.03 days for
*chronofix*.

| Model | People | Mean absolute bias (days) | Coverage of the 90% interval |
|:---|---:|---:|---:|
| epidisttree, defaults | 100 | 0.106 | 0.867 |
| epidisttree, defaults | 300 | 0.049 | 0.922 |
| epidisttree, defaults | 1000 | 0.025 | 0.900 |
| chronofix | 100 | 0.096 | 0.844 |
| chronofix | 300 | 0.041 | 0.922 |
| chronofix | 1000 | 0.014 | 0.911 |

Bias and coverage of the three delay means, by model and size of line
list. Bias is the mean over 30 line lists of the posterior median minus
the truth, averaged in absolute value over the delays. {.table}

Table @ref(tab:bias-table) gives the bias and the coverage of the delay
means. The mean absolute bias is 0.10 days at 100 people and 0.02 days
at 1000, averaged over the models. Coverage of the delay means is below
0.9 at 100 people for both models, by 0.056 at most. This is within two
Monte Carlo standard errors, which are about 0.03 for 90 intervals.

## Coverage

This section asks whether the 90% interval of each parameter holds the
truth in about 90% of the line lists.

``` r

coverage <- fits |>
  group_by(tool, size, parameter) |>
  summarise(coverage = mean(covered), reps = n(), .groups = "drop") |>
  mutate(
    se = sqrt(coverage * (1 - coverage) / reps),
    parameter = sub("_", " ", parameter, fixed = TRUE)
  )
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

``` r

p_coverage
```

![Coverage of the central 90% interval of each parameter, over 30 line
lists of each size. The bars mark 1.96 Monte Carlo standard errors and
the dashed line marks
90%.](chronofix-study_files/figure-html/coverage-plot-1.png)

Coverage of the central 90% interval of each parameter, over 30 line
lists of each size. The bars mark 1.96 Monte Carlo standard errors and
the dashed line marks 90%.

Figure @ref(fig:coverage-plot) shows coverage across all seven
parameters, the delay means and standard deviations and `perror`.
Averaged over the parameters, coverage is 0.886 to 0.900 for
*epidisttree, defaults* and 0.895 to 0.905 for *chronofix*, across the
three sizes. Each average is within 0.014 of 0.9. With 30 line lists
each point has a standard error of about 0.05, so a single point between
0.8 and 1 is consistent with 0.9.

## Speed

This section compares the minimum effective sample size per second of
the delay means, delay standard deviations and `perror`, which is the
cost of the least well sampled parameter.

``` r

speed <- fits |>
  group_by(tool, size, rep) |>
  summarise(
    min_ess = min(ess), seconds = first(seconds), .groups = "drop"
  ) |>
  mutate(ess_per_second = min_ess / seconds)
speed_table <- speed |>
  group_by(tool, size) |>
  summarise(
    `Median time (s)` = median(seconds),
    `Median minimum ESS` = median(min_ess),
    `Median minimum ESS per second` = median(ess_per_second),
    .groups = "drop"
  ) |>
  rename(Model = tool, People = size)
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

``` r

p_speed
```

![Minimum bulk effective sample size per second of each fit on one core,
by size of line list. Each point is one line list and the bars mark the
medians. The axis is on a log
scale.](chronofix-study_files/figure-html/speed-plot-1.png)

Minimum bulk effective sample size per second of each fit on one core,
by size of line list. Each point is one line list and the bars mark the
medians. The axis is on a log scale.

Figure @ref(fig:speed-plot) shows that *epidisttree, defaults* gives
more effective samples per second than *chronofix* at every size. The
median is 18 times that of *chronofix* at 100 people, 11 times at 300
and 5 times at 1000. The gap narrows because the time of an
*epidisttree, defaults* fit grows faster with the size of the line list.
Table @ref(tab:speed-table) gives the medians behind the figure. The
cost that matters is the time to a target effective sample size. At 1000
people *epidisttree, defaults* reaches 1000 effective samples of its
least well sampled parameter in about 23 minutes, and *chronofix* in
about 119 minutes.

| Model | People | Median time (s) | Median minimum ESS | Median minimum ESS per second |
|:---|---:|---:|---:|---:|
| epidisttree, defaults | 100 | 155 | 4316 | 27.92 |
| epidisttree, defaults | 300 | 653 | 4282 | 6.48 |
| epidisttree, defaults | 1000 | 5526 | 4209 | 0.74 |
| chronofix | 100 | 553 | 846 | 1.55 |
| chronofix | 300 | 1477 | 856 | 0.58 |
| chronofix | 1000 | 6283 | 857 | 0.14 |

Time, minimum bulk effective sample size and effective sample size per
second of each fit on one core, as the median over 30 line lists.
{.table}

## Reproducing the results

The study is in `inst/dev/chronofix-comparison` of the repository, and
its README describes it. The results here came from one run of the Slurm
jobs below on the LSHTM HPC. The `metadata.json` asset of the release
gives the commits, package versions and job numbers.

``` sh
# From the clone of epidisttree, on the login node of a Slurm cluster.
export CC_LIB=$HOME/R/chronofix-study CC_REPO=$HOME/chronofix-repo
module load R/4.4.0
Rscript inst/dev/chronofix-comparison/slurm/prepare-chronofix.R "$CC_LIB" "$CC_REPO"
inst/dev/chronofix-comparison/slurm/submit.sh install
inst/dev/chronofix-comparison/slurm/submit.sh n100
inst/dev/chronofix-comparison/slurm/submit.sh n300
inst/dev/chronofix-comparison/slurm/submit.sh n1000
# When the jobs end
CC_OUT=$HOME/chronofix-comparison/results \
  Rscript inst/dev/chronofix-comparison/summarise.R
```

The jobs fit 60 line lists each, with one fit per core. The results are
the summaries that `summarise.R` writes, which were uploaded to the
`chronofix-study` release.

``` r

# Numbers for the text.
f <- function(x, digits = 2) format(round(x, digits), nsmall = digits)
mean_error <- errors |>
  group_by(tool, size, parameter) |>
  summarise(bias = mean(error), sd = sd(error), .groups = "drop")
edt <- "epidisttree, defaults"
at_1000 <- filter(mean_error, size == 1000)
bias <- list(
  max_all = max(abs(mean_error$bias)),
  max_1000_edt = max(abs(filter(at_1000, tool == edt)$bias)),
  max_1000_cf = max(abs(filter(at_1000, tool == "chronofix")$bias)),
  sd_100 = mean(filter(mean_error, size == 100)$sd),
  sd_1000 = mean(filter(mean_error, size == 1000)$sd),
  tab_100 = mean(filter(bias_table, People == 100)[[3]]),
  tab_1000 = mean(filter(bias_table, People == 1000)[[3]])
)
mean_coverage <- coverage |>
  group_by(tool, size) |>
  summarise(coverage = mean(coverage), .groups = "drop")
cov_of <- \(x) filter(mean_coverage, tool == x)$coverage
cov <- list(
  edt_min = min(cov_of("epidisttree, defaults")),
  edt_max = max(cov_of("epidisttree, defaults")),
  cf_min = min(cov_of("chronofix")),
  cf_max = max(cov_of("chronofix")),
  max_dev = max(abs(mean_coverage$coverage - 0.9))
)
speed_of <- \(x, size) filter(speed_table, Model == x, People == size)
ratio <- \(size) {
  return(speed_of(edt, size)[[5]] / speed_of("chronofix", size)[[5]])
}
spd <- list(
  ratio_100 = ratio(100), ratio_300 = ratio(300), ratio_1000 = ratio(1000),
  min_1000_edt = 1000 / speed_of(edt, 1000)[[5]] / 60,
  min_1000_cf = 1000 / speed_of("chronofix", 1000)[[5]] / 60
)
```
