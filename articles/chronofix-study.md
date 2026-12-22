# epidisttree and chronofix on 30 simulated line lists per size

## 1 Introduction

This article is for users who want to know how `epidisttree` and
[chronofix](https://epic-ic.github.io/chronofix/) compare over many
simulated line lists, rather than one. The [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.md) fits both
to one real line list, and the [`epidisttree` and `chronofix`
page](https://epidisttree.epinowcast.org/articles/chronofix.md) lists
how the two differ. This article checks that both recover the truth when
`chronofix`’s assumptions hold, and how long each takes to do it.

We simulate line lists of 100, 300 and 1000 people, 30 of each size, and
fit both packages to each list. The fits take too long to run in this
article, so it reads their saved results (see [Reproducing the
results](#reproduce)).

### 1.1 What are we going to do in this article

1.  Simulate 30 line lists at each of three sizes, with gamma delays and
    wrong and missing dates.
2.  Fit `epidisttree` with its defaults and `chronofix` with the
    settings of the Ebola article to every list.
3.  Compare the bias and the 90% interval coverage of the delay means.
4.  Compare how many effective samples each fit gives per second.

### 1.2 What will you learn from this article

- Both packages recover the delays, and their 90% intervals cover the
  truth about 90% of the time.
- `epidisttree` gives more effective samples per second at every size.
- A minority of `epidisttree` fits end with a few divergent transitions.

### 1.3 Packages used in this article

This article only plots results, so it needs `epidist` for its plot
theme, `dplyr`, `ggplot2` and an internet connection to read the
results.

Code

``` r

library(epidist)
library(dplyr)
library(ggplot2)
```

## 2 Simulated line lists and fits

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

The results are one row per fit and parameter.

Click to expand for code to read the results

Code

``` r

release <- paste0(
  "https://github.com/epinowcast/epidisttree/releases/download/",
  "chronofix-study-202612"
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

- *epidisttree, defaults*: `epidisttree` with its default priors and a
  gamma family, and the package defaults for sampling, which are a dense
  metric with `adapt_delta` 0.9 and 4 chains of 2000 iterations.
- *chronofix*: `chronofix` 0.1.0 at commit `c6b8cdf` with the settings
  of the [Ebola
  article](https://epidisttree.epinowcast.org/articles/ebola.md), 2
  chains of 6000 steps with 2000 of burn-in and a thinning factor of 8.

We use the settings of the Ebola article for `chronofix` because its
package defaults are one chain of 1000 steps with no burn-in. Both fits
run on one core with their chains one after another, and the time of a
fit is the time spent sampling. We do not compare `pmiss`, as
`chronofix` has no parameter for it.

## 3 Bias in the delay means

Click to expand for code to plot the errors

Code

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

Code

``` r

p_bias
```

![Error of the posterior median of each delay mean, over 30 line lists
of each size. The boxes mark the quartiles and the dashed line marks no
error. Each panel has its own
axis.](chronofix-study_files/figure-html/bias-plot-1.png)

Figure 3.1: Error of the posterior median of each delay mean, over 30
line lists of each size. The boxes mark the quartiles and the dashed
line marks no error. Each panel has its own axis.

The errors of both packages are centred on zero and narrow as the line
list grows (Figure [3.1](#fig:bias-plot)).

## 4 How often the intervals hold the truth

Click to expand for code to plot the coverage

Code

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

Code

``` r

p_coverage
```

![Coverage of the central 90% interval of each parameter, over 30 line
lists of each size. The bars mark 1.96 Monte Carlo standard errors and
the dashed line marks
90%.](chronofix-study_files/figure-html/coverage-plot-1.png)

Figure 4.1: Coverage of the central 90% interval of each parameter, over
30 line lists of each size. The bars mark 1.96 Monte Carlo standard
errors and the dashed line marks 90%.

Both packages cover the truth about as often as they should, at every
size (Figure [4.1](#fig:coverage-plot)). With 30 line lists a single
point can fall between 0.8 and 1 by chance.

## 5 Speed as the line list grows

We measure speed as the effective sample size per second of the least
well sampled parameter.

Click to expand for code to plot the speed

Code

``` r

speed <- fits |>
  group_by(tool, size, rep) |>
  summarise(
    min_ess = min(ess), seconds = first(seconds), .groups = "drop"
  ) |>
  mutate(ess_per_second = min_ess / seconds)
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

![Minimum bulk effective sample size per second of each fit on one core,
by size of line list. Each point is one line list and the bars mark the
medians. The axis is on a log
scale.](chronofix-study_files/figure-html/speed-plot-1.png)

Figure 5.1: Minimum bulk effective sample size per second of each fit on
one core, by size of line list. Each point is one line list and the bars
mark the medians. The axis is on a log scale.

*epidisttree, defaults* is faster at every size, by 17 to 54 times at
the median (Figure [5.1](#fig:speed-plot), Table
[5.1](#tab:speed-table)).

| People | Model | Time (s) | Minimum effective sample size | Effective samples per second |
|---:|:---|---:|---:|---:|
| 100 | epidisttree, defaults | 145 | 3994 | 28.47 |
| 100 | chronofix | 499 | 866 | 1.72 |
| 300 | epidisttree, defaults | 214 | 4580 | 21.67 |
| 300 | chronofix | 2050 | 841 | 0.40 |
| 1000 | epidisttree, defaults | 1802 | 4546 | 2.46 |
| 1000 | chronofix | 9530 | 817 | 0.09 |

Table 5.1: Time and sampling of each fit on one core, as medians over 30
line lists of each size. {.table}

Click to expand for code to count the divergent transitions

Code

``` r

divergences <- fits |>
  filter(tool == "epidisttree, defaults") |>
  group_by(size, rep) |>
  summarise(
    divergences = first(divergences), min_ess = min(ess),
    max_rhat = max(rhat), .groups = "drop"
  )
divergence_table <- divergences |>
  group_by(size) |>
  summarise(
    `Line lists with a divergence` = sum(divergences > 0),
    `Most in one line list` = max(divergences),
    `Largest R-hat` = max(max_rhat),
    .groups = "drop"
  ) |>
  rename(People = size)
```

| People | Line lists with a divergence | Most in one line list | Largest R-hat |
|-------:|-----------------------------:|----------------------:|--------------:|
|    100 |                           14 |                   186 |         1.115 |
|    300 |                            6 |                    10 |         1.003 |
|   1000 |                            1 |                     2 |         1.005 |

Table 5.2: Divergent transitions of the *epidisttree, defaults* fits out
of 4000 per fit, over 30 line lists of each size. {.table}

A minority of *epidisttree, defaults* fits have divergent transitions,
mostly a few of the 4000 (Table [5.2](#tab:divergence-table)). One fit
to 100 people did not converge. Refitting that line list with two other
seeds gave at most 3 divergences and an R-hat of at most 1.003.
`chronofix` is not a Hamiltonian sampler, so it has none.

## 6 Reproducing the results

The code is in `inst/dev/chronofix-comparison` of the repository, and
its README describes it. These commands run the study on a Slurm cluster
and summarise the fits.

``` sh
# From the clone of epidisttree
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
