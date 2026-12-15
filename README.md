
# Real-time delay estimation and date imputation from error-prone line lists <a href="https://epidisttree.epinowcast.org/"><img src="man/figures/logo.png" align="right" height="139" alt="epidisttree website" /></a>

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/epinowcast/epidisttree/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/epinowcast/epidisttree/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/epinowcast/epidisttree/branch/main/graph/badge.svg)](https://app.codecov.io/gh/epinowcast/epidisttree)

[![Universe](https://epinowcast.r-universe.dev/badges/epidisttree)](https://epinowcast.r-universe.dev/epidisttree)
[![CRAN
status](https://www.r-pkg.org/badges/version/epidisttree)](https://cran.r-project.org/package=epidisttree)
[![CRAN
downloads](https://cranlogs.r-pkg.org/badges/grand-total/epidisttree)](https://cran.r-project.org/package=epidisttree)
[![MIT
license](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/epinowcast/epidisttree/blob/main/LICENSE)
[![GitHub
contributors](https://img.shields.io/github/contributors/epinowcast/epidisttree)](https://github.com/epinowcast/epidisttree/graphs/contributors)
[![DOI](https://zenodo.org/badge/1483778830.svg)](https://zenodo.org/badge/latestdoi/1483778830)
<!-- badges: end -->

## Summary

Estimates the delays between events in an epidemiological line list,
such as onset to hospital admission and admission to death, while
allowing for recorded dates that are wrong, dates that are missing and
events that have not happened yet. True event dates are linked by delays
on a tree, and each recorded date may be wrong or missing. It draws on
Knock and Nash (2026) <https://github.com/epic-ic/chronofix>, Ward et
al. (2022)
[doi:10.1136/bmj-2022-073153](https://doi.org/10.1136/bmj-2022-073153),
Funk (2026) <https://github.com/epiforecasts/cfrnow>, Funk and Abbott
(2026) <https://github.com/epiforecasts/andv-linelist-analysis> and
Abbott (2026) <https://github.com/EpiAware/ComposedDistributions.jl>.
The true dates and error indicators are summed out rather than sampled.
The model is an ‘epidist’ model type, so it is fitted with ‘brms’ and
every delay, the error probability and the missingness probability can
take a ‘brms’ formula. The date of the first event in each row has a
smooth latent incidence curve by default, which reduces bias in the
imputed dates when incidence changes. Right censoring of events that
have not happened yet and right truncation of the line list on its entry
event are accounted for, so it can be used in real-time outbreak
settings. The censored delay distributions come from ‘primarycensored’
(Abbott et al. 2026)
[doi:10.5281/zenodo.13632839](https://doi.org/10.5281/zenodo.13632839),
building on Park et al. (2024)
[doi:10.1101/2024.01.12.24301247](https://doi.org/10.1101/2024.01.12.24301247)
and Charniga et al. (2024)
[doi:10.1371/journal.pcbi.1012520](https://doi.org/10.1371/journal.pcbi.1012520).

## Why epidisttree?

- Line lists miss dates, and dropping incomplete records throws away
  what the other dates say.
- Some recorded dates are wrong, and fitting a wrong date as a delay
  lengthens and widens it.
- During an outbreak recent cases have not had time for long delays, so
  naive estimates are too short.
- A person’s delays share events, so a missing date in the middle of a
  chain is still informed by the dates either side.
- You get the delays, the probability that each date is wrong and a
  corrected date for every event, all with uncertainty.

## Example

We simulate a line list with an onset, a report and a hospital admission
for each person, with missing and wrong dates.

``` r
library(epidisttree)
library(epidist)
library(dplyr)
library(knitr)
set.seed(1)
delays <- epidisttree_delays(
  from = c("onset", "onset"), to = c("report", "hosp")
)
sim <- simulate_epidisttree(
  200, delays,
  mean = c(3, 6), sd = c(2, 3),
  start = as.Date("2025-01-01"), end = as.Date("2025-02-28"),
  pmiss = 0.2, perror = 0.05, obs_date = as.Date("2025-03-15")
)
head(sim$observed)
  id pathway      onset     report       hosp
1  1     all 2025-01-17 2025-01-23 2025-01-26
2  2     all 2025-01-23       <NA>       <NA>
3  3     all 2025-02-04 2025-02-09 2025-02-10
4  4     all 2025-02-24       <NA> 2025-03-02
5  5     all 2025-01-13 2025-01-17 2025-01-17
6  6     all       <NA>       <NA> 2025-03-01
```

`epidisttree` fits both delays at once and then corrects every date.

``` r
data <- as_epidist_tree_model(
  sim$observed, delays,
  obs_date = as.Date("2025-03-15"), id = "id"
)
fit <- epidist(
  data,
  formula = mu ~ 1, family = lognormal(), backend = "cmdstanr",
  chains = 2, cores = 2, refresh = 0, silent = 2
)
dates <- epidisttree_date_draws(fit, ndraws = 100) |>
  group_by(id, event, recorded) |>
  summarise(
    p_error = mean(error),
    estimate = median(date),
    lower = quantile(date, 0.025, type = 1),
    upper = quantile(date, 0.975, type = 1),
    .groups = "drop"
  )
```

Each missing date gets an estimate, and each recorded date a probability
of being wrong.

``` r
dates |>
  filter(is.na(recorded) | p_error > 0.5) |>
  arrange(desc(p_error)) |>
  select(id, event, recorded, p_error, estimate, lower, upper) |>
  head(8) |>
  kable(digits = 2)
```

|  id | event  | recorded   | p_error | estimate   | lower      | upper      |
|----:|:-------|:-----------|--------:|:-----------|:-----------|:-----------|
|  51 | hosp   | 2025-01-29 |    1.00 | 2025-02-22 | 2025-02-19 | 2025-03-06 |
|  56 | onset  | 2025-03-12 |    1.00 | 2025-02-16 | 2025-02-12 | 2025-02-18 |
| 188 | report | 2025-03-12 |    1.00 | 2025-02-09 | 2025-02-07 | 2025-02-14 |
| 195 | report | 2025-01-18 |    1.00 | 2025-02-21 | 2025-02-19 | 2025-02-28 |
| 196 | hosp   | 2025-03-15 |    1.00 | 2025-01-29 | 2025-01-26 | 2025-02-06 |
| 197 | report | 2025-01-04 |    1.00 | 2025-02-25 | 2025-02-24 | 2025-03-03 |
| 151 | onset  | 2025-01-23 |    0.97 | 2025-01-14 | 2025-01-11 | 2025-01-23 |
|  52 | report | 2025-03-13 |    0.94 | 2025-02-10 | 2025-02-03 | 2025-03-13 |

## Quickstart

To learn more about `epidisttree` we recommend reading the vignettes in
this order:

- To get started, [fitting a model to a line list with wrong and missing
  dates](https://epidisttree.epinowcast.org/articles/epidisttree.html).
- For the likelihood, the [model
  guide](https://epidisttree.epinowcast.org/articles/model.html).
- For how the model differs from `chronofix`, [epidisttree and
  chronofix](https://epidisttree.epinowcast.org/articles/chronofix.html).
- For a worked example on real data, [the Ebola line list compared with
  `chronofix`](https://epidisttree.epinowcast.org/articles/ebola.html).
- For estimates part way through an outbreak, [real-time delays adjusted
  for right censoring and
  truncation](https://epidisttree.epinowcast.org/articles/real-time.html).

## Installation

<details>

<summary>

Installing the package
</summary>

<!-- TODO: add the r-universe install once epidisttree is on an r-universe. -->

Install the development version from GitHub with the [`pak`
package](https://pak.r-lib.org/).

``` r
pak::pak("epinowcast/epidisttree") # nolint: nonportable_path_linter.
```

This also installs `epidist`, `brms` and `primarycensored`.

You can install a specific commit or tag in the same way, for example to
try an unreleased feature.

``` r
pak::pak("epinowcast/epidisttree@main") # nolint: nonportable_path_linter.
```

Replace `main` with the commit or tag you need.

</details>

<details>

<summary>

Installing CmdStan (optional)
</summary>

`epidisttree` fits its models with `brms` through `epidist`. The default
`rstan` backend needs no further setup. The `cmdstanr` backend needs
[CmdStan](https://mc-stan.org/users/interfaces/cmdstan) and a working
C++ toolchain. See the [*Getting started with
`cmdstanr`*](https://mc-stan.org/cmdstanr/articles/cmdstanr.html)
vignette for details. The brief version is:

``` r
install.packages(
  "cmdstanr",
  repos = c("https://stan-dev.r-universe.dev", getOption("repos"))
)
cmdstanr::install_cmdstan()
```

CmdStan only needs installing once per machine.

</details>

## Resources

<details>

<summary>

Organisation website
</summary>

The [epinowcast website](https://www.epinowcast.org/) links to related
packages, [blog posts](https://www.epinowcast.org/blog.html) and
[seminars](https://www.epinowcast.org/seminars.html).

</details>

<details>

<summary>

Community forum
</summary>

The [epinowcast community forum](https://community.epinowcast.org/) has
areas for [questions and
answers](https://community.epinowcast.org/c/interface/15) and [new
methods and tools](https://community.epinowcast.org/c/projects/11).

</details>

## Related packages

- [`chronofix`](https://epic-ic.github.io/chronofix/) corrects line list
  dates and estimates delays by data augmentation. The [comparison
  article](https://epidisttree.epinowcast.org/articles/chronofix.html)
  sets out how the two packages differ.
- [`epidist`](https://epidist.epinowcast.org/) estimates delays from
  line lists without date errors, and `epidisttree` is an `epidist`
  model.
- [`primarycensored`](https://primarycensored.epinowcast.org/) provides
  the censored delay distributions `epidisttree` uses.
- [`cfrnow`](https://epiforecasts.io/cfrnow/) estimates the case
  fatality ratio in real time with `epidist`.
- [`epinowcast`](https://package.epinowcast.org/) and
  [`EpiNow2`](https://epiforecasts.io/EpiNow2/) nowcast incidence and
  estimate reproduction numbers from counts.
- [EpiAware](https://epiaware.org/) builds composable models in Julia.

## Contributing

We welcome contributions and new contributors. Please check and add to
the [issues](https://github.com/epinowcast/epidisttree/issues), or open
a [pull request](https://github.com/epinowcast/epidisttree/pulls). See
the epinowcast [contributing
guide](https://github.com/epinowcast/.github/blob/main/CONTRIBUTING.md)
for more information.

### How to make a bug report or feature request

Please briefly describe your problem and the output you expect in an
[issue](https://github.com/epinowcast/epidisttree/issues). If you have a
question, please ask on the [forum](https://community.epinowcast.org/)
instead.

### Code of Conduct

`epidisttree` is released with a [Contributor Code of
Conduct](https://github.com/epinowcast/.github/blob/main/CODE_OF_CONDUCT.md).
By contributing to this project, you agree to abide by its terms.

## Citation

If you use `epidisttree` in your work, please consider citing it using
`citation("epidisttree")`.

<details>

<summary>

Package citation information
</summary>

``` r
citation("epidisttree")
To cite package 'epidisttree' in publications use:

  Abbott S (2026). _epidisttree: Real-Time Delay Estimation and Date
  Imputation from Error-Prone Line Lists_.
  <https://github.com/epinowcast/epidisttree>.

A BibTeX entry for LaTeX users is

  @Manual{,
    title = {epidisttree: Real-Time Delay Estimation and Date Imputation from Error-Prone Line Lists},
    author = {Sam Abbott},
    year = {2026},
    url = {https://github.com/epinowcast/epidisttree},
  }
```

</details>

If using our methodology, or the methodology on which ours is based,
please cite the relevant work. This may include:

- [`chronofix`](https://github.com/epic-ic/chronofix) by Knock and Nash.
- [`cfrnow`](https://github.com/epiforecasts/cfrnow) and the [Andes
  virus line list
  analysis](https://github.com/epiforecasts/andv-linelist-analysis).
- [`ComposedDistributions.jl`](https://github.com/EpiAware/ComposedDistributions.jl).
- [Estimating epidemiological delay distributions for infectious
  diseases](https://doi.org/10.1101/2024.01.12.24301247) by Park *et
  al.* (2024).
- [Best practices for estimating and reporting epidemiological delay
  distributions of infectious
  diseases](https://doi.org/10.1371/journal.pcbi.1012520) by Charniga
  *et al.* (2024).
- The [`primarycensored`](https://primarycensored.epinowcast.org/) and
  [`epidist`](https://epidist.epinowcast.org/) packages, using
  `citation("primarycensored")` and `citation("epidist")`.

## Contributors

<!-- ALL-CONTRIBUTORS-LIST:START - Do not remove or modify this section -->

<!-- prettier-ignore-start -->

<!-- markdownlint-disable -->

All contributions to this project are gratefully acknowledged using the
[`allcontributors` package](https://github.com/ropensci/allcontributors)
following the [allcontributors](https://allcontributors.org)
specification. Contributions of any kind are welcome!

<a href="https://github.com/epinowcast/epidisttree/commits?author=seabbs">seabbs</a>

<!-- markdownlint-enable -->

<!-- prettier-ignore-end -->

<!-- ALL-CONTRIBUTORS-LIST:END -->
