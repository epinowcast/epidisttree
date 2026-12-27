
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
on a tree, in which each event after the first follows one earlier
event, and each recorded date may be wrong or missing. It draws on Knock
and Nash (2026) <https://github.com/epic-ic/chronofix>, Ward et
al. (2022)
[doi:10.1136/bmj-2022-073153](https://doi.org/10.1136/bmj-2022-073153),
Funk (2026) <https://github.com/epiforecasts/cfrnow>, Funk and Abbott
(2026) <https://github.com/epiforecasts/andv-linelist-analysis> and
Abbott (2026) <https://github.com/EpiAware/ComposedDistributions.jl>. By
default the true dates and error indicators are marginalised out of the
likelihood, using censored delay distributions from ‘primarycensored’
(Abbott et al. 2026)
[doi:10.5281/zenodo.13632839](https://doi.org/10.5281/zenodo.13632839),
which build on Park et al. (2024)
[doi:10.1101/2024.01.12.24301247](https://doi.org/10.1101/2024.01.12.24301247)
and Charniga et al. (2024)
[doi:10.1371/journal.pcbi.1012520](https://doi.org/10.1371/journal.pcbi.1012520).
The model is an ‘epidist’ model type fitted with ‘brms’, so every delay,
the error probability and the missingness probability can take a ‘brms’
formula. By default we assume that the date of each person’s first event
follows a smooth latent incidence curve, which reduces bias in imputed
dates when incidence is changing. Our method also allows for real-time
delay estimation, adjusting for right censoring of events that have not
yet happened and for right truncation of the line list on its entry
event. It can also nowcast the line list, giving the events still to be
reported for each person already in it.

## Why epidisttree?

- Line lists miss dates, and dropping incomplete records throws away the
  dates that were recorded.
- Some recorded dates are wrong, and fitting a wrong date as a delay can
  bias it.
- During an outbreak recent cases have not had time for long delays, so
  estimates that ignore this are too short.
- You can nowcast the line list itself, with the events still to be
  reported for each person and when.
- A person’s delays share events, so a missing date in the middle of a
  chain is still informed by the dates either side.
- You get the delays, the probability that each date is wrong and a
  corrected date for every event, all with uncertainty.

## Quickstart

To learn more about `epidisttree` we recommend reading the vignettes in
this order:

- To get started, [fitting a model to a line list with wrong and missing
  dates](https://epidisttree.epinowcast.org/articles/epidisttree.html).
- For the likelihood, the [model
  article](https://epidisttree.epinowcast.org/articles/model.html).
- For sampling a time for every event, the [latent
  model](https://epidisttree.epinowcast.org/articles/latent-model.html).
- For how the model differs from `chronofix`, [epidisttree and
  chronofix](https://epidisttree.epinowcast.org/articles/chronofix.html).
- For a worked example on real data, [the Ebola line list compared with
  `chronofix`](https://epidisttree.epinowcast.org/articles/ebola.html).
- For estimates part way through an outbreak, [real-time delays adjusted
  for right censoring and
  truncation](https://epidisttree.epinowcast.org/articles/real-time.html).
- For what will still be reported, [nowcasting the line
  list](https://epidisttree.epinowcast.org/articles/real-time.html#project).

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
C++ toolchain (see the [*Getting started with
`cmdstanr`*](https://mc-stan.org/cmdstanr/articles/cmdstanr.html)
vignette). The brief version is:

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

- [`chronofix`](https://epic-ic.github.io/chronofix/) estimates delays,
  finds dates that are likely to be wrong and fills in missing ones. It
  treats each recorded date as a mixture of right and wrong, and
  `epidisttree` does the same (see the [comparison
  article](https://epidisttree.epinowcast.org/articles/chronofix.html)).
- [`epidist`](https://epidist.epinowcast.org/) estimates delays from
  line lists without date errors, and `epidisttree` is an `epidist`
  model.
- [`primarycensored`](https://primarycensored.epinowcast.org/) provides
  the censored delay distributions `epidisttree` uses.
- [`cfrnow`](https://epiforecasts.io/cfrnow/) estimates the case
  fatality ratio in real time with `epidist`.
- [`epinowcast`](https://package.epinowcast.org/) handles many of the
  same surveillance biases, such as reporting delays, right truncation
  and missing dates, but from counts by date of event and date of
  report. It models incidence and reporting together, and gives
  nowcasts, forecasts, delays and reproduction numbers.
- [`EpiNow2`](https://epiforecasts.io/EpiNow2/) estimates infections,
  reproduction numbers and growth rates from case counts, and forecasts.
- [EpiAware](https://epiaware.org/) builds composable models in Julia.

## Contributing

We welcome contributions and new contributors. Please check and add to
the [issues](https://github.com/epinowcast/epidisttree/issues), or open
a [pull request](https://github.com/epinowcast/epidisttree/pulls) (see
the epinowcast [contributing
guide](https://github.com/epinowcast/.github/blob/main/CONTRIBUTING.md)).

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
- [Transmission dynamics of monkeypox in the United
  Kingdom](https://doi.org/10.1136/bmj-2022-073153) by Ward *et al.*
  (2022).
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
