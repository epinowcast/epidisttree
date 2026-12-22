# epidisttree and the epinowcast ecosystem

## 1 Introduction

This page is for users who know the epinowcast packages and want to see
where `epidisttree` fits among them. For a first fit, see the [getting
started
article](https://epidisttree.epinowcast.org/articles/epidisttree.html)
instead.

### 1.1 What are we going to do

`epidisttree` is built on packages from the
[epinowcast](https://www.epinowcast.org/) community. We set out how the
`epidisttree` model relates to the `epidist` models, and what it uses
from each package.

### 1.2 What you will learn

- How the `epidisttree` model relates to the models of `epidist`.
- Why `epidisttree` needs right censoring as well as right truncation.
- Which parts of `primarycensored`, `epidist` and `brms` it uses.
- How it can work with `epinowcast` and `EpiNow2`.

### 1.3 What might I need to know

The page assumes you have read [the epidisttree
model](https://epidisttree.epinowcast.org/articles/model.html). The
`epidist` [model
vignette](https://epidist.epinowcast.org/articles/model.html) sets out
its latent and marginal models for a single delay. For how `epidisttree`
differs from `chronofix` ([Knock and Nash 2026](#ref-chronofix)), read
[epidisttree and
chronofix](https://epidisttree.epinowcast.org/articles/chronofix.html).

## 2 Overview

`epidisttree` builds on three packages and can take input from two more
(Table [2.1](#tab:packages)). `primarycensored` ([Abbott, Brand, et al.
2026](#ref-primarycensored)) gives the daily delay distributions.
`epidist` ([Howes et al. 2026](#ref-epidist)) fits the model and gives
its priors and post-processing. `brms` ([Bürkner 2017](#ref-brms)) gives
every parameter a formula. `epinowcast` ([Abbott et al.
2024](#ref-epinowcast)) and `EpiNow2` ([Abbott, Hellewell, et al.
2026](#ref-epinow2)) estimate incidence, which can be the prior on the
date of each person’s first event. The sections below take the `epidist`
models first, then each package in turn.

| Package | What `epidisttree` uses |
|----|----|
| `primarycensored` | The double censored daily pmf of each delay in Stan and R, and its family lookups. |
| `epidist` | The model type and fitting through [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html), family parameters, default priors, primary event distributions, strata, summaries and plots. |
| `brms` | A formula on every model parameter, priors, `loo` and posterior predictive checks. |
| `epinowcast` and `EpiNow2` | An optional fixed root curve, given as a data frame of `date` and `incidence`. |

Table 2.1: What `epidisttree` uses from each package. {.table}

## 3 How this relates to the epidist models

`epidist` fits one delay at a time with two models that correct for
censoring and truncation.

- The [latent
  model](https://epidist.epinowcast.org/articles/model.html#the-latent-model)
  samples the exact primary and secondary event times as continuous
  parameters ([Ward et al. 2022](#ref-ward2022transmission); [Park et
  al. 2024](#ref-park2024estimating)).
- The [marginal
  model](https://epidist.epinowcast.org/articles/model.html#the-marginal-model)
  integrates the exact times out using the censored delay distributions
  of `primarycensored`, and aggregates identical observations.

`epidisttree` takes the marginal route by default. This is a modelling
choice, separate from using Stan or building on `epidist`.
[`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md)
fits a latent version of this model, as `epidist` has both. For a single
delay the latent model does better than the marginal model in very few
settings, and the marginal model is faster in most ([Howes et al.
2026](#ref-epidist)). Within each day it uses the daily
`primarycensored` pmf from [the delays
section](https://epidisttree.epinowcast.org/articles/model.html#delays)
of the model article, as the marginal model does. It also sums over
which day each event fell on, because a recorded date may be wrong or
missing. For one delay with both dates recorded and no errors, each
person’s term is the `primarycensored` pmf of their delay, as in the
marginal model.

Right censoring and truncation are handled differently, because a row
means something different. Let \\T\\ be the observation time, the day
the line list was extracted. An `epidist` row is a delay that has ended,
so it is only in the data if its secondary event happened by \\T\\. The
`epidist` models therefore divide each delay by the probability that it
ended by \\T\\, given its primary event. A `epidisttree` row is a
person, who is in the line list whether or not their later events have
happened. Those events are kept as unrecorded events, and the evidence
of an unrecorded event in [the observation
model](https://epidisttree.epinowcast.org/articles/model.html#missing)
lets them fall after \\T\\, which corrects the delays leading to them.
This is right censoring, and it uses the information that an event had
not happened by \\T\\. Division by a probability, as in `epidist`,
enters only through `entry`. When the line list is defined by a later
event, each row is divided by the probability that its entry event
happened by \\T\\. With one delay and its secondary event as `entry`,
the delay’s term is the `epidist` correction. Each row also gets a term
for its primary date, given that its entry event happened by \\T\\.

`chronofix` is the latent model’s counterpart. It extends the latent
variable models of Ward et al. ([2022](#ref-ward2022transmission)) and
Park et al. ([2024](#ref-park2024estimating)) from a single delay to a
set of delays linked through shared events. It samples the true times,
and it also samples the error indicators.

If you use `epidisttree`, please also cite `primarycensored` and
`epidist`, as `epidist` [asks](https://epidist.epinowcast.org/#citation)
for its marginal model.

## 4 primarycensored

`primarycensored` (Table [2.1](#tab:packages), `primarycensored` row)
gives the distribution of a delay when its primary and secondary event
times are each known only to a window, with optional truncation ([Park
et al. 2024](#ref-park2024estimating); [Charniga et al.
2024](#ref-charniga2024best)). `epidisttree` uses it in three ways.

- In Stan, each delay’s daily pmf is
  `primarycensored_sone_pmf_vectorized()`, with one day windows and
  truncation at `max_delay`. `epidisttree` loads these Stan functions as
  Stan code with `pcd_load_stan_functions()`, so the model compiles with
  either `brms` backend.
- In R, `dpcens()` gives the same pmf for reconstructing the true dates
  and for posterior predictions. `rpcens()` draws the delays of line
  lists simulated with
  [`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md).
- `pcd_stan_dist_id()` and `pcd_dist_name()` look up each family’s Stan
  identifier and R distribution function.

A delay’s family must be one that both `primarycensored` and `epidist`
support. These are the lognormal, gamma, Weibull, exponential and
generalised gamma.

## 5 epidist

`epidist` fits a delay model through a set of generic functions, one
method per model type (Table [2.1](#tab:packages), `epidist` row).
`epidisttree` adds a model type.
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
returns a data frame of class `epidist_tree_model`. `epidisttree` gives
this class methods for the `epidist` generics that set the family,
formula, priors, Stan code and data.
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
then fits it as it fits its own latent and marginal models. Its
likelihood is written in Stan and given to `brms` as a custom family.

`epidisttree` also uses these parts of `epidist`.

- [`epidist_family()`](https://epidist.epinowcast.org/reference/epidist_family.html)
  gives each delay family its parameters, links and Stan
  parameterisation.
- [`epidist_family_prior()`](https://epidist.epinowcast.org/reference/epidist_family_prior.html)
  gives each delay’s default priors.
- [`epidist_primary()`](https://epidist.epinowcast.org/reference/epidist_primary.html)
  and
  [`epidist_primary_stancode()`](https://epidist.epinowcast.org/reference/epidist_primary_stancode.html)
  give the distribution of the primary event within its day, uniform or
  exponential growth.
- The default `max_delay` follows the `obs_time_threshold` of
  [`as_epidist_marginal_model()`](https://epidist.epinowcast.org/reference/as_epidist_marginal_model.html).
- [`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md)
  and
  [`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md)
  follow
  [`delay_parameter_draws()`](https://epidist.epinowcast.org/reference/delay_parameter_draws.html)
  and
  [`delay_summary_draws()`](https://epidist.epinowcast.org/reference/delay_summary_draws.html),
  with one set of draws per delay. They take their default rows from
  [`epidist_strata()`](https://epidist.epinowcast.org/reference/epidist_strata.html),
  number draws with
  [`epidist_draw_index()`](https://epidist.epinowcast.org/reference/epidist_draw_index.html),
  and add each delay’s mean, standard deviation and quantiles with
  [`add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).
- Plots of delay draws use the `epidist` plot of delay draws, palette
  and theme.

## 6 brms

In `brms` a distributional parameter is any parameter of the likelihood
that can be given its own formula (Table [2.1](#tab:packages), `brms`
row). In `epidisttree` these are the parameters of each delay, the error
probability `perror`, each missingness probability, the growth rate
`pgrowth` and the log root curve `lroot`. The first delay’s parameters
keep the family’s names, such as `mu` and `sigma`. The parameters of
each later delay add its name, as in `muhospdeath`.

Each of these takes a `brms` formula, with fixed effects, smooths and
random effects. For example,
`brms::bf(mu ~ 1, muhospdeath ~ site, perror ~ (1 | site))` lets the
hospital admission to death delay and the error probability vary by
site. Priors are `brms` priors, passed to the `prior` argument of
[`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html).
The custom family has
[`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html) and
[`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
methods, so [`loo::loo()`](https://mc-stan.org/loo/reference/loo.html)
and
[`brms::pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html)
work on a fit.
[`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html)
runs the Stan likelihood of the fit for every draw, compiled once and
cached, and falls back to the R likelihood when it cannot.
[`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
and the date draws use the R likelihood, so they work for any number of
events. Either the `rstan` or the `cmdstanr` backend can fit the model,
with threading within chains.

## 7 epinowcast and EpiNow2

`epinowcast` handles many of the same surveillance biases as
`epidisttree`, such as reporting delays, right truncation and missing
dates. It starts from counts by date of event and date of report, and
models incidence and reporting together. Its delays can change over time
and by day of the week, and it can also estimate reproduction numbers
and forecast. `epidisttree` starts from each person’s dates, so it can
also correct wrong dates and link several delays. `EpiNow2` estimates
reproduction numbers from case counts, given the delays.

An incidence curve from either package can be the prior on the root
date. Pass a data frame with columns `date` and `incidence` as the
`root_curve` argument of
[`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md).
It must be the incidence of the root event, such as a nowcast of cases
by onset date. It must be positive on every day of the root window, from
`date_min` to \\T\\. Only its shape enters the model. It is treated as
known, with no uncertainty.

The delays can also go the other way.
[`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md)
gives posterior draws of each delay’s parameters. These can be
summarised into the delay distributions that `EpiNow2` takes.
`epidisttree` has no function for this conversion. `epidisttree` delays
are truncated at `max_delay`. Check that the summary matches the maximum
delay set in `EpiNow2`.

`epinowcast` and `epidisttree` both nowcast, but from different data.
`epinowcast` nowcasts counts, including cases that have not been
reported at all.
[`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md)
nowcasts the line list. It samples each person’s unrecorded events from
the fitted delays, missingness and errors, given the dates that person
has. It does not add people who are not yet in the line list. The
[real-time
article](https://epidisttree.epinowcast.org/articles/real-time.html#project)
shows the projection and compares it with the final data.

## References

Abbott, Sam, Sam Brand, James Mba Azam, Carl Pearson, Sebastian Funk,
and Kelly Charniga. 2026. *Primarycensored: Primary Event Censored
Distributions*. <https://doi.org/10.5281/zenodo.13632839>.

Abbott, Sam, Joel Hellewell, Katharine Sherratt, et al. 2026. *EpiNow2:
Estimate Real-Time Case Counts and Time-Varying Epidemiological
Parameters*. <https://doi.org/10.5281/zenodo.3957489>.

Abbott, Sam, Adrian Lison, Sebastian Funk, et al. 2024. *Epinowcast:
Flexible Hierarchical Nowcasting*.
<https://doi.org/10.5281/zenodo.5637165>.

Bürkner, Paul-Christian. 2017. “brms: An R Package for Bayesian
Multilevel Models Using Stan.” *Journal of Statistical Software* 80 (1):
1–28. <https://doi.org/10.18637/jss.v080.i01>.

Charniga, Kelly et al. 2024. “Best Practices for Estimating and
Reporting Epidemiological Delay Distributions of Infectious Diseases.”
*PLOS Computational Biology* 20 (10): e1012520.
<https://doi.org/10.1371/journal.pcbi.1012520>.

Howes, Adam, Sang Woo Park, and Sam Abbott. 2026. *Epidist: Estimate
Epidemiological Delay Distributions with ’Brms’*.
<https://doi.org/10.5281/zenodo.14213017>.

Knock, Ed, and Rebecca Nash. 2026. *Chronofix: Probabilistic Line List
Date Correction and Delay Estimation*.
<https://github.com/epic-ic/chronofix>.

Park, Sang Woo et al. 2024. “Estimating Epidemiological Delay
Distributions for Infectious Diseases.” *medRxiv*, ahead of print.
<https://doi.org/10.1101/2024.01.12.24301247>.

Ward, Thomas, Rachel Christie, Robert S Paton, Fergus Cumming, and
Christopher E Overton. 2022. “Transmission Dynamics of Monkeypox in the
United Kingdom: Contact Tracing Study.” *BMJ* 379.
<https://doi.org/10.1136/bmj-2022-073153>.
