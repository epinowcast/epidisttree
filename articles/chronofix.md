# epidisttree and chronofix

## 1 Introduction

This page is for users who know `chronofix` and want to see how
`epidisttree` differs from it. For a first `epidisttree` fit, see the
[getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.html)
instead.

### 1.1 What are we going to do

`chronofix` ([Knock and Nash 2026](#ref-chronofix)), by Ed Knock and
Rebecca Nash, treats the true dates and error indicators of a line list
as latent variables and samples them with the delay parameters. It
extends the latent variable models of Ward et al.
([2022](#ref-ward2022transmission)) and Park et al.
([2024](#ref-park2024estimating)) from a single delay to a set of delays
linked through shared events. It also allows for wrong and missing
dates. The idea of modelling line list dates this way, as true dates on
a tree of delays with wrong and missing records, comes from `chronofix`.
We set out what the two packages share and where they differ. For each
difference we say what it costs, if anything, and where `chronofix` does
better.

### 1.2 What you will learn

- What the two packages share.
- Where they differ.
- How to set up a `chronofix`-like model in `epidisttree`.

### 1.3 What might I need to know

The page assumes you have read [the epidisttree
model](https://epidisttree.epinowcast.org/articles/model.html). For
`chronofix` itself, see its
[documentation](https://epic-ic.github.io/chronofix/). The [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.html) fits
both packages to the same line list.

## 2 Two models side by side

![One person's onset and hospital admission in each model. A: chronofix
samples a continuous true time and an error indicator for each date. B:
epidisttree sums over every whole day each event could fall on, and
draws dates after the fit.](figures/chronofix-epidisttree.svg)

Figure 2.1: One person’s onset and hospital admission in each model. A:
chronofix samples a continuous true time and an error indicator for each
date. B: epidisttree sums over every whole day each event could fall on,
and draws dates after the fit.

Figure [2.1](#fig:side-by-side) shows one person in each model. Table
[2.1](#tab:compare) compares the two models feature by feature.

|  | `chronofix` | `epidisttree` |
|----|----|----|
| Inference | Metropolis-Hastings with data augmentation. True dates and error indicators are sampled alongside the parameters. | True dates and error indicators are summed out. Parameters are sampled with Hamiltonian Monte Carlo in Stan through `brms`. True dates are recovered afterwards. |
| Time | True times are continuous. Delays use continuous densities. | True dates are whole days. Delays use double censored daily pmfs from `primarycensored`, truncated at a maximum delay. |
| Wrong dates | Uniform over the days in the date range other than the true day. By default the range runs from 30 days before the earliest recorded date to 30 days after the latest. True dates must also fall in the range. | Set by an error family. The default is uniform over every day from `date_min` to the observation time. Kernels near the true date and mixtures are also available. By default the range runs from the longest sum of maximum delays along a path before the earliest recorded date to the latest. A wrong date can fall on the true day when that day is in the range. True dates are not bounded by the range. |
| Right censoring and truncation | Every event in the group is assumed to have happened, and the line list is assumed complete. | An unrecorded event is either missing or has not happened yet, which corrects right censoring in every delay. With `entry`, each person is divided by the probability that their entry event happened by the observation date, which corrects right truncation. `obs_date = Inf` assumes every event has happened. |
| Missingness | Not modelled. Missing dates are imputed. | The probability a date is missing is a parameter, shared by default, with a per-event offset set by formula. It is needed to tell missing events from those that have not happened, near the observation time, and is left out when no row is censored. |
| Entry | Not modelled. | A line list can be defined by an event after the root, such as hospital admission. |
| Groups | Each group has its own copy of each delay. | A delay is shared across the pathways it applies to. Pathway differences go in its formula. [`as_epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/as_epidisttree_delays.md) converts a `chronofix` delay map to a format `epidisttree` can use. |
| Pathways | Each person’s group must be known. Cases with no outcome yet are left out or assigned a group. Group proportions are not estimated. | A person whose pathway is not known sums over the pathways that agree with what is recorded. Pathway probabilities, such as the case fatality ratio (CFR), are estimated with the delays and corrected in real time. |
| Covariates | None. | Every delay parameter and the error, missingness and growth parameters take a `brms` formula, including random effects. |
| Root event | Flat over the date range. | A curve over calendar time by default. Flat or exponential growth as options. The growth rate also sets the time within the day of each parent event. |
| Families | Gamma and lognormal. | Also Weibull, exponential and generalised gamma. |
| Priors | Beta on the error probability. Gamma and inverse gamma for gamma delays. Normal and gamma (on the precision) for lognormal delays. | `epidist` defaults for each family. Normal priors on the logit scale for the error and missingness probabilities. |

Table 2.1: The two models, feature by feature. {.table}

## 3 How chronofix works

As in the latent variable models of Ward et al.
([2022](#ref-ward2022transmission)) and Park et al.
([2024](#ref-park2024estimating)), `chronofix` fits the model by data
augmentation (Figure [2.1](#fig:side-by-side)A). Those models sample the
true primary and secondary times of one delay as parameters. `chronofix`
does the same for every event in a chain of delays, and adds an
indicator of whether each recorded date is wrong. So each recorded date
gets a latent true time and a latent error indicator, and each missing
date gets a latent true time. A Metropolis-Hastings sampler updates
these latent values and the delay parameters in turn.

Given the latent true times, each delay’s likelihood is the density of
the gap between parent and child. Each group of people, such as those
who died and those who recovered, has its own set of events and its own
copy of each delay.

`chronofix` has these strengths.

- It models the true dates, wrong dates and missing dates of a person
  jointly, so each date is checked against all the others.
- True times are continuous, so two delays in a chain share the exact
  time of the event between them.
- It gives each recorded date a probability of being wrong, and a
  corrected line list, in a form field teams can use.

## 4 What the two packages share

Both packages link true dates by a tree of delays, can place a wrong
date uniformly over a range, and give the same outputs. The outputs are
the probability that each recorded date is wrong, a posterior for every
true date, error flags at the same thresholds and imputed line lists. We
can use
[`as_epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/as_epidisttree_delays.md)
to convert a `chronofix` delay map to a format that `epidisttree` can
use.

## 5 Where epidisttree differs

`epidisttree` differs from `chronofix` in seven ways. Table
[2.1](#tab:compare) lists them, and the sections below set out each one
and any cost it brings.

- It sums the latent dates out rather than sampling them (Section
  [5.1](#inference)).
- It works in whole days rather than continuous time (Section
  [5.2](#days)).
- It gives every row an observation time, which corrects right censoring
  (Section [5.3](#censoring)).
- It has a prior on the date of the root event, by default a curve
  estimated with the delays (Section [5.4](#root)).
- Wrong dates follow an error family, which can place them near the true
  date. By default the uniform family uses a different range, which can
  be set (Section [5.5](#errors)).
- Delays are shared across groups and take `brms` formulas (Section
  [5.6](#covariates)).
- A person’s pathway need not be known, and the probability of each
  pathway, such as the CFR, is estimated (Section [5.7](#pathways)).

### 5.1 Summing out the latent dates

`chronofix` samples every latent date and indicator with a
Metropolis-Hastings sampler (Table [2.1](#tab:compare), Inference row).
`epidisttree` sums them out of the likelihood (Figure
[2.1](#fig:side-by-side)B) and samples only the parameters, with
Hamiltonian Monte Carlo in Stan through `brms`. People with the same
pattern of dates share one likelihood term, so the cost does not grow
with every date in the line list. `chronofix` is easier to extend, as
each new piece is one more conditional update. The [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.html)
compares the two, with more effective samples per second for
`epidisttree` at every size we tried.

### 5.2 Whole days

`chronofix` uses continuous true times (Table [2.1](#tab:compare), Time
row). `epidisttree` uses whole days, with the double censored daily pmfs
of `primarycensored`. This matches how dates are recorded. An event
between two delays is dated to the day, so the two delays do not share
its time within the day, as they do in `chronofix`. Each pmf is
truncated at `max_delay`, which `chronofix` does not do. The [model
article](https://epidisttree.epinowcast.org/articles/model.html#several-delays)
and the [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.html) show
the effects.

### 5.3 Right censoring

`chronofix` assumes every event in a group has happened (Table
[2.1](#tab:compare), Right censoring and truncation row). During an
outbreak, people with long delays have often not reached their later
events yet, so every delay looks too short. `epidisttree` gives every
row an observation time, which corrects right censoring in every delay.
The cost is a missingness model for rows near the observation time, and
`obs_date = Inf` gives the `chronofix` assumption. The [real-time
article](https://epidisttree.epinowcast.org/articles/real-time.html)
shows how well real-time fits recover the true delays of a simulated
outbreak.

### 5.4 The root prior

`chronofix` has no term for the date of the root event, so a missing
onset is equally likely on any day of the date range (Table
[2.1](#tab:compare), Root event row). During growth this pushes imputed
onsets too early, and in decline too late. `epidisttree` puts a smooth
curve over calendar time on the root date by default, estimated with the
delays, and flat and exponential growth priors are options. The curve
removes most of the bias in imputed onsets, but takes about 3 times as
long to fit as a flat prior and is uncertain near the observation time.
The [growth-rates
article](https://epidisttree.epinowcast.org/articles/growth-rates.html)
finds that the prior moves the delays little, except where incidence
falls and delays are long.

### 5.5 The error model

`chronofix` places a wrong date uniformly over a range, other than the
true day (Table [2.1](#tab:compare), Wrong dates row). By default the
range runs from 30 days before the earliest recorded date to 30 days
after the latest. In `epidisttree` an error family sets where a wrong
date falls. The default `"uniform"` family runs from `date_min` to the
observation time, and `"laplace"` and `"normal"` put it near the true
date. Setting `date_min` 30 days before the earliest record matches the
`chronofix` start. The [model
article](https://epidisttree.epinowcast.org/articles/model.html#errors)
gives the details.

### 5.6 Groups and covariates

In `chronofix` each group has its own copy of each delay, with no
covariates (Table [2.1](#tab:compare), Groups and Covariates rows).
Differences by place, time or age need separate groups, and groups share
no information.

In `epidisttree` a delay is shared across the pathways it applies to.
Every delay parameter and the error, missingness and growth parameters
take a `brms` formula, including random effects.

Shared delays and formulas let groups borrow strength and let delays
vary with covariates. The `chronofix` set-up, with a separate copy of
each delay per group, is one setting of these formulas (Section
[6](#chronofix-settings)). The [Ebola covariates
article](https://epidisttree.epinowcast.org/articles/ebola-covariates.html)
fits a delay that changes over time and by country.

### 5.7 Unknown pathways and the CFR

In `chronofix` each person’s group must be known (Table
[2.1](#tab:compare), Pathways row). Cases with no outcome yet are left
out or given a group they may not end in, and the share in each group is
not estimated. In `epidisttree` a person with an unknown pathway sums
over the pathways that agree with what is recorded, weighted by each
pathway’s probability. With died and recovered pathways, the probability
of dying is the CFR, corrected in real time, and cases with no outcome
still inform the delays they have. Missing outcomes and the pathway
probabilities can trade off, which the [missing and wrong dates
article](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.html)
covers. The [cfrnow
article](https://epidisttree.epinowcast.org/articles/cfrnow.html)
compares the CFR with `cfrnow`.

## 6 epidisttree, chronofix settings

“epidisttree, chronofix settings” is `epidisttree` fitted with the
assumptions of `chronofix`.

- `obs_date = Inf`, so every event is assumed to have happened.
- `primary = "uniform"`, for a flat root prior.
- `0 + pathway` in the formula of each delay parameter, for one copy of
  each delay per pathway.
- A gamma or lognormal family, the two `chronofix` supports.

The [Ebola
article](https://epidisttree.epinowcast.org/articles/ebola.html) fits
this setup alongside `chronofix` and the `epidisttree` defaults, all
with `obs_date = Inf` and pathway formulas.

## References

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
