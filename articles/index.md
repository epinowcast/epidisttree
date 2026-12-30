# Articles

### Getting started

- [Getting started with
  epidisttree](https://epidisttree.epinowcast.org/articles/epidisttree.md):

  Simulate a line list, fit the model and correct the dates

### Methods

How the model works.

- [The marginal
  model](https://epidisttree.epinowcast.org/articles/model.md):

  The delay tree, the observation model and the likelihood behind
  epidisttree

- [The latent
  model](https://epidisttree.epinowcast.org/articles/latent-model.md):

  How the latent model samples a time for every event, and where it
  differs from the marginal model

### Methods compared to other packages

How the methods differ from those of epidist, chronofix, cfrnow,
epinowcast and EpiNow2.

- [epidisttree and
  epidist](https://epidisttree.epinowcast.org/articles/epidist.md):

  How the epidisttree model differs from the epidist models, and which
  to use for one delay or several

- [epidisttree and
  chronofix](https://epidisttree.epinowcast.org/articles/chronofix.md):

  How the two epidisttree models differ from chronofix, how to match its
  settings, and when to use each

- [epidisttree and
  cfrnow](https://epidisttree.epinowcast.org/articles/cfrnow-methods.md):

  How epidisttree and cfrnow estimate the case fatality ratio with open
  cases, the data each needs, and when to use each

- [epidisttree, epinowcast and
  EpiNow2](https://epidisttree.epinowcast.org/articles/epinowcast.md):

  How epidisttree differs from epinowcast and EpiNow2, what each can
  nowcast, and how to pass a curve or delays between them

### Case studies with real data

Worked fits to the West African Ebola line list.

- [Ebola: comparing epidisttree with
  chronofix](https://epidisttree.epinowcast.org/articles/ebola.md):

  Delay estimates, flagged date errors and speed on the West African
  Ebola line list

- [Ebola: delays over time and by
  country](https://epidisttree.epinowcast.org/articles/ebola-covariates.md):

  A delay that changes with calendar time and differs between countries,
  fitted with brms formulas on the West African Ebola line list

- [Real-time delays in the West African Ebola line
  list](https://epidisttree.epinowcast.org/articles/ebola-real-time.md):

  Cuts of the West African Ebola line list chosen by how many events are
  still to come, and how fits with and without the right censoring and
  truncation adjustment compare with a retrospective fit

- [Partial pooling of Ebola delays by district in real
  time](https://epidisttree.epinowcast.org/articles/ebola-pooling.md):

  Delays that vary by district of residence, fitted with no pooling,
  partial pooling and complete pooling on cuts of the West African Ebola
  line list, to show how small districts borrow strength

### Simulation studies

Simulated line lists that show when a modelling choice matters.

- [When to model delays
  jointly](https://epidisttree.epinowcast.org/articles/joint-delays.md):

  Fitting each delay on its own is often fine. Modelling a chain of
  delays jointly matters once a shared date is missing or wrong, when
  delays are truncated and for the case fatality ratio with open cases

- [Real-time delays: adjusting for right censoring, truncation and last
  contact](https://epidisttree.epinowcast.org/articles/real-time.md):

  How fits to the line list available on a date recover the delays of a
  retrospective fit to the same people, with and without the right
  censoring, truncation and last contact adjustments, in a simulated
  outbreak

- [Missing and wrong
  dates](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.md):

  How to model missing dates and wrong dates, and when a simpler model
  biases the delays

- [Dates known to a range of
  days](https://epidisttree.epinowcast.org/articles/interval-dates.md):

  How to model events recorded only to a week or another range of days,
  and how collapsing the range to one day biases the delays

- [Events shared by several
  delays](https://epidisttree.epinowcast.org/articles/shared-events.md):

  When an unrecorded event between two records biases the delay spread,
  and when to set quad_nodes to 5

- [The prior on onset dates when incidence grows or
  declines](https://epidisttree.epinowcast.org/articles/growth-rates.md):

  How the prior on the date of the first event biases imputed dates and
  delays when incidence grows or declines

- [epidisttree and chronofix on simulated line
  lists](https://epidisttree.epinowcast.org/articles/chronofix-study.md):

  Bias, interval coverage and speed of epidisttree and chronofix over
  repeated simulations of flat, finished and growing outbreaks

- [epidisttree and cfrnow: the case fatality ratio and its
  delays](https://epidisttree.epinowcast.org/articles/cfrnow.md):

  cfrnow and epidisttree on a simulated outbreak with deaths and
  recoveries, as outcomes become known, with and without missing and
  wrong dates
