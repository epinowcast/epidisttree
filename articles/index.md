# Articles

### Getting started

- [Getting started with
  epidisttree](https://epidisttree.epinowcast.org/articles/epidisttree.md):

  Simulate a line list, fit the model and correct the dates

### Background

How the model works.

- [The epidisttree
  model](https://epidisttree.epinowcast.org/articles/model.md):

  The delay tree, the observation model and the likelihood behind
  epidisttree

- [When to model delays
  jointly](https://epidisttree.epinowcast.org/articles/joint-delays.md):

  Fitting each delay on its own is often fine. Modelling a chain of
  delays jointly matters once a shared date is missing or wrong, when
  delays are truncated and for the case fatality ratio with open cases

### Comparison with other packages

How epidisttree compares with epidist, chronofix and cfrnow on the same
line lists.

- [epidisttree and
  chronofix](https://epidisttree.epinowcast.org/articles/chronofix.md):

  How epidisttree compares with chronofix: what the two share, where
  they differ, and what each choice costs

- [epidisttree and the epinowcast
  ecosystem](https://epidisttree.epinowcast.org/articles/ecosystem.md):

  How epidisttree relates to the epidist models and what it uses from
  primarycensored, epidist, brms, epinowcast and EpiNow2

- [epidisttree and chronofix on 30 simulated line lists per
  size](https://epidisttree.epinowcast.org/articles/chronofix-study.md):

  Bias, interval coverage and speed of epidisttree and chronofix over
  repeated simulations of 100, 300 and 1000 people

- [epidisttree and cfrnow: the case fatality ratio and its
  delays](https://epidisttree.epinowcast.org/articles/cfrnow.md):

  cfrnow and epidisttree on a simulated outbreak with deaths and
  recoveries, as outcomes become known, with and without missing and
  wrong dates

### Case studies

Worked fits to line lists with real data.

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

- [Epidemic phase and the root-date
  prior](https://epidisttree.epinowcast.org/articles/growth-rates.md):

  How the prior on the date of the first event biases imputed dates and
  delays when incidence grows or declines

- [Missing and wrong
  dates](https://epidisttree.epinowcast.org/articles/missing-and-wrong-dates.md):

  How to model missing dates and wrong dates, and when a simpler model
  biases the delays

- [Dates known to a range of
  days](https://epidisttree.epinowcast.org/articles/interval-dates.md):

  How to model events recorded only to a week or another range of days,
  and what collapsing the range to one day costs

- [Events shared by several
  delays](https://epidisttree.epinowcast.org/articles/shared-events.md):

  When an unrecorded event between two records biases the delay spread,
  and when to set quad_nodes to 5

- [Real-time delays: adjusting for right censoring, truncation and last
  contact](https://epidisttree.epinowcast.org/articles/real-time.md):

  How fits to the line list available on a date recover the delays of a
  retrospective fit to the same people, with and without the right
  censoring, truncation and last contact adjustments, in a simulated
  outbreak
