# Changelog

## epidisttree 0.1.0

This is the first release of `epidisttree`. It estimates the delays
between linked events in an outbreak line list, such as onset to
hospital admission to death. It allows for dates that are wrong, missing
or not yet reported, so it can be used during an outbreak.

It draws on [Knock and Nash
(2026)](https://github.com/epic-ic/chronofix), [Ward et
al. (2022)](https://doi.org/10.1136/bmj-2022-073153), [Funk
(2026)](https://github.com/epiforecasts/cfrnow), [Funk and Abbott
(2026)](https://github.com/epiforecasts/andv-linelist-analysis) and
[Abbott (2026)](https://github.com/EpiAware/ComposedDistributions.jl).

With `epidisttree` you can:

- fit delays across linked events when some dates are missing or wrong.
- adjust for events that have not been reported yet.
- use dates known only to a week or another range.
- follow people to a last contact date, after which nothing is recorded.
- add covariates and random effects to any delay and to the
  probabilities of missing and wrong dates.
- get corrected dates for each person.
- nowcast the line list, with the events still to be reported for each
  person already in it.
- choose between a marginal model and a latent model.

On simulated line lists of 100 to 1000 people it samples faster than
`chronofix`, as the [simulation
study](https://epidisttree.epinowcast.org/articles/chronofix-study.html)
shows.

`epidisttree` is an [`epidist`](https://epidist.epinowcast.org/) model,
so it follows `epidist` for priors, families, post-processing and plots.
It builds on [`chronofix`](https://epic-ic.github.io/chronofix/), and
the
[comparison](https://epidisttree.epinowcast.org/articles/chronofix.html)
sets out where each does better.

Start with the [getting started
article](https://epidisttree.epinowcast.org/articles/epidisttree.html)
and the [model
article](https://epidisttree.epinowcast.org/articles/model.html). The
[real-time](https://epidisttree.epinowcast.org/articles/real-time.html)
and [Ebola](https://epidisttree.epinowcast.org/articles/ebola.html)
articles show fits to line lists cut during an outbreak and to real
data.
