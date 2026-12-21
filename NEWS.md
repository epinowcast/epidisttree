# epidisttree 0.1.0

This is the first release of `epidisttree`.
`epidisttree` extends [`epidist`](https://epidist.epinowcast.org/) with a `brms` family that estimates the delays between linked events in a line list.
The events of each person follow a tree of pathways, such as onset to hospital admission to death.
The model allows for recorded dates that are wrong, dates that are missing and events that have not happened yet.
It can be used during an outbreak, as it corrects for right censoring and right truncation.

It draws on [Knock and Nash (2026)](https://github.com/epic-ic/chronofix), [Ward et al. (2022)](https://doi.org/10.1136/bmj-2022-073153), [Funk (2026)](https://github.com/epiforecasts/cfrnow), [Funk and Abbott (2026)](https://github.com/epiforecasts/andv-linelist-analysis) and [Abbott (2026)](https://github.com/EpiAware/ComposedDistributions.jl).

## Models

- Start with the [getting started article](https://epidisttree.epinowcast.org/articles/epidisttree.html) and the [model article](https://epidisttree.epinowcast.org/articles/model.html).
  The [real-time](https://epidisttree.epinowcast.org/articles/real-time.html) and [Ebola](https://epidisttree.epinowcast.org/articles/ebola.html) articles show fits to line lists cut during an outbreak and to real data.
- `as_epidist_tree_model()` is the default model.
  It sums the time of each event within its day out of the likelihood, so the true dates are not sampled.
- `as_epidist_tree_latent_model()` gives every event of every person a time as a parameter, whether its date is recorded or not.
  The only sum in a row's density is over whether each date is right or wrong, and whether each unrecorded event was missed or has not happened yet.
  It takes pathways, entry events, last contact dates, dates known to a range, error kernels (Laplace, normal and mixtures) and generalised gamma delays.
  It fits without threading and without covariates derived from the pathway.
  `log_lik()` and `loo()` work on a fit, but `posterior_predict()` and `posterior_epred()` do not yet.
  `epidisttree_date_draws()`, `epidisttree_predicted_draws()`, `epidisttree_prob_draws()` and `epidisttree_delay_parameter_draws()` work on a fit.
  They draw from the parameters of the fit through the R likelihood, not from the sampled times.
- `quad_nodes` sets how many Gauss-Legendre nodes integrate the time within its day of an unrecorded event shared by two delays.
  The default of 1 uses daily delays.
  Five nodes remove the downward bias in the delay standard deviations that daily delays give when such events are common.
- Every delay, the error probability, the missingness probability and the pathway probabilities take a `brms` formula, including smooths and random effects.
- Priors, posterior predictive checks, `loo()` and the other tools of `brms` work on a fit.
- Delays follow any family that `epidist` and [`primarycensored`](https://primarycensored.epinowcast.org/) support, such as lognormal, gamma, Weibull and generalised gamma.
  Each delay can have its own family.

## Data

- `epidisttree_delays()` describes the tree of events, with one delay for each parent and child.
  `as_epidisttree_delays()` converts a `chronofix` delay map.
- A row can have one pathway or several possible pathways, given as a list-column or `NA` in `pathway`.
  Recorded events narrow the possible pathways.
  A row with several possibilities mixes over them with pathway probabilities, which `epidisttree_pathway_draws()` returns.
- A covariate derived from the pathway, such as the outcome, can enter any formula.
  Such a fit runs without within-chain threading.
  A pathway with no known row takes its value from its name when two or more pathways have values and one word of the names, counted from the start or the end, matches them all.
  The outcome of `community-alive` is then `alive`, as the outcome of `hospital-alive` is.
- `obs_date` is the date a line list was extracted, or a column of dates for each row.
  Events after it are not yet recorded.
  `obs_date = Inf` means nothing is censored or truncated.
- `entry` names the event that puts a person in the line list, for line lists defined by an event such as hospital admission.
- `last_contact` names a column of the last date each person's events can be recorded.
  Events can still happen after it but are not recorded, so an unrecorded event after it is censored, whether or not it happened.
  A recorded date after it, except the entry event's, is an error.
  A wrong record of an event other than the entry event is a record of an event on or before it, and its date is a day up to it ([#692](https://github.com/epinowcast/epidisttree/issues/692)).
- `upper` names the column of the last day of a date known only to a range, such as an onset recorded as a week.
- Wrong dates fall uniformly over the root window by default.
  `epidisttree_family()` sets an error family instead, a Laplace or normal kernel near the true date or a mixture of these as in `brms::mixture()`.
  A kernel's range is set from the prior on its scale.
- The first event of each person follows a smooth curve over time, `lroot ~ s(root_day, k = 4)` by default.
  The formula takes any term `brms` allows for a distributional parameter.
  `primary` can instead be `"uniform"` or `"expgrowth"`, and `root_curve` takes a fixed curve, for example from `epinowcast` or `EpiNow2`.
- The missingness probability leaves the model when no row is censored, unless the formula names it.
  Each event can have its own error and missingness probability through an offset such as `pmissdeath ~ 1`.
- `max_delay` is set for each delay from its recorded delays by default.
  It is `obs_time_threshold` times their 95th percentile, plus one.
  Wrong dates and rows still waiting for a later date are allowed for.
- `simulate_epidisttree()` simulates line lists from the model, for any delay family.

## Post-processing

- `epidisttree_delay_parameter_draws()` and `epidisttree_delay_summary_draws()` return delay draws, as `epidist` does.
- `epidisttree_prob_draws()` returns the error and missingness probabilities, kernel scales and mixing weights.
- `epidisttree_date_draws()` returns the true dates as draws, with one row per person, event and draw.
  Each draw is an imputed line list.
  Summaries are taken afterwards, for example with `dplyr::summarise()` or `tidybayes::median_qi()`.
- `epidisttree_predicted_draws()` returns posterior predictive draws of the recorded dates.
- `epidisttree_projected_draws()` projects the line list to a later `obs_date`, as a nowcast at the level of individuals.
  It reports the events still to come for people already in the line list, from the fitted delays, missingness and errors.
  It does not add people who are not yet in the line list.
- Draws are tibbles and take `object`, `newdata` and `ndraws`, as in `epidist`.
- `plot_epidisttree_dates()`, `plot_epidisttree_events()` and `plot_epidisttree_probs()` plot corrected and recorded dates and the probabilities.
- `log_lik()`, `loo()`, `posterior_predict()` and `posterior_epred()` work on a fit of the default model.
  The latent model takes `log_lik()` and `loo()` only.
  `log_lik()` runs the Stan likelihood of the fit, compiled once and cached, and falls back to the R likelihood.
- `epidisttree_check_fit()` warns when a chain treats every date as wrong.
  Fits warn when a delay has mass beyond its `max_delay`.

## Speed

- A sampler with a dense metric is the default for models with at most 50 sampled parameters, with `adapt_delta` of 0.9 unless it is given.
- Trees of depth one or two in which each inner event has one child use a closed-form likelihood.
- Messages are computed once for each stratum and shared between rows that differ only in other dates.
- Fits use within-chain threading through `brms`, with the `rstan` or `cmdstanr` backend.

## Relation to other packages

- `epidisttree` is an `epidist` model type, so it follows the names, priors, post-processing and plots of `epidist`.
- It takes the double censored delay distributions from `primarycensored`.
- Compared with `chronofix`, it sums out the true dates rather than sampling them, so fits are faster.
  The [chronofix study](https://epidisttree.epinowcast.org/articles/chronofix-study.html) compares the two on simulated line lists.
  It gives the first event a smooth curve over time, takes covariates and random effects on every parameter, and corrects for events that have not happened by the observation date.

`chronofix` does better in three ways.
It models the true, wrong and missing dates of a person jointly, so each date is checked against all the others.
Its true times are continuous, so it has no daily approximation within a chain of delays.
It returns a corrected line list that field teams can use.

See [epidisttree and chronofix](https://epidisttree.epinowcast.org/articles/chronofix.html) for how the two compare, including where `chronofix` does better.
