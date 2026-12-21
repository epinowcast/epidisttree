# Changelog

## epidisttree 0.1.0

This is the first version of `epidisttree`. It estimates the delays
between events in an outbreak line list while allowing for dates that
are wrong, missing or not yet recorded.

`epidisttree` links the true event dates of each row by delays on a
tree, and lets each recorded date be wrong or missing. It draws on
[Knock and Nash (2026)](https://github.com/epic-ic/chronofix), [Ward et
al. (2022)](https://doi.org/10.1136/bmj-2022-073153), [Funk
(2026)](https://github.com/epiforecasts/cfrnow), [Funk and Abbott
(2026)](https://github.com/epiforecasts/andv-linelist-analysis) and
[Abbott (2026)](https://github.com/EpiAware/ComposedDistributions.jl).
Compared with `chronofix`, it:

- gives the date of each person’s first event a smooth curve over time
  rather than a flat prior, which reduces bias in the imputed dates when
  cases are growing or falling
  ([\#89](https://github.com/epinowcast/epidisttree/pull/89)).
- uses `lroot ~ s(root_day, k = 4)` as the default root curve, so a
  window needs four days for a curve and shorter windows use a flat
  prior ([\#371](https://github.com/epinowcast/epidisttree/issues/371)).
- takes any `brms` term in the root curve’s formula `lroot`, such as
  [`gp()`](https://paulbuerkner.com/brms/reference/gp.html),
  [`t2()`](https://paulbuerkner.com/brms/reference/s.html),
  [`poly()`](https://rdrr.io/r/stats/poly.html) or random effects.
  Covariates such as `s(root_day, by = site)` give one curve per value
  ([\#391](https://github.com/epinowcast/epidisttree/pull/391)).
- takes the default rows of the draws functions and the fit check from
  the rows with individuals when a parameter uses a covariate derived
  from the pathway. They then hold no combination of covariates that no
  pathway gives, such as the outcome of one pathway with the place of
  another
  ([\#472](https://github.com/epinowcast/epidisttree/issues/472)).
- keeps the possible pathways of each row in the data of a fit, so the
  date and predicted draws of a fit sample each open row’s pathway from
  all of its possible pathways
  ([\#699](https://github.com/epinowcast/epidisttree/issues/699)).
- finds a covariate derived from the pathway even when its value is
  unknown for some row with a known pathway. That row takes its
  pathway’s value, so the other rows of an open individual use the right
  covariate and no individual is dropped
  ([\#493](https://github.com/epinowcast/epidisttree/issues/493)).
- stops, naming the covariate and the number of individuals, when a
  formula covariate is missing for some row, as `brms` would drop those
  rows without a message
  ([\#688](https://github.com/epinowcast/epidisttree/issues/688)).
- warns when a missingness parameter uses a covariate derived from the
  pathway that some open rows do not know, as the data then inform only
  an average of the missingness over those rows’ possible pathways
  ([\#471](https://github.com/epinowcast/epidisttree/issues/471)).
- leaves rows with no individuals, the root curve’s window rows and each
  individual’s other pathway rows, out of
  [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html),
  [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html),
  [`loo()`](https://mc-stan.org/loo/reference/loo.html) and
  [`pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html),
  so they see only the data
  ([\#438](https://github.com/epinowcast/epidisttree/pull/438)).
- computes the message of each child of the root once per stratum and
  shares it between patterns that differ only in other dates, which cuts
  the work for line lists with many distinct patterns. This covers rows
  near their observation time, rows with kernel errors, pathways of any
  depth and rows whose unrecorded shared events are integrated over
  quadrature nodes
  ([\#548](https://github.com/epinowcast/epidisttree/pull/548),
  [\#558](https://github.com/epinowcast/epidisttree/pull/558),
  [\#562](https://github.com/epinowcast/epidisttree/pull/562),
  [\#571](https://github.com/epinowcast/epidisttree/pull/571)).
- samples with a dense metric, `metric = "dense_e"`, when the model has
  at most 50 sampled parameters, as the parameters are correlated and
  the last window of the default warm-up has 500 draws to estimate it
  from. It sets `adapt_delta` to 0.9 with it when the user gave none. A
  larger model keeps the diagonal metric and says how to change it, the
  latent time model keeps the diagonal metric, and a `metric` or
  `adapt_delta` the user gives is kept
  ([\#660](https://github.com/epinowcast/epidisttree/pull/660)).
- takes a date known only to a range of days, such as an onset recorded
  as a week, through the `upper` argument of
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
  which names the column of each range’s last day. The range’s evidence
  spreads over its days, weighted by the delays and the root prior, so
  the likelihood needs no choice of a single date
  ([\#647](https://github.com/epinowcast/epidisttree/issues/647)).
- sums out the true dates rather than sampling them, so fits are faster
  and the gap grows with the size of the line list
  ([\#64](https://github.com/epinowcast/epidisttree/pull/64)).
- is an [`epidist`](https://epidist.epinowcast.org/) model type fitted
  with `brms`, so every delay, the error probability and the missingness
  probability take a formula, including smooths and random effects.
- lets each event have its own error and missingness probability through
  an offset such as `pmissdeath ~ 1`, which is fixed at 0 unless the
  formula names it
  ([\#272](https://github.com/epinowcast/epidisttree/pull/272)).
- corrects for events that have not happened by the observation date, so
  it can be used during an outbreak
  ([\#71](https://github.com/epinowcast/epidisttree/pull/71)).
- gives a row that no parameter value can explain a log-likelihood of
  `-Inf` in Stan as in R, rather than about -690
  ([\#424](https://github.com/epinowcast/epidisttree/issues/424)).
- leaves the missingness probability out of the model when no row is
  censored, unless the formula names it or one of its offsets
  ([\#336](https://github.com/epinowcast/epidisttree/pull/336)).
- chooses where a wrong date falls with an error family, which is
  uniform over the window by default, a Laplace or normal kernel near
  the true date, or a mixture of these as in
  [`brms::mixture()`](https://paulbuerkner.com/brms/reference/mixture.html)
  ([\#288](https://github.com/epinowcast/epidisttree/pull/288)).
- sets how far an error kernel extends from the prior on its scale that
  the fit uses, which is 27 days for `"laplace"` and 18 for `"normal"`
  under the default priors. It warns when the posterior needs a longer
  range ([\#383](https://github.com/epinowcast/epidisttree/pull/383)).
- stops before fitting when an error family has no uniform component and
  some individuals could only be explained by a wrong date beyond the
  kernel’s range. It names how many individuals, the range and the
  remedies, which are a wider prior on the kernel’s scale or a mixture
  with uniform errors
  ([\#470](https://github.com/epinowcast/epidisttree/pull/470)).
- returns the error and missingness probabilities, kernel scales and
  mixing weights from
  [`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md)
  as a tibble with one row per draw and event, and plots them with
  [`plot_epidisttree_probs()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_probs.md)
  ([\#335](https://github.com/epinowcast/epidisttree/pull/335),
  [\#362](https://github.com/epinowcast/epidisttree/pull/362)).
- `epidisttree_family("gengamma")` returns the gengamma family. Before,
  it gave a plain list that `epidist` rejected
  ([\#430](https://github.com/epinowcast/epidisttree/pull/430)).
- supports any delay family that `epidist` and
  [`primarycensored`](https://primarycensored.epinowcast.org/) support,
  such as lognormal, gamma and Weibull, with a different family for each
  delay if needed
  ([\#97](https://github.com/epinowcast/epidisttree/pull/97)).
- works with the `brms` ecosystem, so priors, posterior predictive
  checks, model comparison with `loo` and the other inference algorithms
  of `cmdstanr` are all available.
- returns draws and plots in the style of `epidist` and `tidybayes`,
  including posterior predictive draws of the recorded dates
  ([\#72](https://github.com/epinowcast/epidisttree/pull/72)).
- returns delay draws from
  [`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md)
  and
  [`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md),
  which follow
  [`epidist::delay_parameter_draws()`](https://epidist.epinowcast.org/reference/delay_parameter_draws.html)
  and
  [`epidist::delay_summary_draws()`](https://epidist.epinowcast.org/reference/delay_summary_draws.html)
  ([\#323](https://github.com/epinowcast/epidisttree/pull/323)).
- takes the observation date as `obs_date` in
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
  [`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md),
  [`plot_epidisttree_dates()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_dates.md)
  and
  [`plot_epidisttree_events()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_events.md),
  as `epidist` names date arguments, and `obs_date = Inf` means nothing
  is censored or truncated
  ([\#340](https://github.com/epinowcast/epidisttree/pull/340),
  [\#367](https://github.com/epinowcast/epidisttree/pull/367)).
- returns tibbles from its post-processing functions, as `epidist` does
  ([\#340](https://github.com/epinowcast/epidisttree/pull/340)).
- adds
  [`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md),
  a latent time model, with a time for every event in each row as a
  parameter, so the only sum in a row density is over the two cases of
  each event (date right or wrong, event missed or not yet happened)
  ([\#667](https://github.com/epinowcast/epidisttree/pull/667)).
- computes
  [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html),
  and so [`loo()`](https://mc-stan.org/loo/reference/loo.html), with the
  Stan likelihood of the fit, compiled once for each version of the
  model code and cached with
  [`tools::R_user_dir()`](https://rdrr.io/r/tools/userdir.html). It is
  about 8 times faster than the R likelihood on a 1000 case Ebola fit
  and agrees with it to within 1e-8 for each row.
  [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
  and the date draws still use the R likelihood. Set
  `options(epidisttree.stan_log_lik = FALSE)` to use the R likelihood
  throughout, which
  [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html)
  also does when `cmdstanr` is missing, the Stan program does not
  compile or the model is latent.
- sums the messages from a leaf event to its parent without looping over
  the lags when the leaf’s evidence is a floor with a few spikes, as a
  recorded or missing leaf’s is.
  [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html)
  and
  [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
  are about 2.5 times faster on a 1000 case Ebola fit, and agree with
  the lag by lag sum to rounding error.
- takes the pathway probabilities and `pmiss` a formula fixes as fixed
  in
  [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html),
  [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
  and the date draws of a fit. They were treated as free whenever a fit
  had more than one draw, so
  [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html)
  mixed over pathways and differed from the likelihood of the fit by a
  constant for each pathway.
- supports `loo(fit, moment_match = TRUE)` with the `cmdstanr` backend,
  which failed because the empty `primary_params` was a parameter
  ([\#403](https://github.com/epinowcast/epidisttree/issues/403)).
- starts a fit whose formula fixes `perror` and `pmiss` and names no
  offset, which stopped with a length error when making its initial
  values.
- builds the delay pmfs of
  [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html),
  [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
  and
  [`posterior_epred()`](https://mc-stan.org/rstantools/reference/posterior_epred.html)
  once for each set of rows with the same parameters, so they are faster
  when parameters vary by row, and seeded draws no longer depend on
  earlier calls
  ([\#432](https://github.com/epinowcast/epidisttree/pull/432)).
- has no `epidisttree_linelist()`, as each draw of
  [`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md)
  is an imputed line list. Pivot the date draws wide to get the line
  lists, and summarise after
  ([\#501](https://github.com/epinowcast/epidisttree/pull/501)).
- takes `object`, `newdata`, `ndraws` and `...` in
  [`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md),
  [`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md)
  and
  [`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md),
  as `epidist`’s post-processing does, using the fitted data with one
  row per individual by default
  ([\#388](https://github.com/epinowcast/epidisttree/pull/388)).
- puts `.row`, `.chain`, `.iteration` and `.draw` together in its draws,
  and names the individual `id` in
  [`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md)
  and
  [`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md)
  ([\#388](https://github.com/epinowcast/epidisttree/pull/388)).
- always gives
  [`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md)
  a `pmiss` column, which holds the fixed value when the model fixes it
  ([\#388](https://github.com/epinowcast/epidisttree/pull/388)).
- returns a tibble with the `epidist_data` class from
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
  and
  [`new_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_model.md)
  keeps the classes it is given, as `epidist`’s constructors do
  ([\#388](https://github.com/epinowcast/epidisttree/pull/388)).
- supports
  [`brms::posterior_epred()`](https://mc-stan.org/rstantools/reference/posterior_epred.html)
  and [`fitted()`](https://rdrr.io/r/stats/fitted.values.html), which
  give the expected number of recorded dates of each row, exactly and
  also for rows with an entry event
  ([\#388](https://github.com/epinowcast/epidisttree/pull/388),
  [\#420](https://github.com/epinowcast/epidisttree/issues/420)).
- takes `newdata` first in
  [`add_epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md),
  as
  [`epidist::add_delay_parameter_draws()`](https://epidist.epinowcast.org/reference/delay_parameter_draws.html)
  does ([\#388](https://github.com/epinowcast/epidisttree/pull/388)).
- takes the parameters of a delay in `dpars` in
  [`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md),
  so any delay family that `epidist` supports can be simulated, such as
  [`epidist::gengamma()`](https://epidist.epinowcast.org/reference/gengamma.html),
  whose parameters the mean and standard deviation do not fix
  ([\#431](https://github.com/epinowcast/epidisttree/pull/431)).
- takes a fixed root curve through the `root_curve` argument of
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md),
  and `primary` takes `"curve"`, `"uniform"` or `"expgrowth"`
  ([\#325](https://github.com/epinowcast/epidisttree/pull/325)).
- has
  [`epidist_newdata()`](https://epidist.epinowcast.org/reference/epidist_newdata.html)
  and
  [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
  methods and an exported
  [`new_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_model.md),
  and
  [`plot_epidisttree_events()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_events.md)
  plots the recorded dates of each individual, as
  [`epidist::plot_events()`](https://epidist.epinowcast.org/reference/plot_events.html)
  does ([\#325](https://github.com/epinowcast/epidisttree/pull/325),
  [\#340](https://github.com/epinowcast/epidisttree/pull/340)).
- sets the default `max_delay` of each delay from its recorded delays,
  leaving out as many of its longest delays as there are negative ones
  before taking the 95th percentile, as wrong dates give both
  ([\#332](https://github.com/epinowcast/epidisttree/pull/332)).
- with a finite `obs_date`, takes the 95th percentile behind the default
  `max_delay` from a Kaplan-Meier estimate. The estimate counts rows
  still waiting for a delay’s later date as followed up to the
  observation date, so delays the observation date cuts short no longer
  cap it. It warns when too few delays are recorded or an entry event
  after the root cuts the delays up to it short
  ([\#455](https://github.com/epinowcast/epidisttree/pull/455)).
- matches named `pathway_probs` in
  [`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md)
  to the pathways by name
  ([\#366](https://github.com/epinowcast/epidisttree/pull/366)).
- starts the intercepts of `perror`, `pmiss` and their per-event offsets
  near their prior means, each chain at a different value, so a chain
  does not get stuck where every recorded date is wrong. An `init` given
  to
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  is kept ([\#387](https://github.com/epinowcast/epidisttree/pull/387)).
- puts a \\\text{Normal}(-3, 1)\\ prior on the intercept of the error
  probability on the logit scale, which gives a prior probability of
  0.001 that more than half of the recorded dates are wrong. It was
  \\\text{Normal}(-3, 1.5)\\, which gave 0.023. Fits with 5% and 15% of
  dates wrong show no bias in the error probability under either prior
  ([\#425](https://github.com/epinowcast/epidisttree/issues/425)).
- warns when any chain has a mean error probability above 0.9, the mode
  where every recorded date is wrong, from
  [`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.md)
  and every function that returns draws. The warning has class
  `epidisttree_wrong_mode`
  ([\#434](https://github.com/epinowcast/epidisttree/pull/434)).
- lets a row have several possible pathways, given as a list-column or
  `NA` in `pathway` and narrowed by its recorded events. Such a row
  mixes over its possible pathways, weighted by pathway probabilities
  `ppath<pathway>` that take `brms` formulas, and
  [`epidisttree_pathway_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_pathway_draws.md)
  returns them. A covariate derived from the pathway, such as the
  outcome, can enter any term of any parameter. Each individual then has
  a row for each pathway, and the model fits without threading
  ([\#375](https://github.com/epinowcast/epidisttree/pull/375)).
- takes each pathway’s own covariates when post-processing a fit whose
  parameters use a covariate derived from the pathway, in
  [`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md)
  and
  [`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md).
  Predicted draws give each draw’s sampled `pathway` in place of such
  covariates
  ([\#457](https://github.com/epinowcast/epidisttree/pull/457),
  [\#460](https://github.com/epinowcast/epidisttree/pull/460)).
- gives the true dates as draws only.
  [`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md)
  returns one row per individual, event and draw, and summaries such as
  the median, quantiles and probability of an error are taken
  afterwards, for example with
  [`dplyr::summarise()`](https://dplyr.tidyverse.org/reference/summarise.html)
  or
  [`tidybayes::median_qi()`](https://mjskay.github.io/ggdist/reference/point_interval.html).
  [`plot_epidisttree_dates()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_dates.md)
  takes these draws and has a `thresholds` argument for its error labels
  ([\#480](https://github.com/epinowcast/epidisttree/pull/480)).
- refits a fit with a row for each pathway without threading through
  [`update()`](https://rdrr.io/r/stats/update.html), as
  [`epidist::epidist()`](https://epidist.epinowcast.org/reference/epidist.html)
  fits it ([\#460](https://github.com/epinowcast/epidisttree/pull/460)).
- has
  [real-time](https://epidisttree.epinowcast.org/articles/real-time.html)
  and [Ebola
  real-time](https://epidisttree.epinowcast.org/articles/ebola-real-time.html)
  articles that cut a line list on dates, keep the people reported by
  each cut and compare real-time fits with a retrospective fit. The fits
  are with and without the adjustment, and the comparison includes the
  pathway, missingness and error probabilities
  ([\#523](https://github.com/epinowcast/epidisttree/pull/523)).
- documents `date_min` as the outbreak start when it is known, because
  the default root window starts before the first recorded date when
  some row has an unrecorded root.
- starts the default root window on the earliest day any row’s root can
  fall on, which is the earliest recorded root date or, for a row with
  an unrecorded root, its recorded dates less the longest path of
  maximum delays to them. The window is shorter, and results move
  slightly because it also sets the range of wrong dates.
- reports the start of the default root window when the model data are
  built.
- warns after a fit when a delay has more than 0.1% of its mass beyond
  its `max_delay` at the posterior median, as recorded delays that long
  are read as wrong dates. The warning names the row of the data where
  it is largest.
  [`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.md)
  gives the same warning.
- warns when the default `max_delay` of a delay comes from fewer than 20
  recorded delays, and suggests setting it. Under a growth or curve root
  prior it includes days before the outbreak
  ([\#538](https://github.com/epinowcast/epidisttree/issues/538)).
- errors when the main formula names a parameter of a later delay, such
  as `bf(muhosp ~ x)`, which would put `x` on the first delay’s `mu`.
  Use `bf(mu ~ 1) + lf(muhosp ~ x)`
  ([\#552](https://github.com/epinowcast/epidisttree/issues/552)).
- integrates the time within the day of an unrecorded event shared by
  several delays, when dates on at least two sides of it are recorded,
  at `quad_nodes` Gauss-Legendre nodes, which removes the downward bias
  in the delay sds that independent daily delays give
  ([\#503](https://github.com/epinowcast/epidisttree/issues/503)).
- takes a per-row last contact date, `last_contact`, for follow-up data.
  An unrecorded event after it is censored whether or not it happened,
  and entry into the line list is still truncated at `obs_date`
  ([\#368](https://github.com/epinowcast/epidisttree/issues/368)).
- follows each row to its last contact date when it sets the default
  `max_delay`, so rows still waiting for a date are censored where they
  were last seen and the default is no longer too short for follow-up
  data ([\#690](https://github.com/epinowcast/epidisttree/issues/690)).
- simulates each event once, as a continuous time that its date is the
  day of, so the delays into and out of a middle event share its time
  within the day
  ([\#528](https://github.com/epinowcast/epidisttree/issues/528)).
  [`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md)
  gives different draws for the same seed.

`chronofix` does better in three ways. It models the true, wrong and
missing dates of a person jointly, so each date is checked against all
the others. Its true times are continuous, so it has no daily
approximation within a chain of delays. It returns a corrected line list
that field teams can use.

See [epidisttree and
chronofix](https://epidisttree.epinowcast.org/articles/chronofix.html)
for how the two compare, including where `chronofix` does better.
