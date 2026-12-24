# Package index

## Data preparation

### Delays

Functions for specifying the delays between events

- [`as_epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/as_epidisttree_delays.md)
  :

  Convert a `chronofix` delay map to `epidisttree` delays

- [`epidisttree_delays()`](https://epidisttree.epinowcast.org/reference/epidisttree_delays.md)
  : Specify the delays between events in a line list

## Models

### epidisttree model

Preparing a line list for the model, and the model’s methods for the
`epidist` generics

- [`as_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_latent_model.md)
  : Prepare a line list for the latent time model

- [`as_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/as_epidist_tree_model.md)
  :

  Prepare a multi-event line list for the `epidisttree` model

- [`assert_epidist(`*`<epidist_tree_model>`*`)`](https://epidisttree.epinowcast.org/reference/assert_epidist.epidist_tree_model.md)
  :

  Check an `epidist_tree_model` object

- [`epidist_family_model(`*`<epidist_tree_model>`*`)`](https://epidisttree.epinowcast.org/reference/epidist_family_model.epidist_tree_model.md)
  [`epidist_family_model(`*`<epidist_tree_latent_model>`*`)`](https://epidisttree.epinowcast.org/reference/epidist_family_model.epidist_tree_model.md)
  :

  Create the model-specific component of the `epidisttree` custom family

- [`epidist_fit_args(`*`<epidist_tree_model>`*`)`](https://epidisttree.epinowcast.org/reference/epidist_fit_args.epidist_tree_model.md)
  [`epidist_fit_args(`*`<epidist_tree_latent_model>`*`)`](https://epidisttree.epinowcast.org/reference/epidist_fit_args.epidist_tree_model.md)
  :

  Default initial values for a `epidisttree` fit

- [`epidist_formula_model(`*`<epidist_tree_model>`*`)`](https://epidisttree.epinowcast.org/reference/epidist_formula_model.epidist_tree_model.md)
  :

  Define the model-specific component of the `epidisttree` custom
  formula

- [`epidist_model_prior(`*`<epidist_tree_model>`*`)`](https://epidisttree.epinowcast.org/reference/epidist_model_prior.epidist_tree_model.md)
  :

  Default priors for the `epidisttree` model

- [`epidist_newdata(`*`<epidist_tree_model>`*`)`](https://epidisttree.epinowcast.org/reference/epidist_newdata.epidist_tree_model.md)
  :

  Build `newdata` for the `epidisttree` model

- [`epidist_stancode(`*`<epidist_tree_latent_model>`*`)`](https://epidisttree.epinowcast.org/reference/epidist_stancode.epidist_tree_model.md)
  [`epidist_stancode(`*`<epidist_tree_model>`*`)`](https://epidisttree.epinowcast.org/reference/epidist_stancode.epidist_tree_model.md)
  :

  The `epidisttree` likelihood as Stan code for `brms`

- [`epidist_transform_data_model(`*`<epidist_tree_latent_model>`*`)`](https://epidisttree.epinowcast.org/reference/epidist_transform_data_model.epidist_tree_model.md)
  [`epidist_transform_data_model(`*`<epidist_tree_model>`*`)`](https://epidisttree.epinowcast.org/reference/epidist_transform_data_model.epidist_tree_model.md)
  :

  Transform data for the `epidisttree` model

- [`kfold(`*`<epidist_fit>`*`)`](https://epidisttree.epinowcast.org/reference/epidisttree-kfold.md)
  [`reloo(`*`<epidist_fit>`*`)`](https://epidisttree.epinowcast.org/reference/epidisttree-kfold.md)
  : Leave people out and refit

- [`loo(`*`<epidist_fit>`*`)`](https://epidisttree.epinowcast.org/reference/epidisttree-loo.md)
  [`waic(`*`<epidist_fit>`*`)`](https://epidisttree.epinowcast.org/reference/epidisttree-loo.md)
  [`loo_moment_match(`*`<epidist_fit>`*`)`](https://epidisttree.epinowcast.org/reference/epidisttree-loo.md)
  [`loo_model_weights(`*`<epidist_fit>`*`)`](https://epidisttree.epinowcast.org/reference/epidisttree-loo.md)
  : Compare fits by leaving out one person at a time

- [`epidisttree-model`](https://epidisttree.epinowcast.org/reference/epidisttree-model.md)
  :

  The `epidisttree` model as an `epidist` model type

- [`is_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_latent_model.md)
  :

  Check if an object is an `epidist_tree_latent_model`

- [`is_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/is_epidist_tree_model.md)
  :

  Check if an object is an `epidist_tree_model`

- [`new_epidist_tree_latent_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_latent_model.md)
  :

  Class constructor for `epidist_tree_latent_model` objects

- [`new_epidist_tree_model()`](https://epidisttree.epinowcast.org/reference/new_epidist_tree_model.md)
  :

  Class constructor for `epidist_tree_model` objects

- [`summary(`*`<epidist_fit>`*`)`](https://epidisttree.epinowcast.org/reference/summary.epidist_fit.md)
  : Summarise a fit

## Model fitting

### Postprocess

Posterior draws in `tidybayes` format, corrected dates and the corrected
line list

- [`epidist_delay_family(`*`<epidisttree_family>`*`)`](https://epidisttree.epinowcast.org/reference/epidist_delay_family.epidisttree_family.md)
  :

  The delay family of the first delay of a `epidisttree` fit

- [`epidisttree_check_fit()`](https://epidisttree.epinowcast.org/reference/epidisttree_check_fit.md)
  : Check a fit for a chain that treats every date as wrong

- [`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md)
  : Posterior draws of the true dates of each individual

- [`` `[`( ``*`<epidisttree_delay_draws>`*`)`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md)
  [`` `names<-`( ``*`<epidisttree_delay_draws>`*`)`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md)
  [`dplyr_reconstruct(`*`<epidisttree_delay_draws>`*`)`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md)
  [`dplyr_row_slice(`*`<epidisttree_delay_draws>`*`)`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md)
  [`dplyr_col_modify(`*`<epidisttree_delay_draws>`*`)`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md)
  [`group_by(`*`<epidisttree_delay_draws>`*`)`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md)
  [`ungroup(`*`<epidisttree_delay_draws>`*`)`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_draws.md)
  :

  Keep the `epidisttree_delay_draws` class through `dplyr` verbs

- [`epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md)
  [`add_epidisttree_delay_parameter_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_parameter_draws.md)
  : Posterior draws of each delay's parameters

- [`epidisttree_delay_summary_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_delay_summary_draws.md)
  : Posterior draws of each delay, summarised

- [`epidisttree_pathway_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_pathway_draws.md)
  : Posterior draws of the pathway probabilities

- [`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md)
  : Posterior predictive draws of the recorded dates

- [`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md)
  : Posterior draws of the error and missingness probabilities

- [`epidisttree_projected_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_projected_draws.md)
  : Posterior draws of the line list once more dates are reported

- [`epidisttree_root_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_root_draws.md)
  : Posterior draws of the root curve

- [`epidisttree_summarise_dates()`](https://epidisttree.epinowcast.org/reference/epidisttree_summarise_dates.md)
  : Summarise draws of the true dates

## Plotting

### Plotting

Functions for plotting the delays, probabilities and corrected dates

- [`plot(`*`<epidisttree_delay_draws>`*`)`](https://epidisttree.epinowcast.org/reference/plot.epidisttree_delay_draws.md)
  [`autoplot(`*`<epidisttree_delay_draws>`*`)`](https://epidisttree.epinowcast.org/reference/plot.epidisttree_delay_draws.md)
  : Plot posterior delay draws
- [`plot_epidisttree_dates()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_dates.md)
  : Plot corrected dates against recorded dates
- [`plot_epidisttree_events()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_events.md)
  : Plot the recorded dates of each individual
- [`plot_epidisttree_probs()`](https://epidisttree.epinowcast.org/reference/plot_epidisttree_probs.md)
  : Plot the error and missingness probabilities

## Model specification

### Family

Functions for specifying the delay and error families

- [`epidisttree_family()`](https://epidisttree.epinowcast.org/reference/epidisttree_family.md)
  : Choose the families of the delays and of wrong dates

## Simulation and Data

### Simulation

Tools for simulating line lists

- [`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md)
  : Simulate a multi-event line list with errors, missingness, censoring
  and truncation
