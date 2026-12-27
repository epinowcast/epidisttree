# Pointwise log-likelihood and posterior predictions of an `epidisttree` fit

The `log_lik` and `posterior_predict` methods of the `epidisttree`
custom family, used by
[`brms::log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html),
[`loo::loo()`](https://mc-stan.org/loo/reference/loo.html),
[`brms::posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
and
[`brms::pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html).

## Usage

``` r
.edt_log_lik(i, prep, ...)

.edt_posterior_predict(i, prep, ...)
```

## Arguments

- i:

  Row of the fitted data.

- prep:

  A `brmsprep` object.

- ...:

  Unused.

## Value

A vector with one value per draw.

## Details

Rows of the fitted data are unique patterns of recorded dates and
covariates, and `n` is the number of individuals sharing each pattern.
As in `epidist`, the log-likelihood of a row is that of one individual
times `n`, so the row log-likelihoods sum to the log-likelihood the
model is fitted to.
[`loo::loo()`](https://mc-stan.org/loo/reference/loo.html) of a fit has
one value for each person (see
[epidisttree-loo](https://epidisttree.epinowcast.org/reference/epidisttree-loo.md)).
The log-likelihood comes from the Stan likelihood of the fit where it
can be run (see
[`.edt_stan_log_lik()`](https://epidisttree.epinowcast.org/reference/dot-edt_stan_log_lik.md)),
and otherwise from
[`.edt_upward()`](https://epidisttree.epinowcast.org/reference/dot-edt_upward.md),
the R version of it.

The response of the model is the number of dates recorded for an
individual, so `posterior_predict` replicates it for one individual of
each pattern. A row with more than one possible pathway takes a pathway
for each draw from its posterior, as in
[`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md),
and its log-likelihood is the mixture over its possible pathways (see
[`.edt_mix_loglik()`](https://epidisttree.epinowcast.org/reference/dot-edt_mix_loglik.md)).
For each draw the true date of the root event is drawn from its
posterior given the recorded dates. The later true dates are then
simulated forward from the delays, as in
[`simulate_epidisttree()`](https://epidisttree.epinowcast.org/reference/simulate_epidisttree.md).
An event is recorded if it has happened by the observation time and is
not missing, which has probability `1 - pmiss`, or as in
[`epidisttree_predicted_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_predicted_draws.md)
when `pmiss` is fixed without censoring. As the likelihood is
conditioned on at least one recorded date, so are the replicates.
