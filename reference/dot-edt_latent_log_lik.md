# Pointwise log-likelihood of a latent time model fit

The row likelihood of the model with the times within the day summed out
on `.edt_latent_log_nodes` nodes a day, so `loo` compares with that
model whatever the fit's `quad_nodes`.

## Usage

``` r
.edt_latent_log_lik(i, prep, ...)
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
