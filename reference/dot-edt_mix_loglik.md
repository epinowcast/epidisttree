# Mixture likelihood of an individual with several possible pathways

The likelihood of one row given that its pathway is one of `set`, with
pathway probabilities `exp(lpp)`. Each possible pathway has its own
parameters, as with a covariate derived from the pathway. The numerator
sums the unnormalised likelihood of each possible pathway, weighted by
its probability. The denominator is the probability of being in the line
list, averaged over every pathway, so the pathway is a categorical
outcome of the model.

## Usage

``` r
.edt_mix_loglik(rows, set, lpp)
```

## Arguments

- rows:

  The individual's row under each pathway of the model, each from
  [`.edt_row()`](https://epidisttree.epinowcast.org/reference/dot-edt_row.md).

- set:

  Indices of the individual's possible pathways.

- lpp:

  Log probability of each pathway, one per pathway of the model, or a
  draw by pathway matrix.

## Value

The log-likelihood per draw.
