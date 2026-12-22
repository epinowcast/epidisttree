# True error and missingness probabilities of each simulated event

True error and missingness probabilities of each simulated event

## Usage

``` r
.edt_true_probs(events, perror, pmiss, kinds, errorscale, errorsd, errortheta)
```

## Arguments

- events:

  Event names.

- perror, pmiss:

  One probability per event.

- kinds:

  Error families.

- errorscale, errorsd:

  Kernel scales, kept for the kernels in `kinds`.

- errortheta:

  One weight per error family, kept for a mixture.

## Value

A data frame with one row per event and the columns of
[`epidisttree_prob_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_prob_draws.md)
from `event` on.
