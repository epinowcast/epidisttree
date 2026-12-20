# The Stan program and data that give the row log-likelihoods

The data block declares each variable the likelihood is called with,
from the family's `vars`, with its dimensions as data so the program
does not depend on the size of the data. A distributional parameter a
formula fixes is one value. The others are one row per draw.

## Usage

``` r
.edt_log_lik_program(prep, lpmf)
```

## Arguments

- prep:

  A `brmsprep` object.

- lpmf:

  The Stan code of the likelihood.

## Value

A list with the Stan code `code`, the fixed data `data`, and the draws
by rows matrices `draws`.
