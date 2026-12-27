# Default priors of each delay, from `epidist`

Takes
[`epidist::epidist_family_prior()`](https://epidist.epinowcast.org/reference/epidist_family_prior.html)
for each delay's family and renames its parameters to the delay's.
Parameters it gives no prior take the defaults in
[`.edt_priors()`](https://epidisttree.epinowcast.org/reference/dot-edt_priors.md).

## Usage

``` r
.edt_delay_priors(delays)
```

## Arguments

- delays:

  An `epidisttree_delays` object.

## Value

A `brmsprior`.
