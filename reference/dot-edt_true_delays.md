# True mean and standard deviation of each simulated delay

A delay given by its parameters takes the moments they imply, from
[`epidist::add_summaries()`](https://epidist.epinowcast.org/reference/add_summaries.html).
An exponential delay's standard deviation is its mean.

## Usage

``` r
.edt_true_delays(delays, mean, sd, dpars)
```

## Arguments

- delays:

  An `epidisttree_delays` object with families.

- mean, sd, dpars:

  Output of
  [`.edt_check_delay_moments()`](https://epidisttree.epinowcast.org/reference/dot-edt_check_delay_moments.md).

## Value

A data frame with one row per delay and columns `delay`,
`delay_pathways`, `mean` and `sd`.
