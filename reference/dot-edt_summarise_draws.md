# Summarise the draws of the true dates

Gives the posterior probability that each recorded date is wrong, the
probability the event has happened by the observation time, the
posterior median and 95% interval of the true date and a status. The
true date of an unrecorded event is summarised over the draws in which
it has happened by the observation time, so an imputed date is never
after it.

## Usage

``` r
.edt_summarise_draws(draws, obs_date = NULL, thresholds = c(0.05, 0.5, 0.95))
```

## Arguments

- draws:

  Output of
  [`epidisttree_date_draws()`](https://epidisttree.epinowcast.org/reference/epidisttree_date_draws.md).

- obs_date:

  Observation time, or `NULL` if every event has happened.

- thresholds:

  Posterior error probabilities above which a recorded date is a
  possible, likely and highly likely error.

## Value

A `tibble` with one row per individual and event, with `.row`, `id`,
`pathway`, `event`, `recorded`, `p_error`, `p_happened`, `estimate`,
`lower`, `upper` and `status`.
