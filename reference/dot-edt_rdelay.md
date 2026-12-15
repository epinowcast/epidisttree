# Draw daily delays from a mean and standard deviation

The delay between the dates of two events, as the model reads it. The
parent falls in its day as
[`.edt_rwithin()`](https://epidisttree.epinowcast.org/reference/dot-edt_rwithin.md)
draws, and the delay is continuous. Used to check the simulator against
`primarycensored`.

## Usage

``` r
.edt_rdelay(
  n,
  family,
  mean = NA,
  sd = NA,
  max_delay = Inf,
  pgrowth = 0,
  dpars = NULL
)
```

## Arguments

- n:

  Number of draws.

- family:

  Delay family.

- mean, sd:

  Mean and standard deviation, used when `dpars` is `NULL`.

- max_delay:

  Delays are truncated to `0` to `max_delay - 1` days.

- pgrowth:

  Exponential growth rate of the parent event within its day.

- dpars:

  `NULL`, or a named list of the family's parameters in the names of
  [`epidist::epidist_family_dist()`](https://epidist.epinowcast.org/reference/epidist_family_dist.html),
  which replaces `mean` and `sd`.

## Value

An integer-valued numeric vector of delays in days.
