# Check the parameters and moments of each simulated delay

Each delay takes its parameters from `dpars` when it is named there.
Otherwise it takes its mean and standard deviation. Giving a delay both
ways is an error.

## Usage

``` r
.edt_check_delay_moments(delays, mean, sd, dpars, partial = FALSE)
```

## Arguments

- delays:

  An `epidisttree_delays` object with families.

- mean, sd:

  `NULL` or numeric vectors, named by delay or with one value per delay
  in order. A delay named in `dpars` is left out or `NA`.

- dpars:

  `NULL`, or a list named by delay of named lists of family parameters.

- partial:

  Whether a delay can lack parameters, as a formula can give them.

## Value

`dpars` as a list with one element per delay, `NULL` where the delay is
given by moments, and `mean` and `sd` with one value per delay.
