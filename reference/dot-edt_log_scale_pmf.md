# Daily delay pmf of a delay that is nearly always over its maximum

The probability of a delay below `D` can be too small for a difference
of distribution functions, or for a number at all, though the pmf given
that the delay is below `D` is not. As in Stan, this works with logs.

## Usage

``` r
.edt_log_scale_pmf(p, args, D, pgrowth = NULL)
```

## Arguments

- p:

  Distribution function of the delay, with a `log.p` argument.

- args:

  Named list of the parameters of `p`, one value each.

- D:

  Maximum delay. The pmf covers `0` to `D - 1` days.

- pgrowth:

  Growth rate of the primary event, or `NULL`.

## Value

A vector of `D` probabilities.
